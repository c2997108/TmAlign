"""ミスマッチ・バルジのパラメータを、複数の実測データから階層ベイズで同時に推定する。

  python fit/fit.py TRAINDIR LITJSON OUTDIR [--use U,O,A] [--set 'g|c1=0.3'] [--cv 5]

データ: U = 文献の非標識の二重鎖 (完全対・ミスマッチ・ギャップ、0.02〜1 M Na+)、H = 検証用に取り置いた文献データ
        O = Oliveira 2020 (蛍光標識の 19-mer、中央に0〜3個のミスマッチ、67 mM Na+)、A = Array Melt のヘアピン (75 mM Na+)
        lit = 文献の1塩基ミスマッチ NN を疑似データとして使う (U を使うときは不要)
"""
import argparse
import json
import os
import pickle
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from engine import R, TREF, Data   # noqa: E402
from primerta.energy import wc_gh   # noqa: E402
from primerta.features import all_features, loop_features   # noqa: E402
from primerta.motifs import canonical, is_wc, loop_key, nn_steps   # noqa: E402

COMP = str.maketrans("ACGT", "TGCA")

# 事前 SD (kcal/mol)。g は 55 C の dG、h は dH。--set で上書きできる
SD = {
    "g|st": 0.1, "h|st": 1.0, "g|wm": 0.3, "h|wm": 3.0, "g|mm0": 1.0, "h|mm0": 2.0, "g|mm": 0.5, "h|mm": 1.0,
    "g|k1": 0.3, "h|k1": 4.0, "g|k2": 0.5, "h|k2": 4.0, "g|k3": 0.7, "h|k3": 4.0, "g|c1": 0.25, "g|c2": 0.1,
    "g|b1": 1.0, "h|b1": 4.0, "g|b1a": 0.4, "h|b1a": 0.4, "g|b1X": 0.25, "h|b1X": 3.0, "g|b1L": 0.25, "h|b1L": 3.0, "g|b1R": 0.25,
    "h|b1R": 3.0, "g|b1c": 0.2, "g|b2": 1.0, "h|b2": 4.0, "g|b2L": 0.5, "h|b2L": 3.0, "g|b2R": 0.5, "h|b2R": 3.0,
    "g|b2S": 0.5, "h|b2S": 3.0, "g|b2c": 0.2, "g|bn": 0.5, "h|bn": 2.0, "g|as": 0.7, "h|as": 2.0,
    "c:sym": 0.10, "c:bulge": 0.10,
    "n:O:off_g": 1.0, "n:O:off_h": 5.0, "n:U:src": 0.3, "n:U:gap": 0.5, "n:O:fold": 0.6, "n:O:loop_h": 10.0, "n:A:loop_h": 15.0, "n:O:k1": 0.15, "n:O:k2": 0.15, "n:O:k3": 0.15,
    "n:A:hp_g": 2.0, "n:A:hp_h": 10.0, "n:A:st_g": 0.3, "n:A:st_h": 1.5, "n:A:end_g": 0.5,
    "n:A:sym1": 0.3, "n:A:sym2": 0.3, "n:A:bulge1": 0.3, "n:A:bulge2": 0.3, "n:A:pair": 0.6, "n:A:open": 1.0,
}
SIG = {"O": 0.5, "U": 1.0, "A": 1.5, "lit_g": 0.30, "lit_h": 3.0}
# 設計構造の割合 (p_design) がこれより低い分子は使わない。O (Oliveira) は競合する構造の補正がよく合うので 0.2 まで使う。O も 0.6 で切ると、
# 1塩基ずれても対合できる隣り合うミスマッチ (CG/CG など) の分子が、くり返しのたびに入ったり外れたりして、その値が決まらない
PMIN = {"O": 0.2, "U": 0.6, "A": 0.6}


def make_prior(lit):
    mmd = {canonical(k): (v["dH"] - TREF * v["dS"] / 1000, v["dH"]) for k, v in lit["internal_mismatch_dimers"].items()}
    mg = np.mean([v[0] for v in mmd.values()])
    mean = {"g|mm0": 0.6, "h|mm0": -1.0, "g|b1": 2.2, "h|b1": 0.0, "g|b1a": 0.3, "h|b1a": 0.3, "g|b2": 2.4, "g|as": 1.3, "n:A:hp_g": 2.3, "n:A:open": 1.5}

    def prior(name):
        if name[1] == ":" and name[0] in "cn":                 # 補助変数・塩の係数
            k = name if name in SD else ":".join(name.split(":")[:3])
            return (mean.get(k, 0.0), SD[k]), None
        t = name.split(":")[0]
        g = [mean.get("g|" + t, 0.0), SD["g|" + t]]
        h = None if "h|" + t not in SD else [mean.get("h|" + t, 0.0), SD["h|" + t]]
        if t == "wm":
            key = name[3:]
            if key in mmd:
                g[0], h[0] = mmd[key]
            else:
                g[0] = mg
        return g, h

    return prior, mmd


def open_pair(top, bot, pairs):
    """最安定構造のループの中に、正しい塩基対になれる組が開いたまま残っているか。1つの構造で代表できないので、学習には使わない"""
    return any(name == "wm?" for (i, k), (i2, k2) in zip(pairs, pairs[1:]) if (i2 - i, k2 - k) != (1, 1)
               for name, *_ in loop_features(*loop_key(top[i], top[i + 1:i2], top[i2], bot[k], bot[k + 1:k2], bot[k2]), wc_gh)[0])


def load(train, use, max_hp=0, seed=0, pmin=None):
    D, pmin = Data(), PMIN if pmin is None else dict.fromkeys(PMIN, pmin)
    sc = pd.read_csv(f"{train}/pdesign.csv").set_index("id")
    pd_, pen = sc.p_design.to_dict(), sc.self_pen.to_dict()
    if "O" in use:                                  # 折りたたみやすい鎖は、その強さを鎖ごとに調整する
        d = pd.read_csv(f"{train}/duplex.csv.gz")
        d = d[d.dataset == "oliveira"]
        from screen import MODEL_PEN
        fold = MODEL_PEN(sorted(set(d.top)), sorted({b[::-1] for b in d.bottom}))
    if "O" in use:
        d = pd.read_csv(f"{train}/duplex.csv.gz")
        for r in d[d.dataset == "oliveira"].itertuples():
            pairs = [(i, i) for i in range(19) if is_wc(r.top[i], r.bottom[i])]
            q = pd_[r.id]
            if q < pmin["O"]:
                continue
            n = r.cls.count("1")
            D.add(r.top, r.bottom, pairs, r.tm_C + 273.15, r.na_M, "O", r.cls, SIG["O"], c_eff=r.c_eff_M, id=r.id, grp=r.top[8:11] + r.bottom[8:11], p_design=q,
                  nuis=[("O:off_g", 1.0, "g"), ("O:off_h", 1.0, "h")] + ([(f"O:k{n}", 1.0), ("O:loop_h", float(n), "h")] if n else [])
                  + [("O:fold:" + x, 1.0) for x in (r.top, r.bottom[::-1]) if x in fold], self_pen=pen[r.id])
    if "U" in use or "H" in use:                    # 文献の非標識の二重鎖 (U: 学習用、H: 検証用に取り置いた分)
        t = pd.read_csv(f"{train}/lit_duplex.csv", keep_default_na=False)
        t = t[(t.role == "train") & ("U" in use) | (t.role == "hold") & ("H" in use)]
        t = t[(t.p_design >= pmin["U"]) & (t.pairs != "") & ~t.motif_class.isin(["dangle", "terminal_mm"])]
        for r in t.itertuples():
            pairs = [tuple(map(int, x.split("-"))) for x in r.pairs.split(";")]
            if open_pair(r.top, r.bottom, pairs):
                continue
            D.add(r.top, r.bottom, pairs, r.T_K, r.na, "U", r.cls,
                  SIG["U"], c_eff=r.c_eff, sym=1.4e-3 if r.sym else 0.0, id=r.id, grp=r.top + "/" + r.bottom, p_design=r.p_design, self_pen=r.self_pen + r.end_g,
                  nuis=([] if r.src == "owczarzy2004_UV" else [("U:src:" + r.src, 1.0, "g")])
                  + ([("U:gap:" + r.src, 1.0, "c")] if "bulge" in r.cls else []))   # ギャップの損は、同じ配列でも論文によって 0.5 kcal/mol ほど違う
    if "A" in use:
        h = pd.read_csv(f"{train}/hairpin.csv.gz", keep_default_na=False)
        for c in ("tm_raw_C", "dg_se", "tm_se", "d_out", "d_in"):
            h[c] = pd.to_numeric(h[c], errors="coerce")
        h = h[h.tm_raw_C.between(15, 57) & (h.dg_se < 0.25) & (h.tm_se < 2.5) & (h.d_out >= 2) & (h.d_in >= 2)]
        vc = h.hp.value_counts()
        h = h[h.hp.isin(vc[vc >= 60].index)]
        h["pdes"] = h.id.map(pd_)
        h = h[h.pdes >= pmin["A"]]
        if max_hp:
            h = h.sample(max_hp, random_state=seed)
        for r in h.itertuples():
            nu = [("A:hp_g:" + r.hp, 1.0, "g"), ("A:hp_h", 1.0, "h")]
            for k in ("sym1", "sym2", "bulge1", "bulge2"):
                if k in r.cls:
                    nu.append(("A:" + k, float(r.cls.split("+").count(k)), "c"))
            if r.cls != "pm":                       # 欠陥の dH はこのデータからは決めない (温度依存のくせを切り離す)
                nu.append(("A:loop_h", float(len(r.cls.split("+"))), "ch"))
            if r.cls == "sym1+sym1":
                nu.append(("A:pair", 1.0, "c"))
            D.add(r.arm5, r.arm3, [tuple(map(int, x.split("-"))) for x in r.pairs.split(";")], r.tm_raw_C + 273.15, 0.075, "A", r.cls,
                  float(np.hypot(SIG["A"], r.tm_se)), scale=0.77, nuis=nu, id=r.id, grp=r.arm5 + r.arm3, hairpin=True, p_design=r.pdes)
    return D


def center_hairpins(D):
    """ヘアピンループごとの補助変数の事前平均を、完全対ヘアピンの残差の中央値に合わせる (出発点の改善)。"""
    hp = np.array([it["nuis"][0][0] if it["hp"] else "" for it in D.items])
    for loop in range(3):
        d, _ = D.eval(D.mu, D.T)
        for h in np.unique(hp[hp != ""]):
            m = (hp == h) & (D.cls == "pm")
            m = m if m.sum() >= 5 else hp == h
            D.mu[D.ix["n|" + h]] -= np.median(d[m] / (D.T[m] / TREF))


def lit_pseudo(D, mmd):
    """文献 (1 M NaCl) の 1x1 ループの値を、文脈ごとの疑似データとして加える。"""
    B, y, w = [], [], []
    for f in all_features():
        if not f.startswith("c1:") or "g|" + f not in D.ix:
            continue
        s = nn_steps(f[3:])
        if not all(k in mmd and "g|wm:" + k in D.ix for k in s):
            continue
        for q, sg in ((0, SIG["lit_g"]), (1, SIG["lit_h"])):
            row = np.zeros(len(D.names))
            p = "gh"[q] + "|"
            for k in s:
                row[D.ix[p + "wm:" + k]] += 1
            row[D.ix[p + "k1"]] += 1
            if q == 0:
                row[D.ix["g|" + f]] += 1
            B.append(row), y.append(sum(mmd[k][q] for k in s)), w.append(1 / sg ** 2)
    return np.array(B), np.array(y), np.array(w)


def table(D, T, sel=None, title=""):
    sel = np.ones(len(T), bool) if sel is None else sel
    d = pd.DataFrame({"ds": D.ds[sel], "cls": D.cls[sel], "e": (T - D.T)[sel], "T": D.T[sel]})
    g = d.groupby(["ds", "cls"]).agg(n=("e", "size"), bias=("e", "mean"), sd=("e", "std"), mae=("e", lambda x: x.abs().mean()),
                                     p95=("e", lambda x: x.abs().quantile(0.95)), sdT=("T", "std"))
    g["R2"] = 1 - (g.sd / g.sdT) ** 2
    print(title + "  (predicted - measured Tm, C)")
    print(g.round(2).to_string(), flush=True)
    return g


def run_cv(D, ex, k, by="random", seed=0, th0=None):
    rng = np.random.default_rng(seed)
    if by == "random":
        fold = rng.integers(0, k, len(D.T))
    else:                                    # 同じ配列群 (grp) をまとめて外す
        u = {g: rng.integers(0, k) for g in np.unique(D.grp.astype(str))}
        fold = np.array([u[str(g)] for g in D.grp])
    T = np.zeros(len(D.T))
    for q in range(k):
        f = D.fit(train=fold != q, extra=ex, th0=th0, iters=12)
        T[fold == q] = f["T"][fold == q]
    return T


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("train")
    ap.add_argument("lit")
    ap.add_argument("out")
    ap.add_argument("--use", default="U,O,A")
    ap.add_argument("--set", default="")
    ap.add_argument("--max-hp", type=int, default=0)
    ap.add_argument("--omega", type=float, default=0.25)
    ap.add_argument("--pmin", type=float)
    ap.add_argument("--cv", type=int, default=0)
    ap.add_argument("--cvby", default="random")
    ap.add_argument("--show", default="n|O,n|U:gap,n|A:sym,n|A:bul,n|A:pair,n|A:d2,n|A:hp_h,c|,g|k,h|k,g|mm0,h|mm0")
    a = ap.parse_args()
    for kv in filter(None, a.set.split(",")):
        k, v = kv.split("=")
        (SIG if k in SIG else SD)[k] = float(v)
        assert k in SIG or k in SD
    t0 = time.time()
    lit = json.load(open(a.lit, encoding="utf8"))
    prior, mmd = make_prior(lit)
    use = a.use.split(",")
    D = load(a.train, use, a.max_hp, pmin=a.pmin).build(prior)
    D.omega = a.omega
    center_hairpins(D)
    ex = lit_pseudo(D, mmd) if "lit" in use else None
    print(f"{len(D.T)} molecules, {len(D.motifs)} motifs, {len(D.names)} parameters, load {time.time() - t0:.1f}s", flush=True)
    table(D, D.solve_tm(D.mu), title="prior mean only")
    f = D.fit(extra=ex, verbose=True)
    print(f"fit {time.time() - t0:.0f}s  log evidence {f['logev']:.1f}")
    table(D, f["T"], title="in-sample")
    Ci = np.linalg.inv(f["L"])
    sd = np.sqrt((Ci ** 2).sum(0))
    for n in D.names:
        if any(n.startswith(p) for p in a.show.split(",")):
            i = D.ix[n]
            print(f"{n:22s} {f['th'][i]:8.3f} +- {sd[i]:.3f}  (prior {D.mu[i]:.2f} +- {D.sd[i]:.2f})")
    if a.cv:
        T = run_cv(D, ex, a.cv, a.cvby, th0=f["th"])
        table(D, T, title=f"{a.cv}-fold CV by {a.cvby}")
        print(f"cv {time.time() - t0:.0f}s")
    os.makedirs(a.out, exist_ok=True)
    pickle.dump(dict(names=D.names, th=f["th"], sd=sd, L=f["L"], mu=D.mu, psd=D.sd), open(f"{a.out}/fit.pkl", "wb"))
