"""設計した構造以外 (ずれた対合、測定用の固定配列との対合) がどれだけ混ざるかを分子ごとに計算する。

  python fit/screen.py TRAINDIR FIT_PKL LIT_JSON OUT.csv

Array Melt の可変領域は両側を AA で挟まれている (5'-...GGAA[可変]AAGG...-3')。
"""
import os
import pickle
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from primerta.conditions import Conditions   # noqa: E402
from primerta.energy import Model, default_model   # noqa: E402
from primerta.hybrid import R, Duplex, Hairpin   # noqa: E402

MODEL = None


LIT = None


def load_theta(pkl, lit=None):
    """当てはめ結果 + 文献の末端の表 -> Model に渡す dict"""
    P = pickle.load(open(pkl, "rb"))
    th = {}
    for n, v in zip(P["names"], P["th"]):
        if n[:2] in ("g|", "h|"):
            th.setdefault(n[2:], [0.0, 0.0])["gh".index(n[0])] = float(v)
    th.setdefault("as", [1.3, 0.0])
    wm = [v for k, v in th.items() if k.startswith("wm:")]
    th.setdefault("wm?", [sum(v[q] for v in wm) / len(wm) for q in (0, 1)])
    out = {"theta": th, "salt_coeff": {n[2:]: float(v) for n, v in zip(P["names"], P["th"]) if n[:2] == "c|"}}      # プログラムと同じ計算にする
    if lit:
        import json
        L = json.load(open(lit, encoding="utf8"))
        for n in ("terminal_mismatch", "dangling_end"):
            out[n] = {k: [v["dH"], v["dS"]] for k, v in L[n].items()}
    return out


def init(pkl=None, lit=None):
    """pkl を省略すると、プログラムに入っているパラメータを使う"""
    global MODEL
    MODEL = Model(load_theta(pkl, lit)) if pkl else default_model()


def p_design(top, bot, pairs, T_K, na, hairpin, flank=""):
    """設計した対 (と、バルジの位置ずれで生じる対) だけの構造が占める割合"""
    from engine import alternatives
    ok = {p for alt, _ in alternatives(top, bot, pairs) for p in alt}
    f = len(flank)
    P, B = flank + top, flank + bot
    c = Conditions(na=na)
    d = Duplex(P, B, MODEL, c, ends=False, max_loop=8, max_bulge=4)
    rt = R * T_K
    w = np.exp(-(d.H - T_K * d.S) / rt)
    e = np.exp(-(d.HR - T_K * d.SR) / rt)
    l0 = np.exp(-(d.HL - T_K * d.SL) / rt)
    good = np.array([(i - f, k - f) in ok for i, k in d.nodes])
    if hairpin:
        e = np.array([1.0 if (i, k) == (len(P) - 1, len(B) - 1) else 0.0 for i, k in d.nodes])
    Z = []
    for m in (np.ones(len(good)), good.astype(float)):
        z = l0 * m
        for q0, q1, a, b, _ in d.blocks:
            if b > a:
                z[q0:q1] += np.bincount(d.dst[a:b] - q0, z[d.src[a:b]] * w[a:b], minlength=q1 - q0) * m[q0:q1]
        Z.append(float((z * e).sum()))
    return Z[1] / Z[0]


def design_with_ends(top, bot, pairs, T_K, cond):
    """突出端や末端ミスマッチのある二重鎖: -> (設計構造の割合, 突出端による安定化 kcal/mol)

    設計構造は、当てはめ (engine.Data.add) が数える状態と同じにする: 対のリストとそこからのほつれ、および、同じ塩基が並ぶ所で
    バルジの位置がずれた構造。位置のずれを数え落とすと、位置が決まらないバルジの割合が 1/2 や 1/3 に見えてしまう。
    """
    from engine import alternatives
    rt, alts = R * T_K, alternatives(top, bot, pairs)
    big = max([10] + [i2 - i + k2 - k - 2 for (i, k), (i2, k2) in zip(pairs, pairs[1:])])      # 設計のループは、大きくても必ず数える
    K = lambda ends, pr=None: float(np.exp(Duplex(top, bot, MODEL, cond, pairs=pr, max_loop=big, ends=ends).lnK(T_K - 273.15)))
    # 位置のずれた構造は、バルジの両側がそろった状態だけを足す (片側だけの状態は最初のリストで数えている)
    good, bare = (K(e, pairs) + sum(K(e, x) - K(e, x[:q + 1]) - K(e, x[q + 1:]) for x, q in alts[1:]) for e in (True, False))
    return good / K(True), -rt * float(np.log(good / bare))


def self_penalty(seqs, T_K, na):
    """それぞれの一本鎖が自分で折りたたむことによる損 (kcal/mol) の合計"""
    c = Conditions(na=na)
    return sum(Hairpin(s, MODEL, c).penalty(T_K - 273.15) for s in seqs)


def work(r):
    hp = r[6]
    pen = 0.0 if hp else self_penalty([r[1], r[2][::-1]], r[4], r[5])
    return r[0], p_design(*r[1:]), pen


def MODEL_PEN(*groups, na=0.067, T_C=52.0, cut=0.3, pkl=os.environ.get("SCREEN_PKL"), lit=os.environ.get("SCREEN_LIT")):
    """各グループの中で、折りたたみの損が中央値より cut 以上大きい鎖の集合"""
    init(pkl, lit)
    out = set()
    for g in groups:
        v = {s: self_penalty([s], T_C + 273.15, na) for s in g}
        m = float(np.median(list(v.values())))
        out |= {s for s, x in v.items() if x - m > cut * 0.5}
    return out


if __name__ == "__main__":
    train, pkl, lit, out = sys.argv[1:5]
    jobs = []
    h = pd.read_csv(f"{train}/hairpin.csv.gz", keep_default_na=False)
    h["tm_raw_C"] = pd.to_numeric(h.tm_raw_C, errors="coerce")
    for r in h[h.tm_raw_C.between(15, 57)].itertuples():
        jobs.append((r.id, r.arm5, r.arm3, [tuple(map(int, x.split("-"))) for x in r.pairs.split(";")], r.tm_raw_C + 273.15, 0.075, True, "AA"))
    d = pd.read_csv(f"{train}/duplex.csv.gz")
    for r in d[d.dataset == "oliveira"].itertuples():
        jobs.append((r.id, r.top, r.bottom, [(i, i) for i in range(19) if dict(A="T", C="G", G="C", T="A")[r.top[i]] == r.bottom[i]], r.tm_C + 273.15, r.na_M, False))
    with Pool(int(os.environ.get("JOBS", 12)), init, (pkl, lit)) as p:
        res = p.map(work, jobs, chunksize=64)
    pd.DataFrame(res, columns=["id", "p_design", "self_pen"]).to_csv(out, index=False)
    print(len(res))
