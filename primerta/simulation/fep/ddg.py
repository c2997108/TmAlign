#!/usr/bin/env python
"""FEP の結果を集めて、ミスマッチの ddG とギャップとの相互作用を、実測に基づく値と比べる。

  python simulation/fep/ddg.py RESULTS_DIR [-o OUT_PREFIX]

RESULTS_DIR には脚ごとのフォルダー (00_ssG_GT など) と result.json が並ぶ。まだない脚は飛ばす。
比べる値は2つ (どちらも 37 C、1 M NaCl)。
  本プログラム = primerta のパラメータ (融解実験などから推定。55 C 付近の値を 37 C へ延ばしたもの)
  文献NN       = SantaLucia らの最近接パラメータの足し算
"""
import argparse
import csv
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from primerta.conditions import Conditions   # noqa: E402
from primerta.energy import default_model   # noqa: E402
from primerta.hybrid import Duplex   # noqa: E402
from primerta.motifs import canonical   # noqa: E402

COMP = dict(zip("ACGT", "TGCA"))
CTX = {"G": ("GCAG", "CACG", "CGTG", "CTGC"), "A": ("GCCA", "TGCG", "CGCA", "TGGC")}
MODEL, COND = default_model(), Conditions(na=1.0)
TRAIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "fit", "train")
LIT = os.path.join(TRAIN, "params_literature.json")
LIT = json.load(open(LIT, encoding="utf-8")) if os.path.exists(LIT) else {}      # この表がなければ、文献NN とは比べない
BULGE = {r["motif_5to3"].upper(): float(r["ddG37"]) for r in csv.DictReader(open(os.path.join(TRAIN, "teem_bulge.csv"), encoding="utf-8")) if r["class"].startswith("1-nt bulge")}     # Bae 2021 の実測
NN = {canonical(k): v["dH"] - 0.31015 * v["dS"] for t in ("watson_crick_SH04", "internal_mismatch_dimers") for k, v in LIT.get(t, {}).items() if "/" in k and len(k) == 5}
REFS = (("本プログラム", "ddG_exp"), ("文献NN", "ddG_nn"))[:2 if NN else 1]


def load(d):
    out = {}
    for n in sorted(os.listdir(d)):
        p = os.path.join(d, n, "result.json")
        m = re.fullmatch(r"\d\d_(\w+)", n)
        if m and os.path.exists(p):
            r = json.load(open(p))
            se = max(x for x in (r["dG_err_mbar"], r["block_sem"] or 0.0))
            b = r["blocks"]
            out[m[1]] = dict(dG=r["dG"], se=se, drift=(np.mean(b[len(b) // 2:]) - np.mean(b[:len(b) // 2])) if len(b) > 1 else np.nan,
                             trips=r["end_to_end_trips"], ov=r["min_neighbor_overlap"], syn=r.get("syn", {}), ns=r["ns_per_replica"])
    return out


def single_strand(R, c):
    """一本鎖での塩基変換 (5本) を最小二乗で1組の値にまとめる。-> (塩基 -> 値, A・C・T の値の共分散, 閉路のずれ)"""
    e = [(k[-2], k[-1], R[k]["dG"], R[k]["se"]) for k in R if k.startswith(f"ss{c}_")]
    if len(e) < 3:
        return None, None, []
    A = np.array([[(b == y) - (a == y) for y in "ACT"] for a, b, *_ in e], float)          # G を 0 とする
    w = np.array([1 / max(s, 0.05) for *_, s in e])
    if np.linalg.matrix_rank(A) < 3:
        return None, None, []
    Aw, gw = A * w[:, None], np.array([g for _, _, g, _ in e]) * w
    x = np.linalg.lstsq(Aw, gw, rcond=None)[0]
    # 閉路が閉じないときは、各脚の誤差が小さく見積もられているとみなして、その分だけ広げる (余分な脚がなければ判断できない)
    dof = len(e) - 3
    C = np.linalg.inv(Aw.T @ Aw) * (max(1.0, ((Aw @ x - gw) ** 2).sum() / dof) if dof else 1.0)
    F = dict(zip("ACT", x), G=0.0)
    d = {(a, b): g for a, b, g, _ in e}
    loops = [(f"{a}{b} - ({'G' + b} - {'G' + a})", d[a, b] - (d["G", b] - d["G", a])) for a, b in (("A", "T"), ("C", "T")) if {(a, b), ("G", a), ("G", b)} <= set(d)]
    return F, C, loops


def ddg(r, F, C, y0, y):
    """二本鎖の脚 r から一本鎖の項 F[y] - F[y0] を引く。-> (ddG, 両方の誤差を合わせた誤差)"""
    v = np.array([(b == y) - (b == y0) for b in "ACT"], float)
    return r["dG"] - (F[y] - F[y0]), float(np.sqrt(r["se"] ** 2 + v @ C @ v))


def energy(top, bottom, pairs):
    return Duplex(top, bottom, MODEL, COND, pairs=pairs).best(37.0).dG


def exp_mismatch(c, x, y):
    """実測に基づく dG(X.Y) - dG(X.Y0)"""
    l1, r1, l2, r2 = CTX[c]
    top, b0, b = l1 + x + r1, (l2 + COMP[x] + r2)[::-1], (l2 + y + r2)[::-1]
    p = [(i, i) for i in range(9)]
    return energy(top, b, [q for q in p if q[0] != 4]) - energy(top, b0, p)


def nn_mismatch(c, x, y):
    """文献の最近接パラメータによる同じ値"""
    if not NN:
        return np.nan
    l, r = CTX[c][0][-1], CTX[c][1][0]
    f = lambda q: NN[canonical(f"{l}{x}/{COMP[l]}{q}")] + NN[canonical(f"{x}{r}/{q}{COMP[r]}")]
    return f(y) - f(COMP[x])


def exp_coupling(x, y, z):
    """今のプログラムが使っている、ギャップの隣のミスマッチの相互作用 (足し算からのずれ)"""
    l1, r1, l2, r2 = CTX["G"]
    y0 = COMP[x]
    f = lambda y, bulge: energy(l1 + x + (z if bulge else "") + r1, (l2 + y + r2)[::-1],
                                [(i, i) for i in range(4)] + ([(4, 4)] if y == y0 else []) + [(i + bulge, i) for i in range(5, 9)])
    return f(y, 1) - f(y0, 1) - f(y, 0) + f(y0, 0)


def stats(a, b):
    a, b = np.array(a), np.array(b)
    e = a - b
    r = np.corrcoef(a, b)[0, 1] if len(a) > 2 else np.nan
    return f"n={len(a)}  偏り {e.mean():+.2f}  RMSE {np.sqrt((e ** 2).mean()):.2f}  平均絶対誤差 {np.abs(e).mean():.2f}  相関 {r:.2f}"


def agreement(a, b):
    """何個が 0.5 / 1.0 kcal/mol 以内で合うかと、順位相関 (Spearman)"""
    a, b = np.array(a), np.array(b)
    k, m = ((np.abs(a - b) <= x).sum() for x in (0.5, 1.0))
    rank = lambda v: [(v < x).sum() + (v == x).sum() / 2 for x in v]
    return f"{len(a)}個のうち差 0.5 以内 {k}個、1.0 以内 {m}個、順位相関 {np.corrcoef(rank(a), rank(b))[0, 1] if len(a) > 2 else np.nan:.2f}"


def main():
    for f in (sys.stdout, sys.stderr):
        if hasattr(f, "reconfigure"):
            f.reconfigure(errors="replace")     # 日本語を表せない文字コードでも、数字は出す
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results")
    ap.add_argument("-o", default=None)
    a = ap.parse_args()
    R = load(a.results)
    print(f"{len(R)} 脚の結果")
    if not NN:
        print("fit/train/params_literature.json がないので、文献NN の値は出ません (data/README.md)")
    print("収束の目安 (kcal/mol): 前半と後半の差の絶対値の中央値 %.2f、最大 %.2f。隣の状態との重なりの最小 %.3f" % (
        np.nanmedian([abs(r["drift"]) for r in R.values()]), np.nanmax([abs(r["drift"]) for r in R.values()]), min(r["ov"] for r in R.values())))
    rows = []
    for c in "GA":
        F, C, loops = single_strand(R, c)
        for k, v in loops:
            print(f"文脈{c} 一本鎖の閉路 {k}: ずれ {v:+.2f} (0 なら収束)")
        if F is None:
            continue
        for x in "CATG":
            y0 = COMP[x]
            for y in "ACGT":
                k = f"ds{c}_{x}{y0}{y}"
                if k in R:
                    g, se = ddg(R[k], F, C, y0, y)
                    rows.append(dict(context=c, X=x, Y=y, Y0=y0, ddG_sim=g, se=se, ddG_exp=exp_mismatch(c, x, y),
                                     ddG_nn=nn_mismatch(c, x, y), drift=R[k]["drift"], trips=R[k]["trips"], syn_new=np.mean(R[k]["syn"].get("B_real", [np.nan]))))
    if rows:
        print("\nミスマッチの ddG (kcal/mol, 37 C, 1 M NaCl)。誤差は二本鎖と一本鎖の計算の両方を含む\n文脈 対    計算 ± 誤差    本プログラム  文献NN   前後半の差  新しい塩基の syn の割合")
        for r in rows:
            print(f"  {r['context']}  {r['X']}・{r['Y']}  {r['ddG_sim']:5.2f} ± {r['se']:.2f}     {r['ddG_exp']:5.2f}      {r['ddG_nn']:5.2f}     {r['drift']:+.2f}   {r['syn_new']:.2f}")
        for c in "GA":
            q = [r for r in rows if r["context"] == c]
            if len(q) > 2:
                for lab, ref in REFS:
                    e = np.array([r["ddG_sim"] - r[ref] for r in q])
                    line = f"  文脈{c}、{lab}と比べて: {stats([r['ddG_sim'] for r in q], [r[ref] for r in q])}"
                    if len(q) > 5:      # 一本鎖の項 (塩基ごとの3つの定数) を実測に合わせた場合: 二本鎖の側だけの良し悪しがわかる
                        A = np.array([[(r["Y"] == b) - (r["Y0"] == b) for b in "ACT"] for r in q], float)
                        s = np.linalg.lstsq(A, e, rcond=None)[0]
                        line += f"。塩基ごとの定数を3つ合わせると RMSE {np.sqrt(((e - A @ s) ** 2).sum() / (len(q) - 3)):.2f} ({', '.join(f'{b} {v:+.2f}' for b, v in zip('ACT', s))})"
                    print(line)
        for lab, ref in REFS:
            print(f"  全体、{lab}と比べて: {agreement([r['ddG_sim'] for r in rows], [r[ref] for r in rows])}")
        a1, a2 = (np.array([r[k] for r in rows]) for k in ("ddG_exp", "ddG_nn"))
        if NN:
            print(f"  目安: 本プログラムと文献NN の差 RMSE {np.sqrt(((a1 - a2) ** 2).mean()):.2f}、すべて同じ値 (平均) と予測したときの RMSE {a1.std():.2f} (本プログラム)、{a2.std():.2f} (文献NN)")
        g, q = ([r for r in rows if r["context"] == c] for c in "GA")
        if len(g) > 5 and len(q) > 2:       # 計算の値を、実測のある例で決めた直線で直せば使えるか: 文脈G で決めて文脈A で確かめる
            rms = lambda e: np.sqrt(np.mean(np.square(e)))
            for lab, ref in REFS:
                x, y, v, w = (np.array([r[k] for r in t]) for t in (g, q) for k in ("ddG_sim", ref))
                b, k0 = np.polyfit(x, y, 1)
                print(f"  直線で直した場合 (文脈G で決めた {b:.2f} x 計算 {k0:+.2f} を文脈A に使う)、{lab}と比べて: RMSE {rms(k0 + b * v - w):.2f}。文脈G の平均を文脈A に使うと {rms(y.mean() - w):.2f}")
    bul = []
    for k in R:
        m = re.fullmatch(r"bu(\w)_(\w)(\w)", k)
        if m:
            F, C, _ = single_strand(R, m[1])
            if F:
                l1, r1, l2, r2 = CTX[m[1]]
                p = [(i + (i > 3), i) for i in range(8)]
                e = [Duplex(l2 + y + r2, (l1 + r1)[::-1], MODEL, COND, pairs=p).best(37.0).dG for y in m.groups()[1:]]
                t = [BULGE.get(l2[-1] + y + r2[0], np.nan) for y in m.groups()[1:]]
                bul.append((k, *ddg(R[k], F, C, m[2], m[3]), t[1] - t[0], e[1] - e[0]))
    if bul:
        print("\n余分な1塩基の種類による差 (kcal/mol)。実測は Bae 2021 (37 C) の、両隣の塩基が同じものどうしの差")
        for k, v, s, t, e in bul:
            print(f"  {k}: 計算 {v:+.2f} ± {s:.2f}、実測 {t:+.2f}、本プログラム {e:+.2f}")
    cp = []
    for k in R:
        m = re.fullmatch(r"cpG_(\w)(\w)(\w)_(\w)", k)
        if m and f"dsG_{m[1]}{m[2]}{m[3]}" in R:
            q = R[f"dsG_{m[1]}{m[2]}{m[3]}"]
            cp.append(dict(X=m[1], Y=m[3], Z=m[4], coupling_sim=R[k]["dG"] - q["dG"], se=float(np.hypot(R[k]["se"], q["se"])), coupling_now=exp_coupling(m[1], m[3], m[4]),
                           drift=R[k]["drift"]))
    if cp:
        print("\nギャップ (余分な塩基 Z) の隣にミスマッチ X・Y があるときの、足し算からのずれ (kcal/mol)。負 = 足し算より傷が浅い\n  X・Y Z   計算 ± 誤差    今のプログラムの値   前後半の差")
        for r in cp:
            print(f"  {r['X']}・{r['Y']} {r['Z']}   {r['coupling_sim']:+.2f} ± {r['se']:.2f}      {r['coupling_now']:+.2f}      {r['drift']:+.2f}")
        v = np.array([r["coupling_sim"] for r in cp])
        print(f"  平均 {v.mean():+.2f}、ばらつき {v.std(ddof=1) if len(v) > 1 else np.nan:.2f}(今のプログラム: 平均 {np.mean([r['coupling_now'] for r in cp]):+.2f})")
        base = {(r["X"], r["Y"]): r for r in rows if r["context"] == "G"}
        q = [(r["coupling_sim"], base[r["X"], r["Y"]]) for r in cp if (r["X"], r["Y"]) in base]
        for lab, ref in REFS if len(q) > 1 else ():      # 向きが、上の表の計算のずれのせいではないことの確認
            v = np.array([c + m["ddG_sim"] - m[ref] for c, m in q])
            print(f"  ギャップがない場合の計算のずれ ({lab}との差) を差し引くと: 負 {(v < 0).sum()}/{len(v)} 組、平均 {v.mean():+.2f} ± {v.std(ddof=1) / len(v) ** 0.5:.2f}")
    if a.o:
        for name, t in (("mismatch", rows), ("coupling", cp)):
            if t:
                with open(f"{a.o}_{name}.csv", "w", newline="", encoding="utf-8-sig") as f:
                    w = csv.DictWriter(f, t[0].keys())
                    w.writeheader()
                    w.writerows({k: round(float(v), 5) if isinstance(v, (float, np.floating)) else v for k, v in r.items()} for r in t)


if __name__ == "__main__":
    main()
