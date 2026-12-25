"""文献の融解実験の表を、当てはめと検証に使う表に直す。

  python fit/build_literature.py fit/train/lit_source.csv.gz FIT_PKL LIT_JSON OUT.csv

各行の塩基対は、2本の長さが同じならずれのない対の全部、ギャップがあれば one_bulge、それ以外は暫定パラメータでの最安定構造。
末端のほつれは当てはめの側で数えるので、ほつれた形をリストにしない (リストにすると、正しい構造の割合が低く見えて外れてしまう)。
Tm がない行は dH/dS から、dG37 しかない行は「37 C で dG = RT ln c となる濃度 c での Tm = 37 C」と読みかえる (数学的に同じ)。
role: train = パラメータの決定に使う / hold = 別の研究室のデータとして検証に取り置く / mg = Mg2+ 入り (検証)
"""
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import screen   # noqa: E402
from primerta.conditions import Conditions   # noqa: E402
from primerta.hybrid import R, Duplex   # noqa: E402
from primerta.motifs import decompose   # noqa: E402

TRAIN = ["owczarzy2004_UV", "owczarzy2004_DSC", "owczarzy2004_lit", "santalucia1998_set", "mctigue2004", "moreira2015", "mikulecky2006",
         "fakhfakh2015", "santalucia1996", "sugimoto1996", "wu2002", "nakano1999", "allawi1997_GT", "peyret1999", "allawi1998_CT",
         "allawi1998_GA", "allawi1998_AC", "tanaka2005", "bommarito2000", "aboulela1985", "li1991", "leonard1990", "wilson1988"]
WC = {"A": "T", "C": "G", "G": "C", "T": "A"}


def one_bulge(top, bot, T, cond):
    """バルジが1か所だけの対合のうち、最も安定なもの (塩基対のリスト)。

    左側の対は k = i + s、右側の対は k = i + s2 の上に並ぶ。s も総当たりにするのは、両端に突出端のある二重鎖があるため。
    バルジの両隣は必ず対合しているとし (そうしないと、1x2 などの内部ループを選んでしまう)、左右の途中にミスマッチのないものを優先する。
    """
    n, m, best = len(top), len(bot), (np.inf, np.inf, None)
    wc = lambda i, k: 0 <= k < m and WC[top[i]] == bot[k]
    for s in range(1 - n, m):
        for s2 in range(s - 6, s + 7):
            for q in range(n - 1 - max(0, s - s2)):
                q2 = q + 1 + max(0, s - s2)
                if s2 == s or not (wc(q, q + s) and wc(q2, q2 + s2)):
                    continue
                pr = [(i, i + s) for i in range(q + 1) if wc(i, i + s)] + [(i, i + s2) for i in range(q2, n) if wc(i, i + s2)]
                if len(pr) >= 4:
                    mm = pr[-1][0] - pr[0][0] - (q2 - q) + 2 - len(pr)
                    best = min(best, (mm, Duplex(top, bot, screen.MODEL, cond, pairs=pr).dG(T - 273.15), pr))
    return best[2]


def work(r):
    top, bot, T, c, na, mg, mc = r[1:]
    cond = Conditions(na=max(na, 1e-3), mg=mg)
    if mc == "bulge":
        pairs = one_bulge(top, bot, T, cond)
    elif len(top) == len(bot) and mc in ("perfect", "mm1", "mm_tandem", "mm_multi", "internal_loop"):
        pairs = [(i, i) for i in range(len(top)) if WC[top[i]] == bot[i]]
    else:
        b = Duplex(top, bot, screen.MODEL, cond).best(T - 273.15)
        pairs = b and b.pairs
    if not pairs:
        return r[0], "", "", 0.0, 0.0, 0.0
    cls = "+".join(sorted(k for k, *_ in decompose(top, bot, pairs) if k != "stack")) or "pm"
    p, eg = screen.design_with_ends(top, bot, pairs, T, cond)
    pen = screen.self_penalty([top, bot[::-1]], T, cond.na_equivalent)
    return r[0], ";".join(f"{i}-{k}" for i, k in pairs), cls, p, pen, eg


if __name__ == "__main__":
    src, pkl, lit, out = sys.argv[1:5]
    d = pd.read_csv(src, low_memory=False)
    d["src"] = d.id.str.replace(r"_\d+$", "", regex=True)
    d = d[d.Na_M.notna() & ((d.Na_M > 0.005) | (d.Mg_M.fillna(0) > 0))]
    rows = []
    for r in d.itertuples():
        ct = r.CT_M if np.isfinite(r.CT_M) else 1e-4
        c = ct if r.self_complementary else ct / 4
        how = "Tm"
        if np.isfinite(r.Tm_C):
            T = r.Tm_C + 273.15
        elif np.isfinite(r.dH_kcal) and np.isfinite(r.dS_calK):
            T, how = r.dH_kcal / (r.dS_calK / 1000 + R * np.log(c)), "dHdS"
        elif np.isfinite(r.dG37_kcal):
            T, c, how = 310.15, float(np.exp(r.dG37_kcal / (R * 310.15))), "dG37"
        else:
            continue
        if not 273 < T < 372 or set(r.top_5to3 + r.bottom_5to3) - set("ACGT"):
            continue
        mg = r.Mg_M if np.isfinite(r.Mg_M) else 0.0
        rows.append(dict(id=r.id, src=r.src, top=r.top_5to3, bottom=r.bottom_5to3[::-1], T_K=T, c_eff=c, sym=bool(r.self_complementary),
                         na=r.Na_M, mg=mg, how=how, motif_class=r.motif_class, doi=r.source_doi,
                         role="mg" if mg > 0 else ("train" if r.src in TRAIN else "hold")))
    t = pd.DataFrame(rows)
    with Pool(int(os.environ.get("JOBS", 12)), screen.init, (pkl, lit)) as p:
        res = p.map(work, list(t[["id", "top", "bottom", "T_K", "c_eff", "na", "mg", "motif_class"]].itertuples(index=False, name=None)), chunksize=32)
    t = t.merge(pd.DataFrame(res, columns=["id", "pairs", "cls", "p_design", "self_pen", "end_g"]), on="id")
    t.to_csv(out, index=False)
    print(t.groupby(["role", "cls"]).size().unstack(0).fillna(0).astype(int).to_string())
