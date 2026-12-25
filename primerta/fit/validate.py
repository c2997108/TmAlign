"""当てはめに使っていない測定で、プログラムに入っているパラメータの予測を確かめる。

  python fit/validate.py

結果は画面と fit/results/independent.txt に出す。primer3-py が入っていれば、同じ測定を primer3 でも計算して並べる。
"""
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import screen   # noqa: E402
import validate_array   # noqa: E402
from fit import PMIN   # noqa: E402
from primerta.conditions import Conditions   # noqa: E402
from primerta.hybrid import Duplex, Hairpin   # noqa: E402
from report import LEGEND, annotate, duplex, kinds, pad, primer3_tm, save, say, table   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
JOBS = int(os.environ.get("JOBS", 12))
W = str.maketrans("ACGT", "TGCA")


def predict(r):
    id_, top, bot, c, sym, na, mg = r
    cond = Conditions(na=max(na, 1e-3), mg=mg)
    if sym:
        c = c * np.exp(-1.4e-3 / 1.987204e-3)
    d = Duplex(top, bot, screen.MODEL, cond)
    t = d.tm(c)
    if not np.isfinite(t):
        return id_, np.nan
    pen = sum(Hairpin(s, screen.MODEL, cond).penalty(t) for s in (top, bot[::-1]))
    if pen > 0.02:                                  # 自己折りたたみのぶん有効濃度が下がるのと同じ
        t = d.tm(c * np.exp(-pen / (1.987204e-3 * (t + 273.15))))
    return id_, t


def penalty(j):
    """欠陥のある鎖とない鎖の dG の差 (kcal/mol) -> (本プログラム, primer3)"""
    x, parent, bottom, T, na = j
    c = Conditions(na=na)
    ours = Duplex(x, bottom, screen.MODEL, c).dG(T) - Duplex(parent, bottom, screen.MODEL, c).dG(T)
    try:
        import primer3
    except ImportError:
        return ours, np.nan
    k = dict(mv_conc=na * 1000, dv_conc=0, dntp_conc=0, dna_conc=50, temp_c=T)
    return ours, (primer3.calc_heterodimer(x, bottom[::-1], **k).dg - primer3.calc_heterodimer(parent, bottom[::-1], **k).dg) / 1000


def mg_rows(p):
    a = pd.read_csv(f"{HERE}/train/lit_duplex.csv", keep_default_na=False)
    t = a[a.role == "mg"].copy()
    t["pred"] = t.id.map(dict(p.map(predict, t[["id", "top", "bottom", "c_eff", "sym", "na", "mg"]].itertuples(index=False, name=None), chunksize=16)))
    t = annotate(t)
    used = a[(a.role != "mg") & (a.p_design >= PMIN["U"])]
    known = {duplex(x, y) for x, y in zip(used.top, used.bottom)}
    say(f"""1. Mg2+ のある溶液での Tm (Owczarzy の特許 US8055451B2、You 2006、Strom 2015。{len(t)} 測定)
   どの測定も当てはめには使っていない。ただし、
   - {t.dup.nunique()} 二重鎖のうち {len(set(t.dup) & known)} 本は、Mg2+ のない溶液での測定が当てはめに入っている (それも外したときの誤差は summary.txt にある)。
   - Owczarzy の {t.src.str.startswith("owczarzy").sum()} 測定は、このプログラムが使う Mg2+ の補正式を作った著者自身の測定なので、式の独立な確認にはならない。
   - ギャップの測定 (Strom 2015) は、1価の塩を加えていない溶液のもの。EDTA も 0.5 mM 入っていて、Mg2+ 1 mM ではその半分ほどが働いていない
     (この計算では差し引いていない)。""")
    pcr = t[(t.kind == "完全対") & (t.na > 0.02) & t.mg.between(0.0014, 0.0031)]
    table("Mg2+ のある溶液の Tm (C)", kinds(t[t.kind != "突出端"]) + [("完全対のうち、1価 50 mM と Mg2+ 1.5〜3 mM", pcr)]
          + [(f"ギャップのうち、Mg2+ {round(m * 1000)} mM", q) for m, q in t[t.kind == "ギャップ"].groupby("mg")])


def teem(p):
    """Bae 2021 は両隣と余った塩基の組ごとの値しかないので、Bae 2020 の配列に入れて計算する (損はその外側の配列にはほとんどよらない)"""
    j = []
    b = pd.read_csv(f"{HERE}/train/teem_bulge.csv", keep_default_na=False)
    for r in b.itertuples():
        s, (left, right) = r.motif_5to3.upper(), ("CCACTCAAAGCCAGACT", "CAACCTATCTTTCCACCCA")
        par = left + s[0] + s[2:] + right
        j += [("1塩基ギャップ (Bae 2021)", T, float(getattr(r, f"ddG{T}")), left + s + right, par, par.translate(W)) for T in (25, 37, 50, 60, 67)]
    m = pd.read_csv(f"{HERE}/train/teem_mismatch.csv")
    for r in m.itertuples():
        full = r.C_strand_5to3.translate(W)[::-1]
        par = full[full.index(r.X_strand_5to3[:6]):]            # C 鎖の 5' 側の余りを除いた、完全に合う X 鎖
        gap = len(r.defect) - 1 if r.defect[0] == "+" else 0    # 余った塩基は "+ATC"、ミスマッチは "A.C" と書いてある
        name = {0: "ミスマッチ1個 (Bae 2020)", 1: "1塩基ギャップ (Bae 2020)", 3: "3塩基ギャップ (Bae 2020)"}.get(gap)
        if name:                                                # 残りの9塩基と20塩基のギャップは、このプログラムの対象外
            j += [(name, T, getattr(r, f"ddG_{T}"), r.X_strand_5to3, par, par.translate(W)) for T in (25, 37, 50, 60)]
    t = pd.DataFrame(j, columns=["name", "T", "obs", "x", "parent", "bottom"]).dropna(subset=["obs"])
    t["ours"], t["p3"] = zip(*p.map(penalty, [(r.x, r.parent, r.bottom, r.T, 0.157) for r in t.itertuples()], chunksize=16))
    say("""

2. 鎖の置換の平衡で測った、欠陥による dG の損 (TEEM。fit/train/teem_*.csv)
   どの測定も当てはめには使っていない。融解ではなく一定の温度で測ったもので、PCR に近い塩濃度 (PBS、Na+ と K+ で約 0.157 M と仮定) の値。
   誤差 = 予測 - 実測 (kcal/mol)。r = 実測との相関 (配列による違いを言い当てているか。5つ以上あるときだけ)。
""")
    say(pad("", 28) + "温度   数  実測の平均 | 本プログラム        | primer3\n" + pad("", 28) + "                       |  偏り   RMSE     r  |  偏り   RMSE     r")
    f = lambda o, e: f"{(e - o).mean():+6.2f} {np.sqrt(((e - o) ** 2).mean()):6.2f} " + (f"{np.corrcoef(o, e)[0, 1]:5.2f}" if len(o) > 4 and e.notna().all() else "    -")
    for (k, T), q in t.groupby(["name", "T"], sort=False):
        say(f"{pad(k, 28)}{T} C {len(q):4d}  {q.obs.mean():8.2f}   | {f(q.obs, q.ours)}  | {f(q.obs, q.p3)}")


def smith(p):
    """ギャップのすぐ隣がミスマッチの二本鎖。同じ方法で測った完全対との、Tm の差で比べる"""
    t = pd.read_csv(f"{HERE}/train/smith2009.csv", keep_default_na=False).assign(sym=False, mg=0.0)
    t["ours"] = [x for _, x in p.map(predict, t[["name", "top", "bottom", "c_eff", "sym", "na", "mg"]].itertuples(index=False, name=None))]
    t["p3"] = [primer3_tm(r) for r in t.itertuples()]
    say("""

3. ギャップのすぐ隣がミスマッチの二本鎖 (Smith 2009。fit/train/smith2009.csv。14塩基の鎖、Na+ 約 0.12 M)
   どの測定も当てはめには使っていない。同じ方法で測った完全対との、Tm の差 (C) で比べる。誤差 = 予測 - 実測。
   名前は、上の鎖の塩基/下の鎖の塩基。下の鎖が足りない分がギャップ。
   - 紫外融解の試料は、中央の C にスピンラベルが付いている (C として計算)。C/C と CA/C は、融解のピークが広い。
   - 熱量測定の試料は、ふつうの C。濃度は 75〜130 uM とだけ書かれているので、100 uM として計算 (この範囲なら、差は 0.2 C しか変わらない)。
     完全対 (77.1 C) は、論文の表3では「SLOW, I」という名前。I は、論文の本文と表1では C/C のこと。ただ、C/C だと紫外融解との差が 31 C になり、
     ほかの試料 (14〜21 C) と合わない。C/G なら 15 C で合うので、C/G と判断した。
     CA/C は、融解のピークが2つ (46.7 と 65.3 C) に分かれたので除いた。Tm そのものは、どの試料も予測より 9〜12 C 高い。""")
    for m, name in (("UV", "紫外融解 (2本の合計 3.6 uM と仮定)"), ("DSC", "熱量測定")):
        q = t[t.method == m].copy()
        ref = q[q.kind == "完全対"].iloc[0]
        for c in ("Tm", "ours", "p3"):
            q["d_" + c] = q[c] - ref[c]
        q = q[q.kind != "完全対"]
        q["e"], q["e3"] = q.d_ours - q.d_Tm, q.d_p3 - q.d_Tm
        say(f"\n[{name}]  完全対の Tm: 実測 {ref.Tm:.1f}、本プログラム {ref.ours:.1f}、primer3 {ref.p3:.1f}\n" + pad("", 36) + "差の実測 | 本プログラム  誤差 | primer3  誤差")
        for r in q.itertuples():
            say(f"{pad(f'{r.kind} {r.name}', 36)}{r.d_Tm:8.1f} | {r.d_ours:12.1f} {r.e:+5.1f} | {r.d_p3:7.1f} {r.e3:+5.1f}")
        rms = lambda x: np.sqrt((x ** 2).mean())
        near = q[q.kind == "ギャップの隣にミスマッチ"]
        say(f"誤差の二乗平均平方根: ギャップの隣にミスマッチの {len(near)} 本で {rms(near.e):.1f} (primer3 {rms(near.e3):.1f})、全 {len(q)} 本で {rms(q.e):.1f} ({rms(q.e3):.1f})")
        if m == "UV":
            v = q.set_index("name")
            gap = v.loc[["C/-", "GC/G"], ["d_Tm", "d_ours"]].mean()
            less = {b: v.loc[b, ["d_Tm", "d_ours"]] - v.loc[a, ["d_Tm", "d_ours"]] - gap for a, b in (("C/T", "GC/T"), ("C/A", "GC/A"), ("C/C", "CA/C"))}
            say("損が、ギャップだけの損 (2本の平均) とミスマッチだけの損の足し算より、Tm で何度小さいか: "
                + "、".join(f"{k} 実測 {x.d_Tm:.1f} 本プログラム {x.d_ours:.1f}" for k, x in less.items()))


if __name__ == "__main__":
    say("当てはめに使っていない測定での確認。計算は primerta/data に入っているパラメータによる。\n")
    say(LEGEND + "\n")
    with Pool(JOBS, screen.init) as p:
        mg_rows(p)
        teem(p)
        smith(p)
    say("\n")
    validate_array.report()
    save(f"{HERE}/results/independent.txt")
