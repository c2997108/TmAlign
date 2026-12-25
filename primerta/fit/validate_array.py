"""16S rRNA 遺伝子のマイクロアレイ (Yilmaz 2012, GSE33021、22-mer、42 C、1 M Na+) の欠陥入りプローブ約1万本で、欠陥の損の予測を確かめる。

validate.py から呼ばれる。実測値 (fit/train/array_16S.csv.gz) はホルムアミドの半解離濃度から換算した ddG (表面での尺度なので、絶対値ではなく順位と傾向を見る)。
学習には使っていない。
"""
import os
import re
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from primerta.conditions import Conditions   # noqa: E402
from primerta.energy import default_model   # noqa: E402
from primerta.hybrid import Duplex   # noqa: E402
from report import pad, say   # noqa: E402

JOBS = int(os.environ.get("JOBS", 12))
COMP = str.maketrans("ACGT", "TGCA")
T = 42.0


def mutate(pm, code):
    if code.startswith("gap"):
        q = int(code[3:])
        return pm[:q - 1] + pm[q:]
    if code.startswith("I"):
        q = int(code[1:-1])
        return pm[:q - 1] + code[-1] + pm[q - 1:]
    s = list(pm)
    for x in code.split("-"):
        q, a, b = int(x[:-2]), x[-2], x[-1]
        assert s[q - 1] == a, (pm, code)
        s[q - 1] = b
    return "".join(s)


def one(j):
    pm, code = j
    m, c, x = default_model(), Conditions(na=1.0), mutate(pm, code)
    bottom = "N" + pm.translate(COMP) + "N"
    ours = Duplex(x, bottom, m, c).dG(T) - Duplex(pm, bottom, m, c).dG(T)
    try:
        import primer3
        k = dict(mv_conc=1000, dv_conc=0, dntp_conc=0, dna_conc=50, temp_c=T)
        t = pm.translate(COMP)[::-1]
        p3 = (primer3.calc_heterodimer(x, t, **k).dg - primer3.calc_heterodimer(pm, t, **k).dg) / 1000
    except ImportError:
        p3 = np.nan
    return ours, p3


def report():
    d = pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "train", "array_16S.csv.gz")).rename(columns={"perfect_match_probe_5to3": "pm", "ddG_array_scale_kcal_mol": "obs"})
    with Pool(JOBS) as p:
        d["ours"], d["primer3"] = zip(*p.map(one, list(zip(d.pm, d.defect)), chunksize=64))
    pos = lambda s: [int(x) for x in re.findall(r"\d+", s)]
    d["end"] = [min(min(q, 23 - q) for q in pos(s)) for s in d.defect]
    name = dict(PosM="ミスマッチ1個 (位置いろいろ)", OneM="ミスマッチ1個 (中央)", TwoM="ミスマッチ2個 (離れている)", Tandem="ミスマッチ2個 (隣どうし)",
                Gap="1塩基ギャップ (プローブが不足)", Insertion="1塩基ギャップ (プローブが余分)")
    rk = lambda a, b: np.corrcoef(a.rank(), b.rank())[0, 1]
    x = d[d.signal_0pct_FA > 300].copy()            # 欠陥のせいでほとんど光らないプローブは、損を測れていない
    say(f"""4. 16S rRNA 遺伝子のマイクロアレイでの、欠陥による dG の損 (Yilmaz 2012、GSE33021。22塩基のプローブ、42 C、1 M Na+。{len(x):,} 本)
   どの測定も当てはめには使っていない。表面での尺度なので、絶対値ではなく順位 (r = 実測との順位相関) を見る。中央値は kcal/mol。
""")
    say(pad("", 34) + "   数  実測の中央値 | 本プログラム  中央値    r | primer3  中央値    r")
    for k, g in [(k, x[x.set == k]) for k in name] + [("全部", x)]:
        say(f"{pad(name.get(k, k), 34)}{len(g):5d}  {g.obs.median():10.2f}   | {g.ours.median():20.2f} {rk(g.obs, g.ours):5.2f} | {g.primer3.median():15.2f} {rk(g.obs, g.primer3):5.2f}")
    # 部位ごとの平均を引いて、欠陥の種類・位置の違いだけを見る
    for c in ("obs", "ours", "primer3"):
        x[c] = x[c] - x.groupby("pm")[c].transform("mean")
    x = x[x.groupby("pm").obs.transform("size") >= 5]
    say(f"{pad('同じ部位の中での違いだけ', 34)}{len(x):5d}  {'':10s}   | {'':20s} {rk(x.obs, x.ours):5.2f} | {'':15s} {rk(x.obs, x.primer3):5.2f}")
    s = d[d.set == "PosM"]
    q = s.groupby("end")[["obs", "ours", "primer3"]].median() / s[s.end >= 8][["obs", "ours", "primer3"]].median()
    say("\n   ミスマッチ1個の損は端に近いほど小さい (端から8塩基以上はなれた所を1とした比)")
    say("   " + pad("端から何塩基目か", 18) + "".join(f"{k:6d}" for k in q.index))
    for c, n in (("obs", "実測"), ("ours", "本プログラム"), ("primer3", "primer3")):
        say("   " + pad(n, 18) + "".join(f"{v:6.2f}" for v in q[c]))
