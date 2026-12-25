"""推奨アニーリング温度と Tm の差 (pcr_rules.json の taq_offset_C) を、実測の最適アニーリング温度から求める。

  python fit/rychlik.py

fit/train/rychlik1990.csv は Rychlik 1990 (Taq) の表にある値だけ: プライマー2本、産物の長さ、最適アニーリング温度とその測定回数・標準誤差。
差 = 最適アニーリング温度 - 2本のうち低いほうの Tm (このプログラムの Tm)。1 kb を超える2組は差が大きくなるので、1 kb までの9組で決める。
"""
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from primerta.conditions import Conditions   # noqa: E402
from primerta.energy import default_model   # noqa: E402
from primerta.pcr import RULES, Primer   # noqa: E402

# 論文にある条件は 50 mM KCl、1.5 mM MgCl2、プライマー各 1 uM。Tris 10 mM (一価の塩 5 mM ぶんに数える) と dNTP 合計 0.8 mM は仮定
BUFFER = dict(na=0.055, mg=1.5e-3, dntp=0.8e-3, primer=1e-6)


def offset(t, **kw):
    m, c = default_model(), Conditions(**{**BUFFER, **kw})
    tm = [min(Primer(s, m, c).perfect()[0] for s in (r.seq1, r.seq2)) for r in t.itertuples()]
    return t.assign(tm=tm, d=t.Ta_opt_C - tm)


if __name__ == "__main__":
    t = pd.read_csv(os.path.join(HERE, "train", "rychlik1990.csv"))
    x = offset(t)
    pd.set_option("display.unicode.east_asian_width", True)
    print("反応液: 50 mM KCl、Tris 10 mM (仮定)、1.5 mM MgCl2、dNTP 合計 0.8 mM (仮定)、プライマー各 1 uM\n")
    print(x[["pair", "product_bp", "Ta_opt_C", "sem_C", "tm", "d"]].rename(columns=dict(
        pair="プライマーの組", product_bp="産物 (bp)", Ta_opt_C="最適アニーリング温度", sem_C="標準誤差", tm="低いほうの Tm", d="差")).round(1).to_string(index=False))
    s = x[x.product_bp <= 1000].d
    print(f"\n1 kb までの {len(s)} 組: 差の平均 {s.mean():.1f} C、標準偏差 {s.std():.1f} C  (プログラムの値 taq_offset_C = {RULES['taq_offset_C']}、taq_offset_sd_C = {RULES['taq_offset_sd_C']})")
    print(f"全部の {len(x)} 組: 差の平均 {x.d.mean():.1f} C、標準偏差 {x.d.std():.1f} C")
    for name, kw in (("dNTP が 0 なら", dict(dntp=0.0)), ("Tris を数えないなら", dict(na=0.050))):
        y = offset(t, **kw)
        print(f"{name}: 差の平均 {y[y.product_bp <= 1000].d.mean():.1f} C")
