#!/usr/bin/env python
"""oxDNA で Tm を計算する系の一覧を作る: python make_systems.py OUTDIR

計算の温度 T は、系ごとに予想される Tm の近くにする (離れていると Tm が外挿になり、数 °C ずれる)。
"""
import json
import os
import sys

COMP = {"A": "T", "T": "A", "G": "C", "C": "G"}
if len(sys.argv) != 2 or sys.argv[1].startswith("-"):
    raise SystemExit(__doc__)
out = sys.argv[1]
TEMPS = {"OL_000": 70, "OL_010CC": 64, "OL_010GG": 64, "OL_110": 58, "OL_101": 57, "OL_111": 60,
         "OL_b1": 65, "OL_b2": 60, "OL_b3": 58, "OL_1x2": 60, "OL_b1mm": 57, "16Sar_pm": 64}
os.makedirs(out, exist_ok=True)


def put(name, primer, bottom, pairs=None, note=""):
    json.dump({"name": name, "primer": primer, "bottom": bottom, "pairs": pairs, "T": float(TEMPS[name]), "salt": 1.0, "note": note},
              open(f"{out}/{name}.json", "w"), indent=1, ensure_ascii=False)


def wc(seq):
    return "".join(COMP[c] for c in seq)


# Oliveira 2020 の 19-mer (中央 TGA)。実測: 完全 64.4、中央1つ 57.3、隣接2つ 53.2/54.5、1つおき2つ 53.1、3つ 51.4 C (平均, 67 mM Na+)
L, Rr = "CGACGTGC", "ATGTGCTG"
top = L + "TGA" + Rr


def oliv(center):
    return top, wc(L) + center + wc(Rr)


put("OL_000", *oliv("ACT"), note="perfect")
put("OL_010CC", L + "TCA" + Rr, wc(L) + "ACT" + wc(Rr), note="1 mismatch C.C")
put("OL_010GG", top, wc(L) + "AGT" + wc(Rr), note="1 mismatch G.G")
put("OL_110", *oliv("CAT"), note="2 adjacent mismatches T.C G.A")
put("OL_101", *oliv("CCC"), note="2 mismatches 1 bp apart T.C A.C")
put("OL_111", *oliv("CAC"), note="3 mismatches")


# バルジと非対称ループ (プライマー側に余分な塩基)。中央 TGA の前後に入れる
def gapped(ins, center, pos=9):
    """上の鎖の pos の前に ins を挿入。center は下の鎖の中央3塩基。"""
    p = top[:pos] + ins + top[pos:]
    b = wc(L) + center + wc(Rr)
    pairs = []
    for i in range(19):
        ii = i if i < pos else i + len(ins)
        if COMP[p[ii]] == b[i]:
            pairs.append([ii, i])
    return p, b, pairs


put("OL_b1", *gapped("A", "ACT"), note="1-nt bulge")
put("OL_b2", *gapped("AA", "ACT"), note="2-nt bulge")
put("OL_b3", *gapped("AAA", "ACT"), note="3-nt bulge (no data in Array Melt)")
put("OL_1x2", *gapped("A", "AAT"), note="1x2 loop = bulge next to mismatch (few data)")
put("OL_b1mm", *gapped("A", "ACC"), note="bulge, 1 bp, mismatch")

# 16S rRNA 遺伝子のプライマー 16Sar-L (20-mer) と完全一致の鋳型
p = "CGCCTGTTTATCAAAAACAT"
put("16Sar_pm", p, wc(p), note="16Sar-L, perfect target")
print(len(os.listdir(out)), "systems")
