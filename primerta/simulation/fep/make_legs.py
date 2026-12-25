#!/usr/bin/env python
"""検証用の脚 (leg) の一覧を作る: python make_legs.py OUTDIR [二重鎖の ns] [一本鎖の ns]

文脈 G: 5'-GCAG X CACG-3' / 3'-CGTC Y GTGC-5'   (中央の3連 GXC/CYG)
文脈 A: 5'-GCCA X TGCG-3' / 3'-CGGT Y ACGC-5'   (中央の3連 AXT/TYA)
鎖2 の Y を WC の相手から他の3塩基へ変え、同じ変換を一本鎖 (5量体) でも行う。
  ddG(X.Y) = dG(二重鎖中の Y0->Y) - dG(一本鎖中の Y0->Y)
"""
import json
import os
import sys

if len(sys.argv) < 2 or sys.argv[1].startswith("-"):
    raise SystemExit(__doc__)
out = sys.argv[1]
ns_ds = float(sys.argv[2]) if len(sys.argv) > 2 else 4.0
ns_ss = float(sys.argv[3]) if len(sys.argv) > 3 else 4.0
os.makedirs(out, exist_ok=True)
COMP = dict(zip("ACGT", "TGCA"))
CTX = {"G": ("GCAG", "CACG", "CGTG", "CTGC"), "A": ("GCCA", "TGCG", "CGCA", "TGGC")}


def put(pri, name, **k):
    json.dump(dict(name=name, **k), open(os.path.join(out, f"{pri}_{name}.json"), "w"), indent=1)


for ci, (c, (l1, r1, l2, r2)) in enumerate(CTX.items()):
    for x in "CATG":
        y0 = COMP[x]
        for y in "ACGT":
            if y != y0:
                put(f"{ci}1", f"ds{c}_{x}{y0}{y}", kind="ds", top=l1 + x + r1, bottom=l2 + y0 + r2,
                    mut_strand=2, mut_pos=4, to=y, ns=ns_ds)
    # 一本鎖: G->A, G->C, G->T と、閉路検査用の A->T, C->T
    for a, b in ("GA", "GC", "GT", "AT", "CT"):
        put(f"{ci}0", f"ss{c}_{a}{b}", kind="ss", top=l2[-2:] + a + r2[:2], mut_strand=1, mut_pos=2, to=b, ns=ns_ss)
# バルジ (鎖1 の相手を抜く)。隣と同じ塩基は位置が縮退するので避ける
for c, y0, y in (("G", "A", "T"), ("A", "C", "G")):
    l1, r1, l2, r2 = CTX[c]
    put("08", f"bu{c}_{y0}{y}", kind="ds", top=l1 + COMP[y0] + r1, bottom=l2 + y0 + r2, bulge_pos=4,
        mut_strand=2, mut_pos=4, to=y, ns=ns_ds)
# 欠陥どうしの相互作用: 鎖1 の X の3'隣に余分な塩基 Z (1塩基バルジ) がある状態で Y0->Y。
#   coupling = dG(Y0->Y | Zあり) - dG(Y0->Y | Zなし)   (一本鎖の項は厳密に消える)
# 1x2 内部ループ (実測がほとんどないモチーフ) = 1塩基バルジ + 1x1 ループ + coupling
l1, r1, l2, r2 = CTX["G"]
for x, y, z in (("C", "A", "A"), ("C", "T", "T"), ("C", "C", "A"), ("G", "T", "T"), ("G", "A", "A"),
                ("G", "G", "A"), ("T", "G", "A"), ("T", "C", "A"), ("A", "C", "T"), ("A", "G", "T")):
    y0 = COMP[x]
    top = l1 + x + z + r1
    bottom = l2 + COMP[z] + y0 + r2
    put("09", f"cpG_{x}{y0}{y}_{z}", kind="ds", top=top, bottom=bottom, skip_bottom=5,
        mut_strand=2, mut_pos=5, to=y, ns=ns_ds)
print(len(os.listdir(out)), "legs")
