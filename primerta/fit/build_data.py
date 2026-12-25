"""公開データを当てはめ用の表にまとめる: python fit/build_data.py LITDIR OUTDIR

出力 (gzip CSV):
  duplex.csv.gz   二重鎖。top 5'->3', bottom 3'->5', tm_C, c_eff_M (CT/4 など), na_M, mg_M, dataset, cls, ref
  hairpin.csv.gz  Array Melt のヘアピン。arm5 5'->3', arm3 3'->5', hp (ヘアピンループ), tm_raw_C, tm_se, cls, d_out, d_in
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from primerta.motifs import is_wc, loop_key, pairs_from_dotbracket   # noqa: E402

lit, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
COMP = str.maketrans("ACGT", "TGCA")

rows = []
o = pd.read_csv(f"{lit}/A4_oliveira/oliveira_full.csv")
for r in o.itertuples():
    t, b = r.full_top_5to3, r.full_bottom_3to5
    pat = "".join("0" if is_wc(t[i], b[i]) else "1" for i in range(8, 11))
    rows.append(("oliveira", f"OL{r.esi_rank}", t, b, r.Tm_C, 1e-6 / 4, 0.0675, 0.0, "p" + pat, "Oliveira 2020 10.1039/D0SC01700K"))
d = pd.DataFrame(rows, columns="dataset id top bottom tm_C c_eff_M na_M mg_M cls ref".split())
d.to_csv(f"{out}/duplex.csv.gz", index=False)

R = f"{lit}/repos/nnn_paper"
raw = pd.read_csv(f"{R}/data/models/raw/combined_dataset.csv")
print(raw.dataset.value_counts())
raw = raw[raw.dataset == "arr"].set_index("SEQID")
a = pd.read_csv(f"{R}/data/models/processed/arr_v1_1M_n=27732.csv")
print(a.Series.value_counts())
h = []
for r in a.itertuples():
    if r.SEQID not in raw.index or not isinstance(r.TargetStruct, str) or set(r.RefSeq) - set("ACGT"):
        continue
    ps = pairs_from_dotbracket(r.TargetStruct)
    s = r.RefSeq
    if len(ps) < 4:
        continue
    i0, j0 = ps[0]
    i1, j1 = ps[-1]
    arm5, arm3 = s[i0:i1 + 1], s[j1:j0 + 1][::-1]
    hp = s[i1:j1 + 1]
    lp = [(q, loop_key(s[i], s[i + 1:i2], s[i2], s[j], s[j2 + 1:j][::-1], s[j2])) for q, ((i, j), (i2, j2)) in enumerate(zip(ps, ps[1:]))]
    de = [(q, k) for q, k in lp if k[0] != "stack"]
    cls = "+".join(k[0] for _, k in de) or "pm"
    # 欠陥の外側/内側にある対の数の最小値
    d_out = min([q + 1 for q, _ in de], default=9)
    d_in = min([len(ps) - 1 - q for q, _ in de], default=9)
    x = raw.loc[r.SEQID]
    h.append((r.SEQID, arm5, arm3, hp, x.Tm, r.Tm_se if hasattr(r, "Tm_se") else np.nan, r.dG_37_se, cls, d_out, d_in, r.Series, len(ps),
              s[:i0], s[j0 + 1:], ";".join(f"{i - i0}-{j0 - j}" for i, j in ps)))
h = pd.DataFrame(h, columns="id arm5 arm3 hp tm_raw_C tm_se dg_se cls d_out d_in series n_bp tail5 tail3 pairs".split())
print(h.cls.value_counts().head(20)); print(h.head(3).T)
h.to_csv(f"{out}/hairpin.csv.gz", index=False)
