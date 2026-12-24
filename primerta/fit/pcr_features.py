"""PCR の検証データ (文献から集めた 7,358 行) の各行について、結合の dG と 3' 側の欠陥の損を計算する。

  python fit/pcr_features.py PCR_VALIDATION.csv OUT.csv
"""
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from primerta.conditions import Conditions   # noqa: E402
from primerta.energy import default_model   # noqa: E402
from primerta.pcr import RULES, Binding, Evaluator, reachable_loss   # noqa: E402
from primerta.scan import complement   # noqa: E402

_EVAL = {}


def one(job):
    """-> (結合の dG(Ta)、Tm、3' 側の欠陥による損 (サイクル数))"""
    primer, site, na, mg, dntp, conc, ta = job
    if len(primer) > 60 or len(site) < 6 or set(site) - set("ACGT"):
        return (np.nan,) * 3
    key = na, mg, dntp, conc
    if key not in _EVAL:
        _EVAL[key] = Evaluator(default_model(), Conditions(na=na, mg=mg, dntp=dntp, primer=conc), uncertainty=False)
    ev = _EVAL[key]
    b = Binding(ev.primer(primer), "N" + complement(site) + "N")
    ev.clear()
    s = b.d.best(ta)
    return (b.dG(ta), b.tm(), reachable_loss(b.d, s, ta)) if s else (0.0, -100.0, RULES["loss_cap"])


if __name__ == "__main__":
    t = pd.read_csv(sys.argv[1], low_memory=False)
    num = lambda c, d: pd.to_numeric(t[c], errors="coerce").fillna(d)
    na = num("monovalent_mM", np.nan).fillna(num("monovalent_mM_assumed", 50)) / 1e3
    mg = num("Mg_mM", np.nan).fillna(num("Mg_mM_assumed", 0)) / 1e3
    dntp = num("dNTP_total_mM", np.nan).where(lambda x: x.notna(), np.where(mg > 0, 0.8, 0.0)) / 1e3
    conc, ta = num("primer_uM", 0.4) / 1e6, num("Ta_C", 60.0)
    pairs = {"": ("primer_5to3", "template_site_5to3_same_sense"), "2": ("primer2_5to3", "template_site2_5to3_same_sense"),
             "_ref": ("reference_primer_5to3", "reference_site_5to3"), "_ref2": ("primer2_5to3", "reference_site2_5to3")}
    jobs, index = [], {}
    for sfx, (a, b) in pairs.items():
        for q, (x, y) in enumerate(zip(t[a], t[b])):
            if isinstance(x, str) and isinstance(y, str):
                j = (x.upper(), y.upper().replace("-", ""), float(na[q]), float(mg[q]), float(dntp[q]), float(conc[q]), float(ta[q]))
                index.setdefault(j, []).append((q, sfx))
    jobs = sorted(index)
    with Pool(int(os.environ.get("JOBS", 12))) as p:
        res = p.map(one, jobs, chunksize=16)
    out = {c + sfx: np.full(len(t), np.nan) for sfx in pairs for c in ("dG", "Tm", "ext")}
    for j, r in zip(jobs, res):
        for q, sfx in index[j]:
            for c, v in zip(("dG", "Tm", "ext"), r):
                out[c + sfx][q] = v
    for k, v in out.items():
        t[k] = v
    t["conc_M"], t["Ta"] = conc, ta
    t.to_csv(sys.argv[2], index=False)
    print(len(jobs), "distinct primer-site-condition combinations")
