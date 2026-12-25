#!/usr/bin/env python
"""oxDNA で計算した Tm を、primerta の予測 (1 M NaCl) と実測 (Oliveira 2020、67 mM Na+) と並べる。

  python simulation/oxdna/compare.py RESULTS_DIR SPECS_DIR [-o OUT.csv]

RESULTS_DIR/<系>/result.json は melt.py の出力、SPECS_DIR/<系>.json は make_systems.py の出力。まだ結果がない系は飛ばす。
melt.py が「収束していない」と判定した系は × と理由を付けて表示し、最後の集計には入れない。
primerta の係数はこの実測も使って決めてあるので、集計の primerta の誤差は、予測の力ではなく当てはまりの良さを表す。
"""
import argparse
import csv
import gzip
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from primerta.conditions import Conditions   # noqa: E402
from primerta.energy import default_model   # noqa: E402
from primerta.hybrid import Duplex   # noqa: E402

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")


def measured():
    """Oliveira 2020 の実測 Tm (蛍光標識、67 mM Na+)"""
    path = os.path.join(ROOT, "fit", "train", "duplex.csv.gz")
    if not os.path.exists(path):
        print("fit/train/duplex.csv.gz がないので、実測の値は出ません (data/README.md)")
        return {}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return {(r["top"], r["bottom"]): float(r["tm_C"]) for r in csv.DictReader(f) if r["dataset"] == "oliveira"}


def main():
    for f in (sys.stdout, sys.stderr):
        if hasattr(f, "reconfigure"):
            f.reconfigure(errors="replace")     # 日本語を表せない文字コードでも、数字は出す
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results")
    ap.add_argument("specs")
    ap.add_argument("-o", default=None)
    a = ap.parse_args()
    model, cond, obs, rows = default_model(), Conditions(na=1.0), measured(), []
    for n in sorted(os.listdir(a.specs)):
        s = json.load(open(os.path.join(a.specs, n), encoding="utf-8"))
        p = os.path.join(a.results, s["name"], "result.json")
        if not os.path.exists(p):
            continue
        r = json.load(open(p, encoding="utf-8"))
        rows.append(dict(name=s["name"], note=s["note"], primer=s["primer"], bottom_3to5=s["bottom"], Tm_oxdna=r["Tm_CT4_0.25uM"], se=r.get("Tm_CT4_0.25uM_se"),
                         Tm_primerta_1M=Duplex(s["primer"], s["bottom"], model, cond).tm(0.25e-6), Tm_measured_67mM=obs.get((s["primer"], s["bottom"])),
                         events=r["assoc_dissoc_events"], converged=r.get("converged", False), reasons=r.get("reasons", ["収束の判定がない"]),
                         window_crossings=r.get("window_crossings", []), Tm_halves=r.get("Tm_halves", []), outside=r.get("outside")))
    if not rows:
        raise SystemExit("結果のある系がありません")
    ref = next((r for r in rows if r["name"] == "OL_000"), None)
    ok = lambda x: x is not None and x == x
    d = lambda r, k: r[k] - ref[k] if ref and r["name"].startswith("OL_") and ok(r[k]) and ok(ref[k]) else None
    t = lambda x, w=6: f"{x:{w}.1f}" if ok(x) else " " * (w - 1) + "-"
    print("系          収束 Tm (°C)                         完全対との差             会合・解離  説明\n                 oxDNA ± 誤差   primerta (1 M)   oxDNA  primerta  実測")
    for r in rows:
        print(f"{r['name']:10s}  {'○' if r['converged'] else '×'} {t(r['Tm_oxdna'])} ± {t(r['se'], 3)}   {t(r['Tm_primerta_1M'])}        {t(d(r, 'Tm_oxdna'))}  {t(d(r, 'Tm_primerta_1M'))}  {t(d(r, 'Tm_measured_67mM'))}    {r['events']:>5}   {r['note']}")
        if not r["converged"]:
            print(f"{'':12s}   └ 使わない。理由: {'、'.join(r['reasons'])}")
    # 差は完全対の値にもよるので、完全対が収束していなければ集計しない
    use = [r for r in rows if r is not ref and r["converged"] and ref and ref["converged"] and d(r, "Tm_measured_67mM") is not None]
    if use:
        m = np.array([[d(r, k) - d(r, "Tm_measured_67mM") for k in ("Tm_oxdna", "Tm_primerta_1M")] for r in use])
        print(f"\n収束していて実測もある {len(use)} 系での「完全対との差」の誤差 (°C): " + "、".join(
            f"{n} RMSE {np.sqrt((e ** 2).mean()):.1f} (偏り {e.mean():+.1f})" for n, e in zip(("oxDNA", "primerta"), m.T)))
        print("primerta はこの実測も使って係数を決めているので、公平な比べ方ではありません")
    else:
        print("\n「完全対との差」を実測と比べられる系 (完全対とともに収束していて、実測もある系) はありません")
    if a.o:
        with open(a.o, "w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, rows[0].keys())
            w.writeheader()
            w.writerows({k: round(v, 3) if isinstance(v, float) and k != "outside" else " / ".join(map(str, v)) if isinstance(v, list) else v for k, v in r.items()} for r in rows)


if __name__ == "__main__":
    main()
