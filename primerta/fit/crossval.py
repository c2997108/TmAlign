"""交差検証。学習から外した二重鎖を、残りのデータだけで決めたパラメータとプログラム本体 (全構造を数える計算) で予測する。

  python fit/crossval.py TRAINDIR LIT_JSON OUTDIR [--by seq|paper] [--folds 5] [--jobs 5]

  --by seq    配列の組ごとに外す (同じ二重鎖の別の塩濃度・別の論文の測定もまとめて外す)。Mg2+ のある溶液での測定は学習にはもともと使って
              いないが、同じ二重鎖の Na+ での測定を外したパラメータで予測する (結果では role = mg)
  --by paper  論文ごとに外す。同じ二重鎖の測定は、別の論文のものも学習から外す。その論文の系統的なずれの補正も使わないので、最も厳しい
同じ二重鎖かどうかは、どちらの鎖を先に書いてあっても見分ける。Owczarzy 2004 の3つの表は1つの論文として扱う。
環境変数 SCREEN_PKL, SCREEN_LIT を指定すると、鎖自身の折りたたみの計算に、プログラムに入っている値の代わりにその当てはめ結果を使う。
"""
import argparse
import json
import os
import pickle
import subprocess
import sys

import numpy as np
import pandas as pd

from report import duplex, paper


def one(a):
    from fit import center_hairpins, load, make_prior
    from validate import predict
    import screen
    lit = json.load(open(a.lit, encoding="utf8"))
    prior, _ = make_prior(lit)
    D = load(a.train, ["U", "H", "O", "A"]).build(prior)
    D.omega = 0.25
    center_hairpins(D)
    t = pd.read_csv(f"{a.train}/lit_duplex.csv", keep_default_na=False)
    t["dup"] = [duplex(x, y) for x, y in zip(t.top, t.bottom)]
    fitted = t.role.isin(["train", "hold"])
    if a.by == "seq":
        keys = np.array(sorted(set(t.dup[fitted])))
        test = t.dup.map(dict(zip(keys, np.random.default_rng(0).permutation(len(keys)) % a.folds))) == a.fold
    else:
        test = fitted & (t.src.map(paper) == a.papers.split(",")[a.fold])
    gone = set(t.dup[test])
    out = np.array([d == "U" and duplex(*g.split("/")) in gone for g, d in zip(D.grp, D.ds)])
    f = D.fit(train=~out, iters=25)
    os.makedirs(a.out, exist_ok=True)
    pkl = f"{a.out}/fold{a.fold}.pkl"
    pickle.dump(dict(names=D.names, th=f["th"], sd=D.sd * 0, L=f["L"], mu=D.mu, psd=D.sd), open(pkl, "wb"))
    screen.init(pkl, a.lit)
    h = t[test].drop(columns="dup")
    h["pred"] = [predict(r)[1] for r in h[["id", "top", "bottom", "c_eff", "sym", "na", "mg"]].itertuples(index=False, name=None)]
    h.to_csv(f"{a.out}/fold{a.fold}.csv", index=False)
    os.remove(pkl)
    print(a.fold, "外した測定", int(out.sum()), "予測", len(h), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("train"), ap.add_argument("lit"), ap.add_argument("out")
    ap.add_argument("--by", default="seq")
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--jobs", type=int, default=5)
    ap.add_argument("--papers", default="")
    ap.add_argument("--fold", type=int, default=-1)
    a = ap.parse_args()
    if a.fold >= 0:
        one(a)
        sys.exit()
    if a.by == "paper":
        t = pd.read_csv(f"{a.train}/lit_duplex.csv", keep_default_na=False)
        n = t[t.role.isin(["train", "hold"])].src.map(paper).value_counts().sort_index()
        a.papers = a.papers or ",".join(n[n >= 8].index)
        a.folds = len(a.papers.split(","))
    env = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", **os.environ}
    todo, run = list(range(a.folds)), []
    while todo or run:
        while todo and len(run) < a.jobs:
            run.append(subprocess.Popen([sys.executable, __file__, a.train, a.lit, a.out, "--by", a.by, "--folds", str(a.folds), "--papers", a.papers, "--fold", str(todo.pop(0))], env=env))
        run[0].wait()
        run = [p for p in run if p.poll() is None]
    r = pd.concat(pd.read_csv(f"{a.out}/fold{q}.csv", keep_default_na=False, na_values={"pred": ["", "nan"]}) for q in range(a.folds) if os.path.exists(f"{a.out}/fold{q}.csv"))
    r.to_csv(f"{a.out}/cv.csv", index=False)
    print(len(r), "行")
