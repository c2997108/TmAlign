"""当てはめの結果を、プログラムが読む形 (primerta/data/) に書き出す。

  python fit/export.py FIT_PKL LIT_JSON primerta/data [標本の数]

params.json    パラメータの推定値 (55 C の dG と dH) と標準誤差、末端の文献値
posterior.npz  推定の不確かさを表す標本 (事後分布から引いた、推定値からのずれ)
fit/posterior_cov.npz  推定値の共分散の全体 (実験計画と、追加データでの更新に使う)
"""
import json
import os
import pickle
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from primerta.features import all_features   # noqa: E402

fit, lit, out = sys.argv[1:4]
n = int(sys.argv[4]) if len(sys.argv) > 4 else 100
P = pickle.load(open(fit, "rb"))
L = json.load(open(lit, encoding="utf8"))
ix = {k: i for i, k in enumerate(P["names"])}
theta = {}
for f in all_features():
    g, h = ix.get("g|" + f), ix.get("h|" + f)
    if g is not None:
        theta[f] = [round(float(P["th"][g]), 4), round(float(P["th"][h]), 3) if h is not None else 0.0,
                    round(float(P["sd"][g]), 4), round(float(P["sd"][h]), 3) if h is not None else 0.0]
wm = np.array([v[:2] for k, v in theta.items() if k.startswith("wm:")])
# 当てはめのデータに現れない項の値: as (非対称ループ) = 文献の規則と事前の幅、wm? (ループの中に開いたまま残る正しい対) = ミスマッチの隣の段の平均とばらつき。
# bn (3塩基以上のギャップ) は文献の二重鎖から決まる。文献を使わない当てはめ (--use O,A) のときだけ、ここの値になる
for f, v in (("as", [1.3, 0.0, 0.7, 2.0]), ("bn", [0.0, 0.0, 0.5, 2.0]), ("wm?", [round(float(x), 4) for x in (*wm.mean(0), *wm.std(0))])):
    theta.setdefault(f, v)
params = {
    "about": "2本鎖DNAのモチーフのエネルギー。基準 1 M NaCl、kcal/mol。theta = {特徴量: [55 C の dG, dH, 標準誤差 dG, 標準誤差 dH]}。特徴量の意味は primerta/features.py",
    "theta": theta,
    "salt_coeff": {k: round(float(P["th"][ix["c|" + k]]), 4) for k in ("sym", "bulge") if "c|" + k in ix},
}
for t in ("terminal_mismatch", "dangling_end"):
    params[t] = {k: [v["dH"], v["dS"]] for k, v in L[t].items()}
os.makedirs(out, exist_ok=True)
json.dump(params, open(f"{out}/params.json", "w", encoding="utf8"), ensure_ascii=False, indent=0)
z = np.random.default_rng(1).standard_normal((len(P["names"]), n))
d = np.linalg.solve(P["L"].T, z).T                                  # 共分散 = (L L^T)^-1
use = [k for k in P["names"] if k[:2] in ("g|", "h|")]
names = [("%s|%s" % (k[0], k[2:])) for k in use]
D = d[:, [ix[k] for k in use]]
extra = [(p + "|" + f, theta[f][2 + q]) for f in ("as", "bn", "wm?") for q, p in enumerate("gh") if p + "|" + f not in ix]
if extra:
    D = np.hstack([D, np.random.default_rng(2).standard_normal((n, len(extra))) * [s for _, s in extra]])
    names += [k for k, _ in extra]
np.savez_compressed(f"{out}/posterior.npz", names=np.array(names), delta=D.astype(np.float32))
# 実験計画と追加データでの更新 (experiments/) に使う、g と h の共分散の全体
Li = np.linalg.solve(P["L"], np.eye(len(P["names"])))[:, [ix[k] for k in use]]
C = Li.T @ Li
if extra:
    C = np.block([[C, np.zeros((len(C), len(extra)))], [np.zeros((len(extra), len(C))), np.diag([s ** 2 for _, s in extra])]])
np.savez_compressed(os.path.join(os.path.dirname(os.path.abspath(__file__)), "posterior_cov.npz"), names=np.array(names),
                    mean=np.array([theta[k[2:]]["gh".index(k[0])] for k in names]), cov=C.astype(np.float32))
print(len(theta), "features,", D.shape, "samples")
