"""実験で予測がどれだけ良くなるかを、模擬データで見積もる (README の「期待できる改善」の表)。

  python experiments/simulate_design.py --scan examples/aquatic_16S_scan.tsv [--product 430-950] [--worlds 12]

  1. パラメータの「本当の値」を、今の不確かさの範囲で無作為に1組作る。G50 は、試薬によるばらつきの分布を等分した値を1つずつ使う。
  2. その値に従う測定値を、oligos.csv の鋳型と plates/ の配置について作り (誤差つき)、実験のときと同じ手順 (analyze.py) で解析する。
  3. 実験で測っていない部位について、予測と本当の値の差を調べる。
これを --worlds 組について行い、平均する。同時に動かす数は環境変数 JOBS (既定 12)。

今の不確かさの見積もり (fit/posterior_cov.npz と assay.py の EXTRA) が正しいとしたときの見込みで、実際の改善を保証するものではない。
"""
import argparse
import math
import os
import random
import sys
from multiprocessing import Pool
from statistics import NormalDist

import numpy as np

import analyze as A
from assay import PRIMERS, SCATTER, buffer, count_defects, default_g50, load_cov, proofreading, reagent
from design_oligos import REAL, edit, haplotypes, operations
from primerta.energy import Model, default_model
from primerta.pcr import Evaluator

NEAR = "ギャップの近くにミスマッチ"
TA_LOW = 35.0       # 遅れが出る温度 (今の予測) がこれより低い実在種の部位は、ふつうの PCR では増えないので調べない (C)
MODES = (("予備実験の qPCR だけ", 1, False), ("予備実験の融解と qPCR", 1, True), ("本実験まで", 2, True), ("追加まで", 3, True))       # (名前, 使う鋳型の step, 融解も使うか)


def sites(scan, product, buf):
    """実験で測らない部位 [(分類, プライマー, 部位, 欠陥の数)]。プライマーごとに、実在種で多い順に 40 まで、ギャップから 0〜6 塩基にミスマッチのあるもの 30"""
    used, out = {r["site_aligned_same_sense"].replace("-", "") for r in A.oligos().values()}, []
    for n, P in PRIMERS.items():
        real = [x[:2] for x in haplotypes(n, scan, product)[0]] if scan else []
        both = [edit(P, o) for k, v in operations(P).items() if k.startswith("ギャップ") and "ミスマッチ" in k for o in v]
        random.Random(5).shuffle(both)
        for kind, v, m in ((REAL, real, 40), (NEAR, both, 30)):
            v = [(kind, P, b.replace("-", ""), count_defects(a, b)) for a, b in v if b.replace("-", "") not in used]
            if kind == REAL and v:
                v = [x for x, (_, t) in zip(v, predict(default_model(), default_g50(buf), v, buf)) if t > TA_LOW]
            out += v[:m]
    return out


def predict(model, G50, S, buf, inter=None):
    """試薬 buf での、部位ごとの (完全に合う場合との Tm の差, 遅れが1サイクルになる温度)。inter = 部位ごとの、足し算で表せない効果 (本当の値)"""
    ev, out = Evaluator(model, buffer(buf), preset=reagent(buf), uncertainty=False, G50=G50), []
    own = {P: ev.primer(P).perfect()[0] for P in PRIMERS.values()}
    for q, (_, P, site, _) in enumerate(S):
        if inter:
            ev.inter, ev._cache = inter[q], {}
        h = ev.site(ev.primer(P), site)
        out.append((h.tm - own[P], h.ta_max))
    return np.array(out)


def world(job):
    """「本当の値」1組 -> {表の行: 部位ごとの予測誤差 (Tm の差, 遅れの出る温度)}"""
    seed, z, S, buf = job
    book, old, cond, (IX, C) = A.oligos(), default_model(), buffer(buf), load_cov()
    melt, dev, true, ex, rng = A.simulated(list(book), seed, buf)
    G50 = default_g50(buf) + A.SD_G50 * z
    qpcr = A.simulated_qpcr(A.layout(3), dev, true, ex, rng, G50, buf)
    # 測っていない部位の本当の値。欠陥ごとの、文脈によるずれ (SCATTER) も加える
    shift = [rng.normal(0, SCATTER) / math.sqrt(n) for *_, n in S]
    real = predict(true, G50, S, buf, [{**ex, "level:mm": ex["level:mm"] + x, "level:gap": ex["level:gap"] + x} for x in shift])
    out = {"実験なし": predict(old, default_g50(buf), S, buf) - real}
    for name, step, use_melt in MODES:
        new = old
        if use_melt:
            rows = A.load_melt([r for r in melt if int(book[r["name"]]["step"]) <= step])
            new = Model(A.updated_params(old, IX, A.fit_melt(rows, old, IX, C)))
        g = A.fit_qpcr([r for r in qpcr if int(r["plate"][4]) <= step], new, cond, boot=0, proof=proofreading(buf))["G50"]
        out[name] = predict(new, g, S, buf) - real
    out["パラメータが完全に分かった場合"] = predict(true, G50, S, buf, [ex] * len(S)) - real
    print(f"  {seed} 組目が終わりました", flush=True)
    return {k: np.where(np.isfinite(v), v, np.nan) for k, v in out.items()}


def lenient():
    """日本語を表せない文字コードでも、数字は出す"""
    for f in (sys.stdout, sys.stderr):
        if hasattr(f, "reconfigure"):
            f.reconfigure(errors="replace")


def main(argv=None):
    lenient()
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--scan", help="実在種の結合部位 (primerta scan の出力)")
    ap.add_argument("--product", default="430-950", help="使う産物の長さの範囲 (bp)")
    ap.add_argument("--worlds", type=int, default=12, metavar="N", help="「本当の値」を作る回数")
    a = ap.parse_args(argv)
    buf = A.plate_buffer()
    S = sites(a.scan, a.product, buf)
    kinds = [k for k in (REAL, NEAR) if any(s[0] == k for s in S)]
    print(f"試薬 {buf}。測らない部位: " + "、".join(f"{k} {sum(s[0] == k for s in S)}" for k in kinds))
    with Pool(int(os.environ.get("JOBS", 12)), lenient) as pool:
        r = pool.map(world, [(q + 1, NormalDist().inv_cdf((q + 0.5) / a.worlds), S, buf) for q in range(a.worlds)], chunksize=1)
    print("\n予測誤差 (二乗平均平方根、C)\n\n| | " + " | ".join(f"{k}: Tm の差 | 同: 遅れが出る温度" for k in kinds) + " |\n" + "|---" * (1 + 2 * len(kinds)) + "|")
    for name in r[0]:
        v = [np.mean([np.sqrt(np.nanmean(x[name][[s[0] == k for s in S]] ** 2, 0)) for x in r], 0) for k in kinds]
        print(f"| {name} | " + " | ".join(f"{x:.2f}" for x in np.concatenate(v)) + " |")


if __name__ == "__main__":
    main()
