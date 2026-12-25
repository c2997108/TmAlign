"""oligos.csv から、注文用の一覧とプレート配置を作る。order/ と plates/ にある前回の step*.csv は消して作り直す。

  python experiments/make_plates.py [--buffer takara_taq] [--primer 0.3 など実際の反応条件] [--g50 -8.1]        (数秒)

--buffer  実際に使う PCR 試薬 (python -m primerta buffers の ID)。蛍光融解の緩衝液の1つと、qPCR の温度の範囲の計算に使う
--g50     予備実験で求めた試薬の定数。遅れの出る温度が正しく見積もれるので、測れる点が増える

order/   step<n>_tubes.csv   1本ずつチューブで注文するもの (完全に合う鋳型、標識オリゴ、プライマー)
         step<n>_plate.csv   96 ウェルプレートの左半分 (A1〜H6、48 本) で注文する鋳型
plates/  *_melt_*.csv        蛍光融解の配置。name, buffer, plate は analyze.py melt の入力とそろえてある
         *_qpcr_*.csv        温度勾配 qPCR の配置。Ta は機械が表示する各行の実際の温度に書き直し、Cq の列を足して使う
                             名前が _tail で終わる行は、プライマーを tail に替えて鋳型の量を測るウェル
"""
import argparse
import csv
import glob
import math
import os
import sys

import numpy as np

from assay import CQ_MAX, CQ_MIN, LOWEST, PRIMERS, Assay, add_options, buffer, default_g50, options, proofreading, reagent
from primerta.energy import default_model
from primerta.pcr import Evaluator

HERE = os.path.dirname(os.path.abspath(__file__))
SPAN = 16.0                                              # 温度勾配の幅 (C)
GRID = np.arange(38.0, 80.0)                             # 遅れを計算する温度 (C)
FIRST, SECOND = PRIMERS
LABEL = {"Texas Red": 18000, "BHQ-1": 10000}             # 標識の値段 (円)
HEAD = {"well,name,buffer,plate,quencher,primer", "well,name,Ta,plate,copies,primer"}      # plates/ に書く表の見出し (融解、qPCR)


def read(name):
    with open(os.path.join(HERE, name), encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def write(folder, name, rows):
    with open(os.path.join(HERE, folder, name), "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)


well = lambda r, c: f"{'ABCDEFGH'[r]}{c + 1}"
by_well = lambda x: (x["well"][0], int(x["well"][1:]))             # A1, A2, ..., A12, B1, ... (装置の書き出しと同じ順)


def measured():
    """plates/ の step*.csv のうち、見出しがこのプログラムの書いたものと違うもの (測定値の列を足した配置表や、装置のデータ)"""
    out = []
    for f in sorted(glob.glob(os.path.join(HERE, "plates", "step*_*.csv"))):
        with open(f, "rb") as g:
            if g.readline().decode("utf-8-sig", "replace").strip() not in HEAD:
                out.append(os.path.basename(f))
    return out


# ---------------------------------------------------------------------- 注文
def order_row(name, seq, five="", three=""):
    pur = "HPLC" if five or three else "逆相カラム(定額オリゴ)" if len(seq) <= 30 else "逆相カラム(ウルトラオリゴ)"
    return {"name": name, "sequence_5to3": seq, "length": len(seq), "5'修飾": five, "3'修飾": three, "精製": pur}


def yen(r, plate=False):
    """オリゴ1本の値段 (円、税別。FASMAC 2025年7月の価格表をもとにした目安)"""
    n, label = len(r["sequence_5to3"]), r.get("5'修飾") or r.get("3'修飾")
    if label:
        return LABEL[label] + 220 * n + 1100 + 4400
    return 22 * n if plate else 990 if n <= 30 else 55 * n + 100


# ---------------------------------------------------------------------- 蛍光融解
def melt(name, ts, reps, buffers, blank=False):
    """列 = 緩衝液 x くり返し、行 = 鋳型 (16本なら左右2段に分ける)"""
    out = []
    for q, t in enumerate(ts):
        r, c = q % 8, 6 * (q // 8)
        # 予備実験では、消光オリゴのないウェルも置く: 色素そのものの温度依存を引くため
        for quencher, n in (("あり", reps), ("なし", 2 if blank else 0)):
            for b in buffers:
                for _ in range(n):
                    out.append({"well": well(r, c), "name": t["name"], "buffer": b, "plate": name, "quencher": quencher, "primer": t["primer"] + "_TxR"})
                    c += 1
    write("plates", f"{name}.csv", sorted(out, key=by_well))


# ---------------------------------------------------------------------- 温度勾配 qPCR
def usable(d, base, lo, shift=0.0):
    """最低温度 lo のプレートで、測定に使える行の数: 遅れ d が CQ_MIN〜CQ_MAX で、完全な鋳型自身は遅れない (base が小さい) 行。shift = 予測からのずれ (C)"""
    T = lo + SPAN * np.arange(8) / 7 - shift
    x = np.interp(T, GRID, d)
    return int(((x >= CQ_MIN) & (x < CQ_MAX) & (np.interp(T, GRID, base) < 0.25)).sum())


def choose_range(curves, base, ta):
    """プレートの最低温度 (C)。予測が 2 C ずれても、どの鋳型にも使える行がなるべく多く残る温度にする (平方根の和は、行の少ない鋳型を優先するため)。
    ほとんど差がないなら、プライマー対の推奨アニーリング温度 ta を含む範囲を選ぶ"""
    score = {lo: sum(math.sqrt(usable(d, base, lo, h)) for d in curves for h in (-2.0, 0.0, 2.0)) for lo in range(LOWEST, 61)}
    near = [lo for lo, s in score.items() if s >= 0.95 * max(score.values())]
    return max(near, key=lambda lo: (lo <= ta <= lo + SPAN, score[lo]))


def qpcr(name, perfect, ts, lo, tails=()):
    """行 = 温度8点、列 = 完全対 (3段階の希釈)、欠陥のある鋳型 8 本まで、鋳型なし。tails: 最後の列で量を測る鋳型 (各行に1本)"""
    cols = [(perfect["name"], 1e6), (perfect["name"] + "_1/10", 1e5), (perfect["name"] + "_1/100", 1e4)] + [(t["name"], 1e6) for t in ts] + [("NTC", 0)]
    ta = lambda r: round(lo + SPAN * (7 - r) / 7, 1)
    row = lambda r, c, n, k, p: {"well": well(r, c), "name": n, "Ta": ta(r), "plate": name, "copies": int(k), "primer": p}
    out = [row(r, c, n, k, perfect["primer"]) for r in range(8) for c, (n, k) in enumerate(cols)]
    out += [row(r, len(cols), t["name"] + "_tail", 1e6, "tail") for r, t in enumerate(tails)]
    write("plates", f"{name}.csv", sorted(out, key=by_well))


def copies(name, ts, perfect):
    """鋳型の量を測るプレート。プライマーは tail と common_R、温度は 60 C で一定。完全に合う鋳型は3ウェルずつ"""
    names = [t["name"] for t in ts] + [p["name"] for p in perfect for _ in range(3)] + ["NTC"] * 2
    write("plates", f"{name}.csv", sorted(({"well": well(q % 8, q // 8), "name": n if n == "NTC" else n + "_tail", "Ta": 60.0, "plate": name, "copies": 0 if n == "NTC" else 10 ** 6, "primer": "tail"}
                                           for q, n in enumerate(names)), key=by_well))


def main(argv=None):
    for f in (sys.stdout, sys.stderr):
        if hasattr(f, "reconfigure"):
            f.reconfigure(errors="replace")     # 日本語を表せない文字コードでも、数字は出す
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--buffer", default="takara_taq", metavar="ID", help="実際に使う PCR 試薬 (一覧は python -m primerta buffers)")
    ap.add_argument("--g50", type=float, metavar="kcal/mol", help="予備実験で求めた試薬の定数 (analyze.py qpcr)")
    add_options(ap)
    a = ap.parse_args(argv)
    kw, _ = options(a)
    if measured():
        raise SystemExit("測定値を書き込んだ配置表か、ほかのデータが plates/ にあります: " + "、".join(measured()) + "\n作り直すと消えるので、別のフォルダー (結果/ など) に移してから、もう一度実行してください")
    cond, G50, model = buffer(a.buffer, **kw), default_g50(a.buffer) if a.g50 is None else a.g50, default_model()
    T, common = read("oligos.csv"), {r["name"]: r["sequence_5to3"] for r in read("oligos_common.csv")}
    if [x for x in common.items() if x[0] in PRIMERS] != list(PRIMERS.items()):          # 順番も同じか
        raise SystemExit("oligos.csv は、今の assay.py の PRIMERS とは別のプライマーか、別の順番で設計したものです。先に python experiments/design_oligos.py を最後まで実行してください")
    step = lambda n: [t for t in T if t["step"] == str(n)]
    perfect = {t["primer"]: t for t in T if t["tube"] == "1"}
    for d in ("order", "plates"):
        os.makedirs(os.path.join(HERE, d), exist_ok=True)
        for f in glob.glob(os.path.join(HERE, d, "step*_*.csv")):
            os.remove(f)

    # 注文
    lab = lambda n: order_row(n, common[n], "Texas Red" if n.endswith("TxR") else "", "BHQ-1" if n == "tail_BHQ1" else "")
    tube = {1: [order_row(t["name"], t["template_5to3"]) for t in step(1)] + [lab(n) for n in (FIRST + "_TxR", "tail_BHQ1", FIRST, "common_R", "tail")],
            2: [order_row(perfect[SECOND]["name"], perfect[SECOND]["template_5to3"])] + [lab(n) for n in (SECOND + "_TxR", SECOND)], 3: []}
    plate = {2: [t for t in T if t["step"] in "12" and t["tube"] != "1"], 3: step(3)}
    cost = {n: sum(map(yen, r)) for n, r in tube.items()}
    label = sum(yen(r) for r in tube[1] if r["5'修飾"] or r["3'修飾"])
    for n in (1, 2):
        write("order", f"step{n}_tubes.csv", tube[n])
    for n, ts in plate.items():
        if ts:
            r = [{"well": well(q % 8, q // 8), "name": t["name"], "sequence_5to3": t["template_5to3"], "length": len(t["template_5to3"])} for q, t in enumerate(ts)]
            write("order", f"step{n}_plate.csv", r)
            few = max(0, 48 - len(r))                    # FASMAC のプレートは1枚 48 本から
            cost[n] += sum(yen(x, True) for x in r) + few * yen(r[0], True)
            if few:
                print(f"注意: order/step{n}_plate.csv は {len(r)} 本ですが、FASMAC のプレートの注文は1枚 48 本からです。足りない {few} 本は、どれかの鋳型を重ねて頼んで埋めてください (下のオリゴ代は 48 本での値)")

    # 配置
    ev = Evaluator(model, cond, preset=reagent(a.buffer), uncertainty=False, G50=G50)
    pair_ta = ev.standard_ta([ev.primer(P) for P in PRIMERS.values()])
    delay = lambda t: Assay(PRIMERS[t["primer"]], t["site_aligned_same_sense"].replace("-", ""), model, cond, proofreading=proofreading(a.buffer)).losses(GRID, G50)
    base = {n: delay(t) for n, t in perfect.items()}
    curve = {t["name"]: np.minimum(delay(t) - base[t["primer"]], CQ_MAX) for t in T if t["tube"] != "1"}
    onset = lambda t: next((x for x, d in zip(GRID, curve[t["name"]]) if d >= 4), GRID[-1])     # 遅れが約4サイクルになる温度
    print(f"試薬 {a.buffer}、G50 {G50:.2f} kcal/mol。プライマー対の推奨アニーリング温度 {pair_ta:.1f} C\nqPCR の温度の範囲と、鋳型ごとの使える行の数 (8行のうち、遅れが {CQ_MIN}〜{CQ_MAX:.0f} サイクルになるもの)")

    unseen = []

    def gradient(name, p, ts, **kw):
        lo = choose_range([curve[t["name"]] for t in ts], base[p], pair_ta)
        qpcr(name, perfect[p], ts, lo, **kw)
        n = {t["name"]: usable(curve[t["name"]], base[p], lo) for t in ts}
        unseen.extend(k for k in n if not n[k])
        print(f"  {name}: {lo}〜{lo + SPAN:.0f} C   " + " ".join(f"{k}:{v}" for k, v in n.items()))

    buffers = "1M", a.buffer
    melt("step1_melt_1", step(1), 4, buffers, blank=True)
    gradient("step1_qpcr_1", FIRST, [t for t in step(1) if t["tube"] != "1"], tails=step(1))
    for n, ts in plate.items():
        if not ts:
            continue
        # 融解: 1枚に完全対2本と欠陥14本。プライマーの種類を各プレートに混ぜ、プレートのずれと区別できるようにする
        x, y = ([t for t in ts if t["primer"] == p] for p in perfect)
        mix = [t for pair in zip(x, y) for t in pair] + x[len(y):] + y[len(x):]
        for q in range(0, len(mix), 14):
            melt(f"step{n}_melt_{q // 14 + 1}", list(perfect.values()) + mix[q:q + 14], 3, buffers)
        for p, v in zip(perfect, (x, y)):               # qPCR: 遅れが出始める温度の近い鋳型を同じプレートに集める
            v = sorted(v, key=onset)
            for q in range(0, len(v), 8):
                gradient(f"step{n}_qpcr_{p}_{q // 8 + 1}", p, v[q:q + 8])
        copies(f"step{n}_qpcr_tail_1", ts, perfect.values())
    if unseen:
        print(f"注意: {'、'.join(unseen)} は、どの行でも遅れを測れない見込みです (完全に合う鋳型と同じように増えるか、ほとんど増えない)")
    print("order/ と plates/ に書きました")
    print(f"オリゴ代の目安 (円、税別): 予備実験 {cost[1]:,} (qPCR だけなら {cost[1] - label:,})、本実験 {cost[2]:,} (予備実験が qPCR だけだった場合は、"
          f"{FIRST}_TxR と tail_BHQ1 の {label:,} を足して {cost[2] + label:,})、追加 {cost[3]:,}。予備実験から追加まで {sum(cost.values()):,}")


if __name__ == "__main__":
    main()
