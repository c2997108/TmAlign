"""不足しているパラメータを埋める実験の、合成オリゴの一覧を作る。

  python experiments/design_oligos.py [--scan SCAN.tsv] [--product 430-950] [--out experiments]      鋳型を選ぶ (10〜20秒)
  python experiments/design_oligos.py --new-common                                                   共通配列を選び直す

プライマーは assay.py の PRIMERS に書く。--product は、--scan の結果のうち使う産物の長さの範囲 (別の場所に付いたものを除くため)

考え方
  1. 今のパラメータの不確かさ (fit/posterior_cov.npz) に、足し算では表せない効果 (EXTRA。多くは実測がない) の不確かさを足す。
  2. 予測したい相手 = 実在種の結合部位 (--scan に `python -m primerta scan` の出力を渡す) と、ギャップとミスマッチを併せもつ一般の部位。
  3. 実在種の部位のうち、多くの種がもつものは必ず測る (MOST 本。ミスマッチ1個の鋳型も、最も多くの種がもつ部位にする)。
  4. 残りは、候補の鋳型を1本測ったとき、2 の dG の予測誤差がどれだけ減るかを計算し、最も減るものから順に選ぶ (種類ごとの本数は QUOTA)。

出力: oligos.csv         鋳型 98 本。step 列: 1 = 予備実験 (8 本)、2 = 本実験で新たに使う分、3 = 追加 (48 本)。
                         tube 列が 1 のもの (完全に合う基準) は、混入を避けるため必ず別のチューブで注文する
      oligos_common.csv  標識プライマーなどの共通オリゴ
"""
import argparse
import csv
import json
import math
import os
import random
import re
import sys
from multiprocessing import Pool

import numpy as np

from assay import COMMON, CONC, CQ_MAX, LOWEST, PRIMERS, Assay, buffer, build, count_defects, default_g50, load_cov
from primerta.energy import default_model
from primerta.hybrid import Duplex, Hairpin
from primerta.motifs import COMP
from primerta.pcr import Coupling
from primerta.scan import revcomp

MODEL = default_model()
COND, PCR = buffer("1M"), buffer("takara_taq")
IX, C0 = load_cov()
T_DESIGN = 55.0
NOISE = 0.45        # 鋳型1本の測定誤差 0.3 と、文脈ごとの説明しきれないずれ 0.35 を合わせた値 (kcal/mol)
PERFECT, REAL, ONE = "完全に合う (基準)", "実在種の配列", "ミスマッチ1個"
# 1プライマーあたりの内訳 (本実験, 追加)。このほかに、完全に合う基準が1本ずつ
QUOTA = [(REAL, 7, 7), ("ギャップの隣にミスマッチ", 4, 4), ("ギャップとミスマッチ (間隔1〜6)", 5, 4), ("ギャップ1塩基", 2, 2), ("3'末端側の欠陥", 3, 3),
         ("2ミスマッチ (間隔0〜3)", 2, 3), (ONE, 1, 1)]
PILOT = [PERFECT, "ギャップ1塩基", "ギャップの隣にミスマッチ", "ギャップとミスマッチ (間隔1〜6)", "3'末端側の欠陥", "2ミスマッチ (間隔0〜3)", ONE, REAL]
MOST = 4            # 実在種の配列のうち、もつ種の多い順に選ぶ本数 (本実験、追加のそれぞれで)
FOLD_MAX = 0.8      # 鋳型オリゴの折りたたみで弱まる結合の上限 (50 C・PCR 緩衝液、kcal/mol)
TM_MIN = 46.0       # 1 M NaCl での Tm がこれより低い鋳型は、PCR 緩衝液で測れないので使わない


class Site:
    """プライマーと、同じ向きに書いた鋳型の部位"""

    def __init__(self, primer, aln_p, aln_s, kind, note="", count=0):
        self.primer, self.ap, self.as_, self.kind, self.note, self.count = primer, aln_p, aln_s, kind, note, count
        self.seq = aln_s.replace("-", "")
        self.P = PRIMERS[primer]
        self.d = Duplex(self.P, "N" + "".join(COMP[c] for c in self.seq) + "N", MODEL, COND)
        self.tm = self.d.tm(COND.conc_eff)
        self.x = self.vector()

    def unusable(self):
        """測れない理由。測れるなら None"""
        if len(build(self.seq)) > max(80, len(build(self.P))):
            return "鋳型が 80 塩基を超える"
        if self.tm < TM_MIN or Assay(self.P, self.seq, MODEL, COND, melt=True).tm() < TM_MIN:
            return "結合が弱すぎる"
        a = Assay(self.P, self.seq, MODEL, PCR)
        if a.site_penalty(50.0) > FOLD_MAX:
            return "鋳型が折りたたむ"
        return f"{LOWEST} C でも遅れが大きすぎる" if a.loss(LOWEST, default_g50("takara_taq")) > CQ_MAX - 1 else None

    def vector(self):
        """55 C の dG の、各パラメータに対する微分"""
        v = np.zeros(len(IX))
        if not math.isfinite(self.tm):
            return v
        g = self.d.tm_gradient(T_DESIGN)
        # tm_gradient は dTm/dtheta = -(dG/dtheta) / slope。共通の slope を掛けて dG の微分に戻す
        T = self.d._T(T_DESIGN)
        G, H = self.d.dG(T_DESIGN), self.d.enthalpy(T_DESIGN)
        s = (G - H) / T - G / T
        for (n, w), x in g.items():
            j = IX.get(f"{w}|{n}")
            if j is not None:
                v[j] = -x * s
        for k, c in Coupling(self.d, {}).expected(T_DESIGN).items():
            v[IX["x|" + k]] += c
        return v


# ---------------------------------------------------------------------- 候補
def edit(P, ops):
    """ops = [(位置 (0から), 種類, 塩基)] を加えた整列 (プライマー, 鋳型)。種類: mm 置換 / del 鋳型に塩基がない / ins 直後に鋳型の余分な塩基"""
    a, b = [], []
    o = {q: (k, x) for q, k, x in ops if k != "ins"}
    ins = {q: x for q, k, x in ops if k == "ins"}
    for q, c in enumerate(P):
        k, x = o.get(q, ("", ""))
        a.append(c)
        b.append("-" if k == "del" else x if k == "mm" else c)
        if q in ins:
            a.append("-")
            b.append(ins[q])
    return "".join(a), "".join(b)


def ambiguous_gap(P, q, k, x):
    """ギャップの位置が1つに決まらない (同じ塩基の並びの中にある) か"""
    if k == "del":
        return P[q] in (P[q - 1], P[q + 1])
    return x in (P[q], P[q + 1])


def operations(P):
    """プライマー P の部位に入れる欠陥の候補 {種類: [ops]}。順番は無作為"""
    n, rnd = len(P), random.Random(1)
    mid = range(5, n - 7)                               # 色素のある 5' 端から5塩基以上、3' 端から7塩基以上離す
    mm = lambda q: [(q, "mm", x) for x in "ACGT" if x != P[q]]
    gap = [(q, "del", "") for q in range(5, n - 7)] + [(q, "ins", x) for q in range(5, n - 8) for x in "ACGT"]
    gap = [g for g in gap if not ambiguous_gap(P, *g)]
    out = {k: [] for k, *_ in QUOTA}
    out["ミスマッチ1個"] = [[m] for q in mid for m in mm(q)]
    out["ギャップ1塩基"] = [[g] for g in gap]
    two = []
    for g in gap:
        right = g[0] + 1
        for sep in (0, 1, 2, 3, 4, 6):
            for q in (g[0] - 1 - sep if g[1] == "del" else g[0] - sep, right + sep):
                if 2 <= q < n - 4 and q != g[0] or (g[1] == "ins" and 2 <= q < n - 4):
                    for m in mm(q):
                        two.append((sep, [g, m]))
    out["ギャップの隣にミスマッチ"] = [o for s, o in two if s == 0]
    out["ギャップとミスマッチ (間隔1〜6)"] = [o for s, o in two if s > 0]
    out["2ミスマッチ (間隔0〜3)"] = [[a, b] for q in mid for s in range(1, 5) if q + s < n - 5 for a in mm(q) for b in mm(q + s)]
    out["3'末端側の欠陥"] = [[m] for q in range(n - 7, n) for m in mm(q)] + [[(q, "del", "")] for q in range(n - 6, n - 2) if not ambiguous_gap(P, q, "del", "")]
    for v in out.values():
        rnd.shuffle(v)
    return out


def candidates(name):
    P = PRIMERS[name]
    return {k: [Site(name, *edit(P, o), k) for o in v[:220]] for k, v in operations(P).items()}


def haplotypes(name, path, product):
    """scan の結果にある実在種の結合部位 -> ([(整列したプライマー, 整列した部位, もつ種の数, 説明)]。種の多い順, 欠陥のある種の数)"""
    side = "FR"[list(PRIMERS).index(name)]
    lo, hi = map(int, product.split("-"))
    count, ex, best, size, n = {}, {}, {}, [], 0
    with open(path, encoding="utf-8-sig") as f:
        tab = "\t" if "\t" in f.readline() else ","            # -o の名前が .csv なら、コンマ区切り
        f.seek(0)
        for r in csv.DictReader(f, delimiter=tab):
            if not r["product"].isdigit():
                continue
            size.append(int(r["product"]))
            if not lo <= size[-1] <= hi:
                continue
            a, b = r[side + "_aln_primer"][3:-3].upper(), r[side + "_aln_target"][3:-3].upper()
            if re.sub("[^A-Z]", "", a) != PRIMERS[name]:
                raise SystemExit(f"{path} は別のプライマーの結果です ({name} の列が {re.sub('[^A-Z]', '', a)})。assay.py の PRIMERS と同じ配列で primerta scan をやり直してください")
            q = [i for i, c in enumerate(a) if c in "ACGT"]
            a, b = a[q[0]:q[-1] + 1], b[q[0]:q[-1] + 1]
            s = "".join(COMP.get(c, c) for c in b)
            if re.search("[^ACGT-]", s) or r.get(side + "_ambiguous", "0") not in ("", "0"):
                continue                                # 不明な塩基 (N など) のある部位は、欠陥があるかどうかも分からない
            n += a != s
            if s.count("-") + a.count("-") > 3:
                continue
            count[a, s] = count.get((a, s), 0) + 1
            ex.setdefault((a, s), r["template"])
            best[a, s] = float(r[side + "_delay_cycles"])
    if not any(lo <= x <= hi for x in size):
        raise SystemExit(f"{path} に、産物の長さが --product {product} に入る種がありません" + (f" (表にある長さは {min(size)}〜{max(size)} bp)" if size else ""))
    v = sorted((k for k in count if k[0] != k[1] and best[k] < 25), key=lambda k: -count[k])
    return [(*k, count[k], ex[k] + (f" など {count[k]} 種" if count[k] > 1 else "")) for k in v], n


def common_sites(real, used, quota):
    """必ず測る部位: ミスマッチ1個の枠には、ミスマッチ1個だけの部位のうち最も多くの種がもつもの。実在種の枠には、残りの多い順に MOST 本"""
    out = []
    for kind, n in ((ONE, quota[ONE]), (REAL, min(MOST, quota[REAL]))):
        for s in real:
            if not n:
                break
            if s.seq in used or s in out or kind == ONE and (count_defects(s.ap, s.as_) > 1 or "-" in s.ap + s.as_):
                continue
            why = s.unusable()
            if why:
                print(f"注意: {s.primer} の部位 {s.seq} ({s.note}) は、{why}ので使いません")
                used.add(s.seq)
                continue
            s.kind = kind
            out.append(s)
            n -= 1
    return out


# ---------------------------------------------------------------------- 選ぶ
def greedy(cands, quota, C, target, ref, used, force=(), rnd=None):
    """target (行 = 予測したい部位) の平均分散が最も減る候補から選ぶ。ref は最初から加える基準の配列、force は必ず選ぶ部位。rnd を渡すと無作為に選ぶ (比較用)"""
    T = target @ C
    var = lambda: float(np.mean(np.einsum("ij,ij->i", T, target)))
    trace = [var()]

    def add(x):
        nonlocal C, T
        Cx = C @ x
        k = 1.0 / (NOISE ** 2 + x @ Cx)
        C = C - k * np.outer(Cx, Cx)
        T = target @ C

    for s in ref:
        add(s.x)
        used.add(s.seq)
    left, picked = dict(quota), []

    def pick(s):
        left[s.kind] -= 1
        used.add(s.seq)
        picked.append(s)
        add(s.x)
        trace.append(var())

    for s in force:
        pick(s)
    while any(left.values()):
        best = None
        for k, n in left.items():
            if not n:
                continue
            c = [s for s in cands[k] if s.seq not in used and s.tm >= TM_MIN]
            if not c:
                left[k] = 0
                continue
            if rnd:
                best = 0.0, k, rnd.choice(c)
                break
            X = np.array([s.x for s in c])
            num = ((T @ X.T) ** 2).mean(0)
            den = NOISE ** 2 + np.einsum("ij,ij->i", X @ C, X)
            q = int(np.argmax(num / den))
            if best is None or num[q] / den[q] > best[0]:
                best = num[q] / den[q], k, c[q]
        if best is None:
            break
        if not rnd and best[2].unusable():
            used.add(best[2].seq)
            continue
        pick(best[2])
    return picked, C, trace


# ---------------------------------------------------------------------- 共通配列
def common_stat(c, cond):
    """共通配列の性質を (名前, 値 (C), 望ましい範囲からのずれ) で順に返す。時間のかかるものほど後"""
    ps, over = list(PRIMERS.values()), lambda x, lim: max(0.0, x - lim)
    own = lambda s: Duplex(s, "".join(COMP[x] for x in s), MODEL, cond, pairs=[(i, i) for i in range(len(s))]).tm(cond.conc_eff)
    bind = lambda a, b: Duplex(a, b[::-1], MODEL, cond).tm(cond.conc_eff)
    full = [build(p, c) for p in ps]
    t = own(c["R"])
    yield "R の Tm", t, 4 * max(0.0, 68 - t, t - 71)
    t = own(c["tail"])
    yield "尾部の Tm", t, 4 * max(0.0, 74 - t)
    # 産物 = R + つなぎ + プライマー、二量体 = R + プライマー。つなぎが長いほど差をつけられる (部位が長いと、つなぎはほとんど残らない)
    gap = [(own(x[:-len(c["tail"])]) - own(c["R"] + revcomp(p)), len(x) - len(c["R"] + p + c["tail"])) for x, p in zip(full, ps)]
    yield "qPCR の産物とプライマー二量体の Tm の差", min(g for g, _ in gap), 4 * sum(max(0.0, 0.35 * n - g) for g, n in gap)
    for k, name, fold, other in (("R", "R", 30, 10), ("tail", "尾部", 40, 12)):
        s = c[k]
        t = max(Hairpin(s, MODEL, cond).tm(), Hairpin(revcomp(s), MODEL, cond).tm())
        yield f"{name}の折りたたみ", t, over(t, fold)
        t = max([bind(s, s)] + [max(bind(s, o), bind(s, revcomp(o))) for o in ps + [c["R"]] * (k == "tail")])
        yield f"{name}とほかの配列の結合", t, over(t, other)
    t = max(Duplex(x[-12:], x[:-15][::-1], MODEL, cond).tm(1e-3, True) for x in full)
    yield "鋳型の 3' 末端が自分に付く Tm", t, over(t, 25)
    t = max(Hairpin(x, MODEL, cond).tm() for x in full)
    yield "鋳型の折りたたみ", t, 1.5 * over(t, 42)


def _search_common(seed, iters=700):
    """共通配列を点変異のくり返しで選ぶ。条件: common_stat() の範囲、6塩基以上の回文がない (二量体を作らない)、
    GG が4か所以上ない (四重鎖を作らない。相補鎖も同じ)、同じ塩基が4つ続かない、つなぎの半分以上が G か C"""
    rnd = random.Random(seed)

    def ok(k, s):
        gc = sum(x in "GC" for x in s) / len(s)
        if k == "spacer":
            return not re.search("A{4}|C{3}|G{3}|T{4}", s) and gc >= 0.5
        runs = max(len(re.findall("G{2,}", s)), len(re.findall("C{2,}", s)))
        pal = any(s[i:i + 6] == revcomp(s[i:i + 6]) for i in range(len(s) - 5))
        return not (re.search("A{4}|C{4}|G{4}|T{4}", s) or runs > 3 or pal) and 0.5 <= gc <= 0.67

    def cost(c, best=math.inf):
        v = 0.0
        for _, _, x in common_stat(c, PCR):
            v += x
            if v > best:                                # 今より悪いと分かった時点でやめる
                break
        return v

    new = lambda k, n: next(x for x in iter(lambda: "".join(rnd.choice("ACGT") for _ in range(n)), None) if ok(k, x))
    c = {"R": new("R", 22), "spacer": new("spacer", 8), "tail": new("tail", 30)}
    v = cost(c)
    for _ in range(iters):
        k = rnd.choice(["R", "tail", "tail", "spacer"])
        q = rnd.randrange(len(c[k]))
        x = c[k][:q] + rnd.choice("ACGT") + c[k][q + 1:]
        if x == c[k] or not ok(k, x):
            continue
        w = cost({**c, k: x}, v)
        if w <= v:
            c, v = {**c, k: x}, w
        if v == 0:
            break
    return v, c


def print_common(c):
    print("  " + "、".join(f"{name} {t:.1f}" for name, t, _ in common_stat(c, PCR)) + " (C)")


def new_common():
    jobs = int(os.environ.get("JOBS", 12))
    with Pool(jobs) as pool:
        best = sorted(pool.imap_unordered(_search_common, range(12)), key=lambda x: x[0])[:3]
    print("よいものから3組。選んだ行を experiments/assay.py の COMMON の行と置き換えてください。ずれ = 望ましい範囲から外れた量の合計 (0 なら、すべて範囲内)\n")
    for v, c in best:
        print(f"COMMON = {json.dumps(c)}\n  ずれ {v:.1f}")
        print_common(c)


def check(primers):
    """プライマーと共通配列の組が使えるかを、時間のかかる計算の前に確かめる。使えないときは、直し方を表示して止まる"""
    if len(primers) != 2:
        raise SystemExit(f"assay.py の PRIMERS には、順方向と逆方向の2本を書いてください (今は {len(primers)} 本)")
    for n, P in primers.items():
        bad = "、".join(sorted(set(P) - set("ACGT")))
        if bad:
            raise SystemExit(f"{n} に A、C、G、T (大文字) 以外の文字があります: {bad}。混合塩基 (R、Y、N など) のあるプライマーは、混ざっている配列のうちの1つに書き直してください")
    for n, P in primers.items():
        x = Assay(P, P, MODEL, PCR).site_penalty(50.0)
        if x > FOLD_MAX:
            raise SystemExit(f"共通配列が {n} の結合部位と折りたたみます (完全に合う鋳型でも、結合が {x:.1f} kcal/mol 弱まる。上限 {FOLD_MAX})。共通配列を選び直してください\n"
                             "  1. python experiments/design_oligos.py --new-common を実行する (約30秒)\n"
                             "  2. 表示された COMMON = {...} の行を、experiments/assay.py の COMMON の行と置き換える\n"
                             "  3. もう一度このプログラムを実行する")
        if len(build(P)) > 80:
            print(f"注意: {n} は {len(P)} 塩基あるので、鋳型は {len(build(P))} 塩基になります (プレートで注文できるのは 80 塩基まで)")


# ---------------------------------------------------------------------- 全体
def record(s, label):
    x, pcr = Assay(s.P, s.seq, MODEL, COND, melt=True), Assay(s.P, s.seq, MODEL, PCR)
    full, G50 = build(s.seq), default_g50("takara_taq")
    return {"name": label, "step": s.step, "tube": int(s.kind == PERFECT), "primer": s.primer, "category": s.kind, "template_5to3": full, "length": len(full),
            "primer_aligned": s.ap, "site_aligned_same_sense": s.as_, "pred_melt_Tm_1M_NaCl": round(x.tm(), 1),
            "pred_melt_Tm_PCR_buffer": round(Assay(s.P, s.seq, MODEL, buffer("takara_taq", CONC), melt=True).tm(), 1),
            "pred_dG55_sd_now": round(s.sd0, 2), "template_fold_loss_50C": round(pcr.site_penalty(50.0), 2),
            **{f"pred_dCq_{t}C": round(min(pcr.loss(float(t), G50), 20.0), 1) for t in (45, 50, 55, 60)}, "note": s.note}


def main(argv=None):
    for f in (sys.stdout, sys.stderr):
        if hasattr(f, "reconfigure"):
            f.reconfigure(errors="replace")     # 日本語を表せない文字コードでも、数字は出す
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--scan", help="実在種の結合部位 (primerta scan の出力)")
    ap.add_argument("--product", default="430-950", help="使う産物の長さの範囲 (bp)")
    ap.add_argument("--out", default=os.path.dirname(os.path.abspath(__file__)))
    ap.add_argument("--new-common", action="store_true", help="共通配列を選び直して表示する")
    a = ap.parse_args(argv)
    if a.new_common:
        return new_common()
    check(PRIMERS)
    os.makedirs(a.out, exist_ok=True)
    real, species = {n: [] for n in PRIMERS}, {n: 0 for n in PRIMERS}
    for n in PRIMERS if a.scan else ():
        v, species[n] = haplotypes(n, a.scan, a.product)
        real[n] = [Site(n, x, y, REAL, note, c) for x, y, c, note in v[:60]]
        print(f"{n}: 欠陥のある種 {species[n]}、その部位の種類 {len(v)}")
    rows, C, trace, used, cands, targets = [], C0, {}, {n: set() for n in PRIMERS}, {}, {}
    for n in PRIMERS:
        cands[n] = {**candidates(n), REAL: real[n]}
        # 予測したい相手: 実在種の部位と、ギャップ + ミスマッチの一般の部位を半分ずつ
        rnd = random.Random(2)
        pool = cands[n]["ギャップの隣にミスマッチ"] + cands[n]["ギャップとミスマッチ (間隔1〜6)"]
        x = rnd.choices(real[n], weights=[s.count for s in real[n]], k=200) if real[n] else []
        targets[n] = np.array([s.x for s in x + rnd.sample(pool, min(200, len(pool)))])
    refs = {n: Site(n, P, P, PERFECT) for n, P in PRIMERS.items()}
    every = [s for n in PRIMERS for v in cands[n].values() for s in v] + list(refs.values())
    use = np.nonzero(np.any([np.any([s.x != 0 for s in every], axis=0)] + [np.any(t != 0, axis=0) for t in targets.values()], axis=0))[0]
    C = C0[np.ix_(use, use)]                            # どの候補にも出てこないパラメータは計算から外す
    for s in every:
        s.sd0 = math.sqrt(max(0.0, float(s.x @ C0 @ s.x)))
        s.x = s.x[use]
    targets = {n: t[:, use] for n, t in targets.items()}
    rand = {n: [] for n in PRIMERS}
    for seed in range(5):                               # 比較: 同じ内訳で無作為に選んだ場合 (本実験の分)
        r, c = random.Random(seed), C
        for n in PRIMERS:
            _, c, tr = greedy(cands[n], [q[:2] for q in QUOTA], c, targets[n], [refs[n]], set(), rnd=r)
            rand[n].append(tr[-1])
    for step in (2, 3):
        for n in PRIMERS:
            ref, quota = [refs[n]] if step == 2 else [], {q[0]: q[step - 1] for q in QUOTA}
            picked, C, trace[n, step] = greedy(cands[n], quota, C, targets[n], ref, used[n], common_sites(real[n], used[n], quota))
            for k, m in quota.items():
                got = sum(s.kind == k for s in picked)
                if got < m:
                    why = "--scan の指定がない" if k == REAL and not a.scan else "使える候補が足りない"
                    print(f"注意: {n} の「{k}」は、{'本実験' if step == 2 else '追加'}の {m} 本のうち {got} 本しか選べませんでした ({why})")
            for s in ref + picked:
                s.step = step
            rows += ref + picked
    first = next(iter(PRIMERS))
    for k in PILOT:                                     # 予備実験は1つ目のプライマーだけにして、標識プライマーを1本で済ませる
        c = [s for s in rows if s.kind == k and s.primer == first and s.step == 2]
        if not c:
            print(f"注意: 予備実験に「{k}」の鋳型を入れられません (選ばれた鋳型がない)")
            continue
        # 実在種の部位は最も多くの種がもつもの、3' 側の欠陥は遅れが測りやすい大きさ (約4サイクル) のものを選ぶ
        ext = lambda s: abs(Assay(s.P, s.seq, MODEL, PCR).terms(45.0)[1] - 4.0) if k.startswith("3'") else 0.0
        max(c, key=lambda s: (s.count, -ext(s))).step = 1
    order = [PERFECT] + [k for k, *_ in QUOTA]
    rows.sort(key=lambda s: (s.step, s.primer, order.index(s.kind)))
    out = [record(s, f"T{q + 1:02d}") for q, s in enumerate(rows)]

    def write(path, data):
        with open(os.path.join(a.out, path), "w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, list(data[0]))
            w.writeheader()
            w.writerows(data)

    write("oligos.csv", out)
    write("oligos_common.csv", [
        *({"name": f"{n}_TxR", "sequence_5to3": P, "modification": "5'-Texas Red, HPLC精製", "use": "蛍光融解"} for n, P in PRIMERS.items()),
        {"name": "tail_BHQ1", "sequence_5to3": revcomp(COMMON["tail"]), "modification": "3'-BHQ-1, HPLC精製", "use": "蛍光融解 (すべての鋳型に共通)"},
        *({"name": n, "sequence_5to3": P, "modification": "なし", "use": "温度勾配 qPCR"} for n, P in PRIMERS.items()),
        {"name": "common_R", "sequence_5to3": COMMON["R"], "modification": "なし", "use": "温度勾配 qPCR の逆向きプライマー (すべての鋳型に共通)"},
        {"name": "tail", "sequence_5to3": revcomp(COMMON["tail"]), "modification": "なし", "use": "common_R と組にして、鋳型の量を測る (すべての鋳型に共通)"}])
    print("\n共通配列の性質")
    print_common(COMMON)
    f = [r["template_fold_loss_50C"] for r in out]
    print(f"鋳型の折りたたみで弱まる結合 (50 C、kcal/mol): 中央値 {np.median(f):.2f}、最大 {max(f):.2f}")
    print(f"{len(out)} 本。鋳型の長さ {min(r['length'] for r in out)}〜{max(r['length'] for r in out)}、重複 {len(out) - len({r['template_5to3'] for r in out})}")
    long = [f"{r['name']} ({r['length']})" for r in out if r["length"] != 80]
    if long:
        print("注意: 80 塩基でない鋳型があります: " + "、".join(long))
    if a.scan:
        print("部位そのものを測る種の数 (欠陥のある種のうち)")
        for n in PRIMERS:
            v = [sum(s.count for s in rows if s.primer == n and s.step <= k) for k in (1, 2, 3)]
            print(f"  {n}: {species[n]} 種のうち、予備実験 {v[0]}、本実験まで {v[1]} ({100 * v[1] / max(1, species[n]):.0f} %)、追加まで {v[2]}")
    print("予測したい部位の dG(55 C) の誤差のうち、パラメータの不確かさによる分 (kcal/mol の二乗平均平方根)")
    for n in PRIMERS:
        x, y = trace[n, 2], trace[n, 3]
        print(f"  {n}: 今 {math.sqrt(x[0]):.2f} → 本実験の最初の8本 {math.sqrt(x[min(8, len(x) - 1)]):.2f} → 本実験の全部 {math.sqrt(x[-1]):.2f} (無作為に選ぶと {math.sqrt(np.mean(rand[n])):.2f}) → 追加まで {math.sqrt(y[-1]):.2f}")
    print("oligos.csv と oligos_common.csv を書きました。次に make_plates.py で、注文用の一覧と配置を作り直してください")


if __name__ == "__main__":
    main()
