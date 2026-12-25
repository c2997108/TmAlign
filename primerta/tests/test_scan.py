"""scan の計算の流れ。まとめて計算しても、見込みのない場所を除いても、GPU を使っても、結果が変わらないこと。 python -m pytest tests -q"""
import argparse
import itertools
import math
import os
import random
import sys
from collections import Counter

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from primerta import cli, scan   # noqa: E402
from primerta.cli import LEVEL, OUT, TEMPS, bundles, columns, primers, product_length, scan_part, spot, temperature, whole   # noqa: E402
from primerta.conditions import Conditions   # noqa: E402
from primerta.energy import default_model   # noqa: E402
from primerta.motifs import IUPAC   # noqa: E402
from primerta.pcr import RULES, level   # noqa: E402
from primerta.scan import revcomp   # noqa: E402

SAR, SBR = "CGCCTGTTTATCAAAAACAT", "CCGGTCTGAACTCAGATCACGT"


def setup(monkeypatch, f, r=None, **kw):
    """scan の引数 -> 計算用の (Evaluator, 引数)"""
    a = argparse.Namespace(**{**dict(buffer="takara_taq", params=None, ta=None, tailed=False, g50=None, circular=False, max_product=5000, forward=f, reverse=r, threads=1),
                              **dict.fromkeys(("mono", "mg", "dntp", "primer", "dmso", "formamide", "shift")), **kw})
    monkeypatch.setattr(cli, "_EV", None)
    cli._init(a)
    a.scan_ta = temperature(cli._EV, primers(cli._EV, a))
    return cli._EV, a


def templates(rng, f, r, n):
    """F と R の部位 (ミスマッチやギャップのあるもの、弱いもの) が、いろいろな向きに並んだ鋳型"""
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))

    def site(s):
        s = [rng.choice(IUPAC[c]) for c in s]
        for _ in range(rng.choice((0, 0, 1, 2, 3, 5, 7))):
            q, w = rng.randrange(len(s)), rng.random()
            if w < .7:
                s[q] = rng.choice("ACGT")
            elif w < .8:
                s[q] = rng.choice("NRYSWK")
            else:
                s[q:q + (w < .9)] = rnd(rng.randrange(3)) if w < .9 else rnd(rng.randrange(1, 7))
        return "".join(s)

    out = []
    for _ in range(n):
        parts = [site(rng.choice((f, r))) for _ in range(rng.choice((1, 2, 2, 4, 6)))]
        s = "".join(rnd(rng.choice((0, 3, 40, 200))) + (x if rng.random() < .5 else revcomp(x)) for x in parts) + rnd(rng.choice((0, 5, 60)))
        out.append(s[rng.choice((0, 0, 4)):])
    return out


def facing(f, r, ring):
    """向かい合う2本が作る産物の長さ。f, r = (- 鎖か, 開始, 終了)"""
    x, y = (f, r) if r[0] else (r, f)
    return next((y[2] + lap - x[1] + 1 for lap in sorted({0, ring}) if x[1] <= y[1] + lap and x[2] <= y[2] + lap), 0) if f[0] != r[0] else 0


def plain(ev, a, seq):
    """まとめ計算も絞り込みもせず、候補を1か所ずつ全部計算して選ぶ -> (部位, 産物の長さ, note)。scan_one と同じ規則を、別に書いたもの"""
    L, ps = len(seq), primers(ev, a)
    ring = L if a.circular else 0
    spots = [[x for x in ev.spots(p, whole(seq, a), 60, margin=10.0) if not ring or 10 < x.start <= L + 10] for p in ps]
    product = lambda *x: facing(*((h.strand == "-", h.start, h.end) for h in x), ring)

    out = []
    if a.reverse:
        c = [(round(max(f.dG, r.dG), 2), min(f.dG, r.dG), product(f, r), f, r) for f, r in itertools.product(*spots) if 0 < product(f, r) <= a.max_product]
        for g, _, _, f, r in sorted(c, key=lambda v: v[:3])[:6]:
            if g < min(x[0] for x in c) + 5.0:
                h = [ev.at(p, x, a.scan_ta) for p, x in zip(ps, (f, r))]
                out.append((ev.pair_delay(h), min(z.tm for z in h), product(*h), h))
        out = [x for x in out if x[1] > 0 and x[2]]
        out = [x for x in out if x[0] <= min(y[0] for y in out) + 0.5]
        out = [x for x in out if x[1] >= max(y[1] for y in out) - 1.0]
    use, n = min(out, key=lambda x: x[2])[:1:-1] if out else (None, None)
    if use and level(ev.pair_delay(use)) != "低い":
        return use, n, ""
    x = [max(sorted(v, key=lambda z: z.dG)[:6], key=lambda z: ev.binding(p, *ev.window(p, z)).plain_tm(), default=None) for p, v in zip(ps, spots)]
    x = [z and ev.at(p, z, a.scan_ta) for p, z in zip(ps, x)]
    ok = all(h and h.tm > 0 for h in x)
    if not a.reverse or not ok:
        return (x, None, "" if ok else "no_site") if use is None else (use, n, "")
    if use is None or level(ev.pair_delay(x)) != "低い":
        n = product(*x)
        return x, n if 0 < n <= a.max_product else None, "not_facing" if not n else f"too_long:{n}" if n > a.max_product else ""
    return use, n, ""


@pytest.mark.parametrize("f, r, n, kw", [(SAR, None, 14, {}), (SAR, SBR, 14, {}), (SAR, SBR, 10, dict(circular=True, max_product=400)), (SBR, SAR, 8, dict(ta=62.0, buffer="neb_q5")),
                                         (SAR, SBR, 8, dict(ta=45.0, tailed=True, circular=True)), ("GGWACWGGWTGAAC", "TANACYTCNGGRTG", 5, {}), ("GGGCGCAAGCTTTTGCGCCC", None, 6, dict(ta=60.0))])
def test_the_result_does_not_depend_on_how_it_is_calculated(monkeypatch, f, r, n, kw):
    ev, a = setup(monkeypatch, f, r, **kw)
    seqs = templates(random.Random(f + str(kw)), f, r or f, n)
    rows = scan_part([(f"t{k}", s, None) for k, s in enumerate(seqs)])
    notes = set()
    for s, (row, levels) in zip(seqs, rows):
        use, product, note = plain(ev, a, s)
        want = []
        for h in use:
            want += [(h.start - 1) % len(s) + 1, (h.end - 1) % len(s) + 1, h.strand] + columns(h) if h else ["NA"] * (3 + len(OUT))
        assert row[1:3] == [len(s), product or "NA"] and row[8:] == want and (row[7] == note or not note and row[7].startswith("partial_site"))
        if not note:
            assert row[5:7] == [f"{ev.pair_delay(use):.1f}", LEVEL[level(ev.pair_delay(use))]] and levels == [level(ev.pair_delay(use, t)) for t in TEMPS]
        notes.add(note.split(":")[0])
    alone = [scan_part([(f"t{k}", s, None)])[0] for k, s in enumerate(seqs[:4])]                  # まとめ方によっても変わらない
    assert alone == rows[:4]


def test_least_loss_never_exceeds_the_real_delay(monkeypatch):
    """見込みのない組を除くのに使う下限"""
    for f, r, kw in ((SAR, SBR, dict(ta=50.0)), (SAR, SBR, dict(ta=66.0)), (SAR, SBR, dict(ta=58.0, tailed=True)), ("GGWACWGGWTGAAC", "TANACYTCNGGRTG", dict(ta=48.0))):
        ev, a = setup(monkeypatch, f, r, **kw)
        ps, near = primers(ev, a), 0
        for s in templates(random.Random(3), f, r, 6):
            v = [[ev.window(p, x) for x in sorted(ev.spots(p, s, 3, margin=10.0), key=lambda x: x.dG)[:3]] for p in ps]
            low = [[ev.least_loss(g, a.scan_ta) for g in ev.least_dG(p, w, [a.scan_ta] * len(w))] for p, w in zip(ps, v)]
            hits = [ev.sites(p, w, a.scan_ta) for p, w in zip(ps, v)]
            for (x, h), (y, g) in itertools.product(*(zip(q, w) for q, w in zip(low, hits))):
                late, least = ev.pair_delay([h, g]), min(x + y, RULES["loss_cap"])
                assert least <= late + 1e-9
                near += least > 0.5 * late > 1
            for p, w, h in zip(ps, v, hits):                            # 折りたたみは結合を弱めるだけ
                assert all(g <= x.dG + 1e-9 for g, x in zip(ev.least_dG(p, w, [a.scan_ta] * len(w)), h))
        assert near                                                     # 下限は、役に立つくらい本当の値に近い


@pytest.mark.parametrize("seq, kw", [(SAR, {}), (SBR, dict(buffer="neb_q5", dmso=5.0)), (SAR[:7], {}), (SAR * 2, {}), ("ACACACACGGGGTTTTACG", dict(buffer="toyobo_kod_one")), ("GGWACWGGWTGAAC", {}), ("TANACYTCNGGRTG", dict(buffer="neb_q5")), ("CCRAANNNSWSTTYGG", {})])
def test_sieve_is_the_duplex_energy_or_a_little_below(monkeypatch, seq, kw):
    """ふるいの値は、混合塩基がなければ二重鎖の dG そのもの。混合塩基があれば、それより少しだけ低い"""
    ev, a = setup(monkeypatch, seq, **kw)
    p, = primers(ev, a)
    items = [ev.window(p, x) for s in templates(random.Random(seq), seq, seq, 8) for x in ev.spots(p, s, 6, margin=20.0)]
    items += [("", "", ""), ("A", "", ""), ("ACGTACGT", "", "C"), (seq.translate(str.maketrans("WYNRS", "AAAAA")) * 5, "A", "")]
    T = np.random.default_rng(0).uniform(21, 79, len(items))
    want = np.array([ev.binding(p, *x).pool.dG(t) for x, t in zip(items, T)])
    got = ev.least_dG(p, items, T)
    known = np.isfinite(got)
    odd = [bool(set("".join(x)) - set("ACGTN")) or len("".join(x)) > 62 for x in items]
    assert (got[odd] == -math.inf).all() and np.array_equal(got[~np.array(odd)] == math.inf, want[~np.array(odd)] == math.inf) and known.sum() > 20
    d = want[known] - got[known]
    assert -1e-10 < d.min() and (d.max() < 1e-10 if p.n_var == 1 else 1e-9 < d.max() < 2.0)
    assert np.array_equal(got[:5], ev.least_dG(p, items[:5], T[:5]))                              # いっしょに計算する部位によらない


def test_sieve_above_80_degrees(monkeypatch):
    """混合塩基の書き分けのうち、80 C でほとんど効かないものは除いてある。もっと高い温度では効いてくるので、その分を見込む"""
    ev, a = setup(monkeypatch, "TGYCKTGVGHCAT", buffer="kapa_hifi_hs_readymix")
    p, x = primers(ev, a)[0], ("TGCCGTGCGCCAT", "C", "C")
    assert ev.least_dG(p, [x], [93.5])[0] <= ev.binding(p, *x).pool.dG(93.5) + 1e-9


def test_sites_with_different_neighbors_are_different(monkeypatch):
    """配列が同じでも、両隣の塩基が違えば、別の部位として計算する"""
    ev, a = setup(monkeypatch, "T" * 22, ta=50.0)
    asks = [("site", 0, ("T" * 34, x, y), None) for x, y in itertools.product("ACGT", repeat=2)]
    known = {**cli.answer(ev, primers(ev, a), 50.0, asks[:1]), **cli.answer(ev, primers(ev, a), 50.0, asks)}
    for k in asks:
        ev.done.clear()
        assert cli.answer(ev, primers(ev, a), 50.0, [k])[k].tm == pytest.approx(known[k].tm, abs=1e-9)
    assert len({round(h.tm, 6) for h in known.values()}) > 3


def test_each_site_of_a_ring_is_counted_once(monkeypatch):
    ev, a = setup(monkeypatch, SAR, circular=True)
    p, = primers(ev, a)
    s = "".join(random.Random(1).choices("ACGT", k=9)) + SAR + "".join(random.Random(2).choices("ACGT", k=271))
    t = cli.places(p.scanner.many([whole(s, a)], 10 ** 6, 1e9)[0], len(SAR), len(whole(s, a)), len(s))
    at = [(m, (x - 1) % len(s)) for m, x in zip(t[1].tolist(), t[2].tolist())]
    assert len(at) == len(set(at)) > 9


def test_products_do_not_fill_the_memory(monkeypatch):
    """産物の計算は、小さければ覚えておき、大きければ (アダプターごと入れた長いプライマーなど) 捨てる"""
    for f, kept in ((SAR, True), ("ACACTCTTTCCCTACACGACGCTCTTCCGATCTNNNNNN" + "GTCGGTAAAACTCGTGCCAGC", False)):
        ev, a = setup(monkeypatch, f, ta=50.0)
        size = []
        for k in range(4):
            scan_part([("t", s, None) for s in templates(random.Random(k), f, f, 3)])
            size.append(sum(b.pool.E.nbytes for b in primers(ev, a)[0]._product.values() if not isinstance(b, float)))
        assert max(size) < 2e7 and (min(size) > 0) == kept


# ---- 部位の選び方
def test_equal_sites_are_chosen_in_the_same_way(monkeypatch):
    """同じ場所を少しずらして切り出した2つの候補は、Tm の差が丸め誤差ほどしかないことがある。どちらを選ぶかで、ほかの列が少し変わる"""
    ev, a = setup(monkeypatch, SAR, SBR)
    seq = "AAGCCTCGCCTGTTTACCAAAAAC"
    for part in ([seq], [seq] + templates(random.Random(1), SAR, SBR, 5), templates(random.Random(2), SAR, SBR, 3) + [seq]):
        row = scan_part([(s, s, None) for s in part])[part.index(seq)][0]
        x = dict(zip(OUT, row[11 + len(OUT) + 3:]))
        assert (x["dG_Ta"], x["bound"]) == ("-2.54", "1.1e-05")


@pytest.mark.parametrize("ta, seq, product, start", [
    (54.0, "CAAAATCGTAGTTCCCGCCGGTCTGAACTCAGACCAGGTTTCAGTAGAGCGTAACGCTAGGTCTATTTATATGACTGGGCCACGGTAATGCCGGTCTGAACTCAGATCAACGGCACAGACAGGTTAACGTGTCGCGCGAATGTTTTTGATAAACAGGCGCAGGGGTGGTTTTGATG", 142, 18),
    (56.0, "CGGTCTGAACTCAGTCACGTGGTCTGAACTCAGATCGCGTTTATGTTTTTGATAAACAGGCGGG", 44, 19),
    (56.0, "TGCTTACCCGGTCTGAACTCAGTCACGTATCTACTATAGGATGGACGGCCCCTTTACCTACACCAAAGGACTGGTTTATACACCGGTCTGAACTCAGATCGCGTCCGAGACACTCGTTCTCGGCTAGCGCGAAGGGGCCTCTACTACTAAGTTTTTCTATGTTTTTGATAAACAGGCGCGGACAT", 96, 83)])
def test_pairs_exactly_half_a_cycle_apart(monkeypatch, ta, seq, product, start):
    """3' 側の欠陥の損には、差がちょうど 0.5 サイクルになるものがある (7塩基目のギャップと、4塩基目の C:A など)。「0.5 以内」に入るかどうかは丸め誤差で決まるので、
    まとめ方によらないように、1か所ずつの計算で決める"""
    ev, a = setup(monkeypatch, SBR, SAR, ta=ta)
    for part in ([seq], [seq] + templates(random.Random(1), SBR, SAR, 5), templates(random.Random(2), SBR, SAR, 3) + [seq]):
        assert scan_part([(s, s, None) for s in part])[part.index(seq)][0][2:9:6] == [product, start]


def test_a_pair_that_is_only_just_strong_enough(monkeypatch):
    """遅れの下限が「低い」の境目を少し下回る組も、見落とさない"""
    s = ("GTGGTTTGTGGGTGTGTTTGTGTGGGGGTTGGTGGGGTTGCGAGAGAGAGAGCTGTGGTGGCGAGAGAGAGAGCTTGTTTGGTTTGTGTTTGTGGGGTTGGTGTTGTGTTTTGGTTGGCTCTATCTCTCGGGGGGGGTTTTTGTGG"
         "TTTTTTTTGGTGGTGTTTTGGTGTCGAGAGATAGAGCTTGTGTGGCTCTATCTCTCGTTTTGGTTCGAGAGATAGAGCTTT")
    ev, a = setup(monkeypatch, "GAGAGAGAGAG", "GAGAGAGAGAG", buffer="platinum_superfi2", ta=51.9, tailed=True)
    assert scan_part([("s", s, None)])[0][0][7] == "not_facing"


def by_definition(s, code, top, margin):
    """Scanner.search の1本の鎖についての結果。計算を省かずに、定義をそのまま書いたもの"""
    n, L, code = len(s.primer), len(code), np.frombuffer(code, np.uint8)
    F, out, free = np.full((n + 4, L + 4), 1e6, np.float32), [], np.ones(L, bool)                   # F[i + 4, k + 4] = 対 (i, k) で終わる構造の最小の dG
    if L < 4:
        return []
    for i, c in enumerate(s.primer):
        f = np.zeros(L, np.float32)
        for a, b in itertools.product(range(4), repeat=2):                                         # 手前の対との間に、プライマー側で a 塩基、鋳型側で b 塩基をはさむ
            f = np.minimum(f, F[i + 3 - a, 3 - b:3 - b + L] + np.float32(s.loop[a, b] if a or b else s.stack[i - 1]))
        F[i + 4, 4:] = np.where(code & scan.MASK[c], f, np.float32(1e6))
    best, arg = F[4:, 4:].min(0), F[4:, 4:].argmin(0)
    for k in np.argsort(best, kind="stable").tolist():
        if best[k] > np.float32(min(-1.0, float(best.min()) + margin)) or len(out) == top:
            break
        if free[k]:
            out.append((best[k].item(), k, arg[k].item()))
            free[max(0, k - arg[k] - 2):k - arg[k] + n + 3] = False
    return out


@pytest.mark.parametrize("f, r", [(SAR, SBR), ("GGWACWGGWTGAAC", "ACGTAC"), ("ACACACACACAC", "GGGGGG")])
def test_search_finds_what_the_definition_says(monkeypatch, f, r):
    """長い鋳型を区切っても、たくさんの鎖をまとめても、調べる深さを予想して計算を省いても、候補が変わらない"""
    rng, s = random.Random(3), scan.Scanner(f, default_model(), Conditions())
    mixed = templates(rng, f, r, 50) + ["", "ACG", "ACGT" * 200, "A" * 500, "AC" * 200] + ["".join(rng.choices("ACGT", k=rng.choice((5, 60, 700)))) for _ in range(20)]
    n = len(f) // 3
    mixed += ["".join(rng.choices("ACGT", k=k)) + f[:n] + "C" + f[n:2 * n] + "C" + f[2 * n:] for k in range(50, 120)]                      # 鋳型の塩基が余る部位の右端が、区切り目のすぐ右にかかる
    alike = [x + "".join(rng.choices("ACGT", k=60)) for x in templates(rng, f, f, 60) for x in [x if "N" not in x else x + f]]              # 強い部位のあるものばかりだと、深く省く
    for codes, (top, margin) in itertools.product(([scan.encode(x).tobytes() for x in v] for v in (mixed, alike)), ((60, 10.0), (3, 2.0))):
        want = [by_definition(s, c, top, margin) for c in codes]
        for span in (scan.SPAN, 700, 150, 131, 109):
            with monkeypatch.context() as m:
                m.setattr(scan, "SPAN", span)
                assert [list(zip(*(x.tolist() for x in v))) for v in s.search(codes, top, margin)] == want


def test_search_in_long_templates():
    """ミトコンドリアゲノムのように長い鋳型が続くと、調べる深さの予想が効いて、計算の多くを省く。それでも候補は変わらない"""
    rng, s = random.Random(0), scan.Scanner("GGWACWGGWTGAACWGTWTAYCCYCC", default_model(), Conditions())
    codes = [scan.encode("".join(rng.choices("ACGT", k=16_000))).tobytes() for _ in range(12)]
    assert [list(zip(*(x.tolist() for x in v))) for v in s.search(codes, 60, 10.0)] == [by_definition(s, c, 60, 10.0) for c in codes]


class Made:
    """部位を選ぶときに使う Evaluator の代わり。部位ごとの値 (損、その下限、Tm) は、でたらめに決める。同点や、しきい値ちょうどの差を多くする"""
    inter = {}

    def __init__(self, rng, tables):
        self.rng, self.v, self.cap = rng, {}, RULES["loss_cap"]
        for q, t in enumerate(tables):
            for off in t[4].tolist():
                loss = rng.choice((0.0, 0.0, rng.randrange(40) / 2, rng.randrange(4) / 2, rng.uniform(0, 20), self.cap)) + rng.choice((0.0, 0.0, 2e-13))
                tm = rng.choice((-math.inf, 0.0, rng.randrange(98, 104) / 2, rng.randrange(98, 104) / 2, rng.uniform(1, 70)))
                self.v[q, off] = loss, rng.choice((loss, max(0.0, loss - rng.uniform(0, 5)), 0.0)), tm, rng.choice((0, 0, 0, 1, -2))

    window = lambda self, p, x: (p, x.off)
    half_dG = lambda self, T: T
    least_loss = lambda self, x, ta: x
    ranks = lambda self, p, items, tm: list(tm)
    place = lambda self, p, x, h: h
    pair_delay = lambda self, hits: min(sum(h.loss for h in hits), self.cap)
    plain = lambda self, p, x, h, ta: argparse.Namespace(**{**vars(h), "loss": self.v[x][0]})

    def hit(self, q, x, error=0.0):
        loss, _, tm, move = self.v[q, x.off]                                                       # 正確に計算すると、位置が少しずれることがある
        return argparse.Namespace(q=q, off=x.off, loss=loss + error, tm=tm, strand=x.strand, start=x.start + move, end=x.end + move)

    def run(self, steps, tables):
        """手順が尋ねたことに答えて、最後まで進める。dG の答えは、遅れを尋ねているなら損の下限、Tm と比べるなら結合が半分になる温度 (の符号を変えたもの)。
        部位の損には、まとめて計算したときのような、小さな誤差を付ける"""
        at, x = [{o: spot("", t, k) for k, o in enumerate(t[4].tolist())} for t in tables], None
        try:
            while True:
                x = [self.hit(q, at[q][w[1]], self.rng.choice((0.0, 1e-13, -1e-13))) if kind == "site" else self.v[q, w[1]][2] if kind == "tm" else self.v[q, w[1]][1] if T == 50.0 else 2 * T - self.v[q, w[1]][2]
                     for kind, q, w, T in steps.send(x)]
        except StopIteration as e:
            return e.value


def test_the_rules_for_choosing_sites():
    """計算を省きながら選んでも (best_pair, best_site)、規則どおりに全部を計算して選んだものと同じ"""
    rng, seen = random.Random(0), 0
    for _ in range(4000):
        tables, ring, longest = [], rng.choice((0, 0, 400)), rng.choice((60, 300, 5000))
        for q in range(2):
            n = rng.choice((1, 2, 3, 8, 20))
            low, step = rng.choice(((20, 10), (20, 10), (20, 7), (130, 10)))                      # 最後のものは、同点が多い
            g, minus = np.array([-rng.randrange(low, 140) / step + rng.choice((0, 0, .003, .006)) for _ in range(n)]), np.sort([rng.random() < (.3, .7)[q] for _ in range(n)])
            start = np.array([rng.choice((rng.randrange(1, 400), 50 * rng.randrange(1, 8))) for _ in range(n)])
            tables.append([g, minus, start, start + 19, np.arange(n)])
        ev, a = Made(rng, tables), argparse.Namespace(max_product=longest, scan_ta=50.0)
        spots = [[spot("", t, k) for k in range(len(t[0]))] for t in tables]
        size = lambda x, y: facing(*((z.strand == "-", z.start, z.end) for z in (x, y)), ring)
        # 組: 概算でよい順に6組まで (いちばんよい組より 5 kcal/mol 以上悪いものは除く) のうち、遅れの差が 0.5 サイクル以内、Tm の差が 1 C 以内で、産物の最も短いもの
        c = sorted(((round(max(f.dG, r.dG), 2), min(f.dG, r.dG), size(f, r), f, r) for f, r in itertools.product(*spots) if 0 < size(f, r) <= longest), key=lambda v: v[:3])[:6]
        out = [(ev.pair_delay(h), min(z.tm for z in h), size(*h), h) for v in c if v[0] < c[0][0] + 5.0 for h in [[ev.hit(0, v[3]), ev.hit(1, v[4])]]]
        out = [x for x in out if x[1] > 0 and x[2]]
        out = [x for x in out if x[0] <= min(y[0] for y in out) + 0.5]
        out = [x for x in out if x[1] >= max(y[1] for y in out) - 1.0]
        want, got = min(out, key=lambda x: x[2])[:1:-1] if out else (None, None), ev.run(cli.best_pair(ev, a, [0, 1], "", tables, ring), tables)
        assert got[1] == want[1] and [h.off for h in got[0] or ()] == [h.off for h in want[0] or ()]
        seen += bool(out)
        # 1本ずつ: 概算でよい順に6か所までで、Tm の最も高いもの
        for q, v in enumerate(spots):
            x = max(sorted(v, key=lambda z: z.dG)[:6], key=lambda z: ev.v[q, z.off][2])
            assert ev.run(cli.best_site(ev, q, q, "", tables[q]), tables)[::2] == (x, ev.v[q, x.off][2])
    assert seen > 1000


def test_scan_goes_on_without_a_gpu(monkeypatch, capsys):
    """GPU が途中で使えなくなっても、残りは CPU で計算して、鋳型を落としも重ねもしない"""
    gpu = pytest.importorskip("primerta.gpu")
    ev, a = setup(monkeypatch, SAR, SBR, ta=50.0)
    seqs = templates(random.Random(5), SAR, SBR, 12)
    parts = [[(f"t{k}", s, None) for k, s in enumerate(seqs)][q:q + 2] for q in range(0, 12, 2)]
    monkeypatch.setattr(cli, "SEND", sum(len(s) + 300 for s in seqs[:3]))                         # 1回目に渡すのは、2まとまり

    class Broken:
        name, left = "試験用", 1

        def many(self, scanners, texts, top, margin):
            if not self.left:
                raise gpu.GpuError("壊れました")
            self.left -= 1
            return [s.many(texts, top, margin) for s in scanners]

    def none():
        raise gpu.GpuError("GPU が見つかりません")

    for make, known in ((Broken, 4), (none, 0)):
        monkeypatch.setattr(gpu, "Gpu", make)
        used = Counter()
        out = [x for part in cli.on_gpu(parts, primers(ev, a), a, used) for x in part]
        assert [x[:2] for x in out] == [x[:2] for part in parts for x in part] and [x[2] is not None for x in out] == [True] * known + [False] * (12 - known)
        assert used == ({"試験用": known} if known else {})
        assert "CPU で計算します" in capsys.readouterr().err


def test_product_length():
    rng = np.random.default_rng(0)
    (m, a), (m2, a2) = ((rng.random(40) < .5, rng.integers(1, 200, 40)) for _ in range(2))
    b, b2 = a + rng.integers(5, 40, 40), a2 + rng.integers(5, 40, 40)
    for ring in (0, 200):
        n = product_length((m[:, None], a[:, None], b[:, None]), (m2, a2, b2), ring)
        assert n.tolist() == [[facing(f, r, ring) for r in zip(m2.tolist(), a2.tolist(), b2.tolist())] for f in zip(m.tolist(), a.tolist(), b.tolist())]
        assert int(product_length((False, 11, 30), (True, 101, 120), ring)) == 110


def test_bundles_keep_every_record_in_order():
    jobs = [(str(k), "A" * n if n else None) for k, n in enumerate([10, 0, 300_000, 5, 5] + [16_000] * 400 + [3_000_000, 1])]
    v = list(bundles(iter(jobs), 2, 7e6))
    assert [x[:2] for part in v for x in part] == jobs and all(v) and len(v) > 8 and max(len(x) for x in v[3:]) > min(len(x) for x in v[:3])
    v = list(bundles(iter(jobs), 2, 3e5))
    assert [x[:2] for part in v for x in part] == jobs and max(map(len, v)) == 6                   # 上限を小さくすると、1つのまとまりも小さい
