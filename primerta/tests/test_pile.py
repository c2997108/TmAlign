"""まとめた計算 (primerta/pile.py と Evaluator.sites) が、1つずつの計算と同じ値になること"""
import itertools
import math
import os
import random
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from primerta.energy import Model, default_model   # noqa: E402
from primerta.hybrid import R, falling_root   # noqa: E402
from primerta.motifs import IUPAC   # noqa: E402
from primerta.pcr import Evaluator, conditions, cycle_loss, end_loss, presets, priming_loss, reachable_loss   # noqa: E402
from primerta.pile import Pile   # noqa: E402

SAR = "CGCCTGTTTATCAAAAACAT"
FOLD = "GGGCGCAAGCTTTTGCGCCCATACC"                        # 自分で強く折りたたむ
INTER = {"interaction": {"level:mm": [1.0, 0.1], "gapmm:1": [0.8, 0.2]}}
same = lambda x: pytest.approx(x, rel=1e-9, abs=1e-9)


def evaluator(extra=None, **kw):
    return Evaluator(Model({**default_model().raw, **(extra or {})}), conditions("takara_taq"), preset=presets()["takara_taq"], uncertainty=False, **kw)


def places(seq, n):
    """プライマー seq に合う部位へ、変異を 0〜5 個入れたもの。最後の1つは、塩基対を作れない部位"""
    rng, out = random.Random(seq), []
    for k in range(n):
        s = [rng.choice(IUPAC[c]) for c in seq]
        for _ in range(k % 6):
            q = rng.randrange(len(s))
            s[q] = rng.choice(["", "A", "C", "G", "T", "N", s[q] + "A"])
        out.append(("".join(s), rng.choice("ACGTN"), rng.choice(["A", "C", "N", ""])))
    return out + [("", "N", "N")]


def tm_alone(ev, b):
    """Tm の計算を、1か所だけについて、定義どおりに行う"""
    c = ev.cond.conc_eff
    t = b.pool.tm(c)
    return falling_root(lambda t: math.log(c) - b.dG(t) / (R * b.pool._T(t)), max(t, -50.0)) if math.isfinite(t) else t


def one_by_one(ev, p, place, ta, temps):
    """温度を変えながらくり返す計算を、1か所だけについて、定義どおりに行う"""
    b, c = ev.binding(p, *place), ev.cond.conc_eff
    if not b.folds:
        return None
    own = p.product(b.d.P)
    loss = lambda b, t: priming_loss(b.dG(t), t, c, ev.G50, ev.anneal_s)
    cycle = lambda t: 0.0 if ev.tailed else loss(own, t)
    first = lambda t: max(0.0, loss(b, t) - cycle(t))
    t = tm_alone(ev, b)
    t_max = falling_root(lambda t: 1.0 - first(t) - cycle_loss(cycle(t)), max(t, 0.0) if math.isfinite(t) else 0.0)
    return [t, tm_alone(ev, own), t_max, b.dG(ta), *b.d.bound(ta, c * math.exp((b.d.dG(ta) - b.dG(ta)) / (R * b.d._T(ta)))), b.folds[1].penalty(ta),
            *(f(t) for t in temps for f in (first, cycle))]


@pytest.mark.parametrize("seq, extra, kw", [(SAR, None, {}), (SAR, INTER, {}), (FOLD, None, {}), ("CGYCTGTTTANCAARAACAT", INTER, {}), ("TCTTCCGATCT" + SAR, None, {"tailed": True})])
def test_many_places_at_once(seq, extra, kw):
    ev, temps = evaluator(extra, **kw), (40.0, 55.5, 70.0)
    p, items = ev.primer(seq), places(seq, 24)
    for ta in (52.0, 60.0):
        hits, tms = ev.sites(p, items, ta, temps), ev.tms(p, items)
        for x, h, t in zip(items, hits, tms):
            v = one_by_one(ev, p, x, ta, temps)
            assert t == h.tm and ev.site(p, *x, ta=ta) is h
            if v is None:
                assert h.tm == -math.inf and h.bound == 0.0
            else:
                assert [h.tm, h.tm_perfect, h.ta_max, h.dG, h.bound, h.bound3, h.site_fold, *(f(t) for t in temps for f in (h.first, h.own))] == same(v)
                for k, t in enumerate(temps):               # plain() は、まとめずに計算するので、最後の桁まで同じ
                    alone = ev.plain(p, x, h, t)
                    assert [alone.first(t), alone.own(t)] == v[7 + 2 * k:9 + 2 * k]
        assert h.tm == -math.inf
        ev.G50, ev.anneal_s = ev.G50 - 1.5, 5.0             # 条件を変えて clear() すれば、部位の値は新しい条件で計算される
        ev.clear()


@pytest.mark.parametrize("seq, site", [
    ("GTAATTAAGTGGAAAAAATGTCAGGATCGAAGGATCCTGACATTTTTTCCACTTAATTAC", "CGTAATTAATTGGAAAAAATGTCAGGATCGAAGGATCCTGACATTTTTTCCAATTAATTACTG"),
    ("CCGAGGGGTGCTCCTGCTCCGGCGATCACAACTTATATATGGCAATCCTGCCATATATAAGTTGTGATC", "CCGAGGGGTGCTCCTGCTCCGGCCTAGAATTTGAAGAAACCTAAATCCTTAGGTTTCTTCAAATTCTAG")])
def test_strong_hairpins_bind_less_at_low_temperatures(seq, site):
    """プライマーと鋳型がそれぞれ強く折りたたむと、温度を下げるほど結合が弱くなることがある。高い温度で損がなくても、低い温度では計算が要る"""
    ev, temps = evaluator(), tuple(range(40, 73, 3))
    p = ev.primer(seq)
    h, = ev.sites(p, [(site, "A", "C")], 60.0, temps)
    v = one_by_one(ev, p, (site, "A", "C"), 60.0, temps)[7:]
    assert [f(t) for t in temps for f in (h.first, h.own)] == same(v) and h.first(40) > h.first(70) + 1.0


@pytest.mark.parametrize("seq, tailed", [(SAR, False), (FOLD, False), ("CGYCTGTTTANCAARAACAT", False), ("GGWACWGGWTGAACWGTWTAYCCYCC", True)])
def test_the_recommended_temperature(seq, tailed):
    """全部の部位の評価に使う温度なので、1つずつの計算と、最後の桁まで同じにしてある"""
    ev = evaluator(tailed=tailed)
    p = ev.primer(seq)
    ends = [p.product(v) for v in p.extremes()]
    both, loss = [tm_alone(ev, b) for b in ends], lambda t: priming_loss(ends[0].dG(t), t, ev.cond.conc_eff, ev.G50, ev.anneal_s)
    late = lambda t: loss(t) + cycle_loss(0.0) if tailed else cycle_loss(loss(t))
    assert p.perfect() == (min(both), max(both)) and ev.perfect_ta_max(p) == falling_root(lambda t: 1.0 - late(t), max(both[0], 0.0))


@pytest.mark.parametrize("extra", [None, INTER])
@pytest.mark.parametrize("seq", ["GAGGGAAAGGGGGGAGAGGGAGA", "CCCCCCCCCCCCCC", "ACACACACACACACACAC"])
def test_primers_that_cannot_fold(seq, extra):
    """折りたたみがないと、Tm を求める2度目の計算が解から始まり、丸め誤差で結果が変わる。1つずつの計算と、最後の桁まで同じにしてある"""
    ev = evaluator(extra)
    p, items = ev.primer(seq), places(seq, 60)
    items = [(x, t) for x, t in zip(items, ev.tms(p, items)) if ev.binding(p, *x).folds and not any(h.nodes for h in ev.binding(p, *x).folds)]
    assert len(items) > 5 and all(t == one_by_one(ev, p, x, 50.0, ())[0] for x, t in items)


def test_loss_near_the_3_end():
    """3' 末端の近くの欠陥による損。多くの部位では計算を省くが、省かない場合と同じ値になる"""
    ev, seen = evaluator(), set()
    for seq in (SAR, FOLD, "CGCCTGTTTATCAAAAACAA", "CGYCTGTTTANCAARAACAT"):
        p = ev.primer(seq)
        for x in places(seq, 60):
            d = ev.binding(p, *x).d
            for t in (45.0, 60.0) if d.nodes else ():
                v = end_loss(d, t, d.dG(t))
                assert v == same(reachable_loss(d, d.best(t), t))
                seen.add(v > 0)
    assert len(seen) == 2


def test_loss_of_a_structure_that_is_not_the_most_stable():
    """損の小さい構造を探すときに省く計算が、多すぎないこと"""
    kod = presets()["toyobo_kod_one"]
    ev = Evaluator(default_model(), conditions("toyobo_kod_one"), preset=kod, uncertainty=False)
    p, t = ev.primer("CGTATCTCGCCCTCCTAACGATGTGCT"), 63.3
    for x, y in itertools.product("ACGT", repeat=2):
        d = ev.binding(p, "CGTATCTCGCCCTCGCGAACGAATGNGCT", x, y).d
        v = reachable_loss(d, d.best(t), t, ev.proofreading)
        assert v > 1 and end_loss(d, t, d.dG(t), ev.proofreading) == same(v)


def test_pile_of_duplexes():
    ev, rng = evaluator(), random.Random(0)
    bs = [ev.binding(ev.primer(SAR), *x) for x in places(SAR, 30)]
    ds, hs = [b.pool for b in bs], [h for b in bs for h in b.folds]
    a, h = Pile(ds), Pile(hs)
    for n in (len(ds), 12, 3, 1):                           # 残りが減ると、並べ直したもので計算する
        q = np.sort(rng.sample(range(len(ds)), n))
        T = np.array([rng.uniform(0.0, 95.0) for _ in q])
        assert a.lnK(q, T) == same([ds[k].lnK(t) for k, t in zip(q, T)])
        assert a.dG(q, T) == same([ds[k].dG(t) for k, t in zip(q, T)])
        assert a.closed().lnK(q, T) == same([ds[k].lnK(t, True) for k, t in zip(q, T)])
        assert h.penalty(q, T) == same([hs[k].penalty(t) for k, t in zip(q, T)])
