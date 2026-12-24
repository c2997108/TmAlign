"""python -m pytest tests -q"""
import itertools
import json
import math
import os
import random
import subprocess
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)
from primerta.cli import orient   # noqa: E402
from primerta.conditions import Conditions   # noqa: E402
from primerta.energy import Model, default_model   # noqa: E402
from primerta.hybrid import Duplex, Hairpin, R, hairpin_loop   # noqa: E402
from primerta.motifs import COMP, IUPAC   # noqa: E402
from primerta.pcr import RULES, Binding, Evaluator, conditions, cycle_loss, extension_loss, level, presets, priming_loss, reachable_loss   # noqa: E402
from primerta.scan import clean, revcomp   # noqa: E402

SAR = "CGCCTGTTTATCAAAAACAT"
SBR = "CCGGTCTGAACTCAGATCACGT"
MODEL = default_model()
comp = lambda s: "".join(COMP[c] for c in s)


def evaluator(buffer="takara_taq", **kw):
    return Evaluator(MODEL, conditions(buffer), preset=presets()[buffer], **kw)


def background(seed):
    rng = random.Random(seed)
    return lambda n: "".join(rng.choice("ACGT") for _ in range(n))


def variants(seq):
    return ["".join(x) for x in itertools.product(*(IUPAC[c] for c in seq))]


@pytest.fixture(scope="module")
def ev():
    return evaluator()


# ---------------------------------------------------------------- 分配関数の計算そのもの
def every_structure(d, T):
    """構造を1つずつ全部書き出す -> [(塩基対のリスト, dG)]。会合の項は含まない"""
    step, out = {}, []
    for p, q, h, s in zip(d.src, d.dst, d.H, d.S):
        step.setdefault(int(p), []).append((int(q), h - T * s))

    def walk(path, g):
        q = path[-1]
        out.append(([d.nodes[z] for z in path], g + d.HR[q] - T * d.SR[q]))
        for z, x in step.get(q, ()):
            walk(path + [z], g + x)

    for q in range(len(d.nodes)):
        walk([q], d.HL[q] - T * d.SL[q])
    return out


def test_partition_function_equals_enumeration():
    rng, n = random.Random(3), 0
    cond = Conditions(na=0.05, primer=0.25e-6)
    for _ in range(25):
        a, b = ("".join(rng.choice("ACGT") for _ in range(6)) for _ in range(2))
        d = Duplex(a, b, MODEL, cond)
        if d.nodes:
            T, c = 30 + 273.15, 1e-3
            k = [(s[-1][0], math.exp(-(g + d.Hi - T * d.Si) / (R * T))) for s, g in every_structure(d, T)]
            z, z3 = sum(x for _, x in k), sum(x for i, x in k if i == 5)
            assert d.lnK(30) == pytest.approx(math.log(z), abs=1e-9)
            assert d.bound(30.0, c) == pytest.approx([z * c / (1 + z * c), z3 * c / (1 + z * c)], rel=1e-9)     # 3' 末端の塩基が対合している割合
            n += 1
    assert n > 15


def plain_build(P, B, model, mixed):
    """Duplex と同じ規則で、塩基対とループを1つずつ調べて並べたもの -> (塩基対, [(手前の対, 次の対, dH, dS, 塩補正に使う dH, ln[Na+] の係数), ...])"""
    can, out, part = [IUPAC[c] if mixed else c for c in P], [], lambda n: R * math.log(1.0 / n)
    nodes = [(i, k) for i in range(len(P)) for k in range(len(B)) if COMP.get(B[k], "-") in can[i]]
    for (q, (i2, k2)), (p, (i, k)) in itertools.product(enumerate(nodes), repeat=2):
        l1, l2 = i2 - i - 1, k2 - k - 1
        if min(l1, l2) < 0 or l1 + l2 > (10 if l1 and l2 else 6):
            continue
        o = [s if x in (0, l1 - 1) else s[0] for x, s in enumerate(can[i + 1:i2])]
        for x in itertools.product(*o):
            if not (l1 and l2 and (COMP.get(x[0]) == B[k + 1] or COMP.get(x[-1]) == B[k2 - 1])):
                h, s, *c = model.loop(COMP[B[k]], "".join(x), COMP[B[k2]], B[k], B[k + 1:k2], B[k2])
                out.append((p, q, h, s + part(math.prod(map(len, o))) + part(len(can[i2])), *c))
    return nodes, out


def test_build_matches_the_plain_rules():
    """二重鎖はまとめて組み立てる。1つずつ調べたときと、順番も、値の最後の1ビットまでも同じになること (どちらかが違うと、同じエネルギーの構造が並んだときの表示が変わる)"""
    rng, pick = random.Random(4), lambda a, n: "".join(rng.choice(a) for _ in range(n))
    for mixed in (False, True):
        for _ in range(6):
            P = pick("ACGT" + "RYWSKMBDHVN" * mixed, 18)
            B = pick("ACGTN", 3) + "".join(COMP[rng.choice(IUPAC[c])] if rng.random() < 0.8 else rng.choice("ACGTN") for c in P) + pick("ACGT", 3)
            d = Duplex(P, B, MODEL, conditions(), mixed=mixed)
            assert (d.nodes, list(zip(d.src.tolist(), d.dst.tolist(), *d.E.T.tolist()))) == plain_build(P, B, MODEL, mixed)
    for _ in range(6):
        s, n = pick("ACGT", 40), 40
        h, right = Hairpin(s, MODEL, conditions()), []
        assert h.nodes == [(i, k) for i in range(n) for k in range(n) if COMP[s[i]] == s[n - 1 - k] and n - 1 - k > i + 3]
        for i, k in h.nodes:
            loop = s[i + 1:n - 1 - k]
            fix = {3: -0.7 if s[i] == "C" else 0.2, 4: -0.3 if loop[0] + loop[-1] == "GA" else 1.0}.get(len(loop), 0.6)
            (x, y), (u, v) = (MODEL.end(a, s[i], COMP[s[i]], a[::-1], "right") for a in ("", loop))
            right.append((x if len(loop) == 3 else u - x, (y if len(loop) == 3 else v - y) - (hairpin_loop(len(loop)) + fix) / 310.15))
        assert list(zip(h.HR.tolist(), h.SR.tolist())) == right


def test_loop_limits_and_enthalpy():
    """バルジは6塩基、内部ループは合わせて10塩基まで。ループの端に、対になれる塩基は残さない。dH は van't Hoff の式と合う"""
    rng, seen = random.Random(1), set()
    for _ in range(5):
        d = Duplex(*("".join(rng.choices("ACGT", k=28)) for _ in range(2)), MODEL, conditions())
        for p, q in zip(d.src, d.dst):
            (i, k), (i2, k2) = d.nodes[p], d.nodes[q]
            seen.add((i2 - i - 1, k2 - k - 1))
            assert i2 - i == 1 or k2 - k == 1 or d.P[i2 - 1] != COMP[d.B[k2 - 1]] and d.P[i + 1] != COMP[d.B[k + 1]]
    assert max(a for a, b in seen if not b) == max(b for a, b in seen if not a) == 6 and max(a + b for a, b in seen if a and b) == 10
    g = lambda t: d.dG(t) / (t + 273.15)
    assert d.enthalpy(50.0) == pytest.approx((g(50.01) - g(49.99)) / (1 / 323.16 - 1 / 323.14), abs=0.05)


def test_best_structure_is_the_minimum():
    rng, cond = random.Random(5), Conditions(na=0.05, primer=0.25e-6)
    for _ in range(15):
        a, b = ("".join(rng.choice("ACGT") for _ in range(6)) for _ in range(2))
        d = Duplex(a, b, MODEL, cond)
        if not d.nodes:
            continue
        s = d.best(30.0)
        assert s.dG >= d.dG(30.0) - 1e-9                              # 1つの構造は、全部の和より不安定
        T, every = 303.15, every_structure(d, 303.15)
        for first, last in itertools.product((None, 0, 1), (None, 4, 5)):
            c = [g + d.Hi - T * d.Si for p, g in every if first in (None, p[0][0]) and last in (None, p[-1][0])]
            x = d.best(30.0, first, last)
            assert (x is None) == (not c) and (not c or x.dG == pytest.approx(min(c), abs=1e-9))


def test_tm_gradient_matches_numerical_derivative():
    params = json.load(open(os.path.join(ROOT, "primerta", "data", "params.json"), encoding="utf8"))
    cond = conditions("takara_taq")
    for site in (SAR[:9] + "C" + SAR[10:], SAR[:12] + SAR[13:]):
        d = Duplex(SAR, comp(site), Model(params), cond)
        tm = d.tm(cond.conc_eff)
        g = d.tm_gradient(tm)
        top = sorted((k for k in g if k[0] in params["theta"]), key=lambda k: -abs(g[k]))[:25]
        for name, w in top:
            q = "gh".index(w)
            old = params["theta"][name][q]
            params["theta"][name][q] = old + 1e-3
            num = (Duplex(SAR, comp(site), Model(params), cond).tm(cond.conc_eff) - tm) / 1e-3
            params["theta"][name][q] = old
            assert num == pytest.approx(g[name, w], abs=0.02)


def test_tm_is_where_half_is_bound(ev):
    d = Duplex(SAR, comp(SAR), MODEL, ev.cond)
    tm = d.tm(ev.cond.conc_eff)
    assert d.bound(tm, ev.cond.conc_eff)[0] == pytest.approx(0.5, abs=1e-3)


def test_matches_published_melting_temperatures():
    """Owczarzy 2004 (10.1021/bi034621r) の実測 (1 M ではなく 69 mM と 1.02 M Na+、2 uM) から3配列"""
    for seq, na, obs in (("ATCAATCATA", 1.02, 33.6), ("GCAGTGGATGTGAGA", 0.069, 51.6), ("CTTAAGATATGAGAACTTCAACTAATGTGT", 0.069, 58.1)):
        c = Conditions(na=na, primer=2e-6)
        t = Duplex(seq, comp(seq), MODEL, c).tm(2e-6 / 4)
        assert t == pytest.approx(obs, abs=4.0)


def test_salt_and_denaturant_directions():
    t = lambda **k: (lambda c: Duplex(SAR, comp(SAR), MODEL, c).tm(c.conc_eff))(Conditions(**{**dict(na=0.05, primer=2e-7), **k}))
    assert t(na=0.2) > t() > t(na=0.02)
    assert t(mg=3e-3) > t(mg=1.5e-3) > t()
    assert t(mg=3e-3) > t(mg=3e-3, dntp=2e-3)                          # dNTP は Mg2+ を捕まえる
    assert t() - t(dmso=5) == pytest.approx(5 * 0.7, abs=0.6)
    assert t(primer=2e-6) > t()


# ---------------------------------------------------------------- 部位の評価
def test_defects_lower_tm_and_are_described(ev):
    p = ev.primer(SAR)
    ok = ev.site(p, SAR)
    assert (ok.n_mismatch, ok.n_gap, ok.from3) == (0, 0, 0)
    assert ok.tm == pytest.approx(p.perfect()[0], abs=0.2) and ok.level == "高い"
    mm = ev.site(p, SAR[:9] + "C" + SAR[10:])
    assert (mm.n_mismatch, mm.n_gap, mm.from3) == (1, 0, 11) and mm.tm < ok.tm
    gap = ev.site(p, SAR[:9] + SAR[10:])                                # 鋳型に1塩基足りない
    assert (gap.n_mismatch, gap.n_gap) == (0, 1) and gap.tm < mm.tm
    extra = ev.site(p, SAR[:10] + "G" + SAR[10:])                       # 鋳型に1塩基多い
    assert (extra.n_mismatch, extra.n_gap) == (0, 1) and extra.tm < ok.tm
    both = ev.site(p, SAR[:4] + "A" + SAR[5:9] + SAR[10:])
    assert (both.n_mismatch, both.n_gap) == (1, 1) and both.tm < gap.tm
    assert all(h.bound3 <= h.bound and h.tm_sd > h.dtm_sd > 0 and h.tm_perfect == ok.tm for h in (ok, mm, gap, extra, both))


def test_alignment_drawing(ev):
    a = ev.site(ev.primer(SAR), SAR[:10] + "G" + SAR[10:]).alignment.split("\n")
    assert len({len(x) for x in (a[0], a[2])}) == 1
    assert a[0].replace("-", "").replace(" ", "")[1:].startswith("'" + SAR[:3])
    assert a[1].count("|") == 20 and a[0].count("-") == 2 + 1          # 5'- と -3' と、ギャップ1つ
    h = ev.search(ev.primer(SAR), "GATTACAG" + SAR + "CTGGAGTCAC")[0]  # 鋳型は、部位の両側を2塩基ずつ描く
    assert h.alignment.split("\n") == [f"5'-  {SAR}  -3'", " " * 5 + "|" * 20, f"3'-tc{comp(SAR)}ga-5'"]


def test_mixed_bases_equal_the_average_over_all_sequences():
    """混合塩基のプライマーの会合定数は、混ざっている配列それぞれの会合定数の平均"""
    cond = conditions("takara_taq")
    for primer, site in (("CGCCTGTTTAYCAAAAACAT", SAR), ("GGWACWGGWTGAACWGTWTAYCC", "GGAACAGGATGAACTGTATATCC"),
                         ("NNNCGCCTGTTTATC", "GAGCGACTGTTTATC"), ("TCDGGRTGNCCRAAR", "TCGGGGTGGACGAAG")):
        b = "N" + comp(site) + "N"
        k = {v: Duplex(v, b, MODEL, cond).lnK(50.0) for v in variants(primer)}
        d = Duplex(primer, b, MODEL, cond, mixed=True)
        assert d.lnK(50.0) == pytest.approx(math.log(np.mean(np.exp(list(k.values())))), abs=0.3), primer
        assert k[d.best(50.0).primer] > max(k.values()) - 0.3


def test_mixed_base_at_the_end(ev):
    """端にある混合塩基も、合う塩基が混ざっていれば合うとみなす (プライマー側でも、鋳型側でも、両方でも)"""
    for p, t in (("TTGGATCGACGTTGAATCCH", "TTGGATCGACGTTGAATCCA"), ("TAAACTTCAGGGTGACCAAAAAATCA", "TAAACTTCAGGGTGACCAAAAAATCW"),
                 ("CAACTGAGGTACATGCGGTTM", "CAACTGAGGTACATGCGGTTD")):
        for right in "ACGT":
            h = ev.site(ev.primer(p), t, "G", right, ta=50.0)
            assert (h.n_mismatch, h.delay_ext) == (0, 0)


def test_mixed_bases_outside_the_site_do_not_matter(ev):
    """Illumina 用の尾部のような、鋳型に合わない側の NNNNNN は、部位への結合を弱めない"""
    a, b = (ev.site(ev.primer(x + SBR), SBR, ta=50.0) for x in ("", "TCTTCCGATCTNNNNNN"))
    assert b.tm == pytest.approx(a.tm, abs=1.5) and b.delay < 0.5
    assert (b.n_gap, b.from3) == (0, 23)


def test_difference_from_the_perfect_match_uses_the_same_sequence(ev):
    """混合塩基のとき、完全に合う場合との差は、その部位に合う配列どうしで比べる (幅のある Tm の最低値とではない)"""
    p = ev.primer("TCDGGRTGNCCRAARAAYCA")
    h = ev.site(p, "TCGGGGTGGACGAAGAACCA")
    lo, hi = p.perfect()
    assert h.n_mismatch == 1 and hi - lo > 5 and h.tm - h.tm_perfect < -5
    assert h.tm_perfect == Evaluator(MODEL, ev.cond).site(p, h.variant).tm


def test_weakest_and_strongest_variants(ev):
    """混合塩基の Tm の幅は、混ざっている配列すべての Tm の最低と最高 (自分で折りたたむ配列も含めて)"""
    for s in ("GTGYCAGCMGCCGCGGTRA", "ACCGGTMAATVHGGTAAGC", "GGWACWGGWTGAACWG"):
        p = ev.primer(s)
        t = [p.product(v).tm() for v in variants(s)]
        assert p.perfect() == pytest.approx((min(t), max(t)), abs=0.3), s
    p = ev.primer("GGWACWGGWTGAACWGTWTAYCCYCC")                         # 64 種類より多いときは、二重鎖の強さだけで選ぶ
    g = [Duplex(v, "N" + comp(v) + "N", MODEL, ev.cond).dG(50.0) for v in variants(p.seq)]
    assert [p.product(v).d.dG(50.0) for v in p.extremes()] == pytest.approx([max(g), min(g)], abs=0.15)


def test_variant_next_to_a_gap(ev):
    """混合塩基の外側にギャップがあっても、その部位に合う配列を選ぶ"""
    site = "GAACAACACTTACTACACTGT"
    a, b = (ev.site(ev.primer("GAACAACACTTACTACACCTG" + c), site, ta=50.0) for c in "WT")
    assert (a.variant, a.n_mismatch, a.n_gap) == (b.variant, 0, 1) and a.delay_ext == pytest.approx(b.delay_ext, abs=0.1)


def test_ambiguous_template_bases(ev):
    """鋳型の R, Y など: 合いうるなら合うとみなす。N と、合いえないものは、ミスマッチとみなす"""
    p, q = ev.primer(SAR), ev.primer("CGCCTGTTTAYCAAAAACAT")
    at = lambda c: SAR[:10] + c + SAR[11:]                              # プライマーの T または Y に向かい合う位置
    assert [(h.n_mismatch, h.ambiguous) for h in (ev.site(p, at(c)) for c in "TYRN")] == [(0, 0), (0, 1), (1, 1), (1, 1)]
    assert [ev.site(q, at(c)).n_mismatch for c in "CYRN"] == [0, 0, 1, 1]
    assert "ATnGT" in ev.site(p, at("N")).alignment.split("\n")[2]           # 表示は、もとの文字のまま
    assert ev.site(p, SAR.lower().replace("t", "u")).ambiguous == 0
    for a, b in itertools.product("ACGT", IUPAC):                       # プライマーの塩基 a に、鋳型の b (同じ向きで書いたもの) が合いうるときだけ合う
        h = ev.site(ev.primer(SAR[:10] + a + SAR[11:]), at(b), ta=45.0)
        assert h.n_mismatch == (b == "N" or a not in IUPAC[b]), (a, b)


def test_ambiguous_template_bases_beyond_a_gap(ev):
    """ギャップの 5' 側にある R は、整列したときに向かい合う塩基で決める"""
    p = ev.primer("TTTCCCACCTGTCTCATATAT")
    a, b = (ev.site(p, f"TTTCCC{c}CCTGTCTCCATATAT", ta=45.0) for c in "RA")
    assert (a.n_mismatch, a.n_gap, a.ambiguous) == (0, 1, 1) and a.tm == pytest.approx(b.tm, abs=0.01)


def test_unknown_template_bases_never_pair(ev):
    p = ev.primer(SAR)
    for site, mm in ((SAR[:15] + "N" * 5, 5), (SAR[:8] + "NNNN" + SAR[12:], 4), (SAR[:3] + "N" + SAR[4:], 1)):
        h = ev.site(p, site, ta=45.0)
        top, mid, bot = h.alignment.split("\n")
        assert (h.n_mismatch, h.n_gap, h.ambiguous) == (mm, 0, mm) and not any(m == "|" and b == "n" for m, b in zip(mid, bot))
    # ミスマッチの種類が分からないので、合わない3種類の間の値になる
    t = [ev.site(p, SAR[:3] + c + SAR[4:]).tm for c in "AGTN"]
    assert min(t[:3]) < t[3] < max(t[:3])
    e = [ev.site(p, SAR[:18] + c + "T").delay_ext for c in "CGTN"]
    assert e[3] == pytest.approx(sum(e[:3]) / 3, abs=0.01)


def test_neighbour_bases(ev):
    """両隣の塩基は、鋳型の側の塩基として使う。"" は鋳型の端"""
    p = ev.primer(SAR)
    for left, right in (("G", "A"), ("A", "C"), ("", "T")):
        h = ev.site(p, SAR, left, right, ta=60.0)
        assert h.dG == pytest.approx(Duplex(SAR, comp(left + SAR + right), MODEL, ev.cond).dG(60.0) + p.fold(SAR).penalty(60.0) + h.site_fold, abs=1e-6)


def test_list_of_defects(ev):
    p, at = ev.primer(SAR), lambda s: ev.site(ev.primer(SAR), s, ta=45.0)
    (x,), (y,) = at(SAR[:9] + "C" + SAR[10:]).defects, at(SAR[:10] + "G" + SAR[10:]).defects
    assert (x.kind, x.from3) == ("ミスマッチ", 11) and x.ddG > 1 and x.ddG == pytest.approx(at(SAR[:9] + "C" + SAR[10:]).dG - at(SAR).dG, abs=0.8)
    assert (y.kind, y.from3) == ("ギャップ1塩基", 10) and y.ddG > 1       # 鋳型の余分な塩基の 3' 側に 10 塩基対
    assert all(z.ddG > 0 for z in ev.site(p, "AA" + SAR[2:], ta=45.0).defects)


def test_standard_errors(ev):
    """欠陥の種類ごとのばらつきを含み、データの少ない組合せ (ギャップの近くのミスマッチ) では大きくなる"""
    p, s = ev.primer(SAR), RULES["tm_sd"]
    mm, gap, both = (ev.site(p, x).dtm_sd for x in (SAR[:9] + "C" + SAR[10:], SAR[:9] + SAR[10:], SAR[:8] + "C" + SAR[9:10] + SAR[11:]))
    assert mm > s["mismatch"] and gap > s["gap"] and both > math.hypot(s["mismatch"], s["gap"]) + 0.3
    wrong = lambda k: ev.site(p, SAR[:7] + SAR[7:7 + k].translate(str.maketrans("ACGT", "CATG")) + SAR[7 + k:])      # 続けて k 個のミスマッチ
    assert [[x.mismatch for x in wrong(k).defects] for k in (1, 2, 3, 4)] == [[1], [2], [3], [4]]
    assert wrong(2).dtm_sd < s["mismatch"] + 1 < s["mismatch_run"] < min(wrong(3).dtm_sd, wrong(4).dtm_sd)           # 3個以上続くと、実測が少なく、ずれも大きい


def test_templates_that_end_inside_the_site(ev):
    """鋳型が部位の途中で切れているとき、向かい合う塩基のないプライマーの塩基を数える"""
    p, bg = ev.primer(SBR), "ATTAGCGTAACCTGATTACGCATTAGACCT"
    for cut in (0, 1, 4):
        five, three = SBR[cut:] + bg, bg + SBR[:len(SBR) - cut]
        for t in (five, three, revcomp(five), revcomp(three)):
            h = ev.search(p, t)[0]
            assert h.missing == cut and 1 <= h.start <= h.end <= len(t), (cut, t)
        assert ev.site(p, SBR[cut:]).missing == ev.site(p, SBR[:len(SBR) - cut]).missing == cut
    assert ev.site(p, SBR[:9] + SBR[10:]).missing == ev.site(p, SBR[:9] + "AA" + SBR[9:]).missing == ev.site(p, "A" + SBR[1:]).missing == 0      # 切れていない


def test_measured_interactions_are_used(ev):
    e = Evaluator(Model({**MODEL.raw, "interaction": {"level:mm": [1.0, 0.1]}}), ev.cond)
    a, b = (x.site(x.primer(SAR), SAR[:9] + "C" + SAR[10:], ta=45.0) for x in (ev, e))
    assert b.dG - a.dG == pytest.approx(1.0, abs=0.1) and b.tm < a.tm - 1


def test_orientation(ev):
    """逆向きに見えるときは知らせる。3'->5' に書いた鎖も見分ける"""
    p = ev.primer(SAR)
    assert orient(p, revcomp(SAR), "auto")[0] == SAR
    assert [orient(p, x, "same")[2] for x in (SAR, revcomp(SAR), comp(SAR), SAR[::-1])] == ["", "strand", "3to5", "3to5"]


# ---------------------------------------------------------------- 増幅の遅れ
def test_extension_loss_positions(ev):
    e, P = RULES["extension"], "GCAGTCGGATCTACGTGACC"
    Q5 = Evaluator(MODEL, conditions("neb_q5"), preset=presets()["neb_q5"])
    ext = lambda site, v=ev: v.site(v.primer(P), site).delay_ext
    assert ext(P) == 0
    assert ext(P[:-1] + "A") == pytest.approx(e["terminal"]["CT"])              # 末端の C と T が向かい合う
    assert ext(P[:-2] + "G" + P[-1]) == pytest.approx(e["internal"]["2"]["CC"])
    assert ext(P[:-4] + "C" + P[-3:]) == pytest.approx(e["internal"]["4"]["GG"])
    assert ext(P[:-5] + "A" + P[-4:]) == pytest.approx(e["internal"]["5"]["pyr"])
    assert ext(P[:-4] + "T" + P[-4:]) == pytest.approx(e["template_extra"]["5"])   # 鋳型の余分な塩基の 3' 側に4塩基
    assert ext(P[:-5] + P[-4:]) == pytest.approx(e["primer_extra"]["5"])           # プライマーの5塩基目が余る
    assert ext(P[:13] + "A" + P[14:]) == pytest.approx(e["internal"]["7"]["pyr"])
    assert ext(P[:14] + "T" + P[14:]) == pytest.approx(e["template_extra"]["7"])
    assert ext(P[:12] + "T" + P[13:]) == 0                                       # 3' 末端から7塩基より遠い
    swap = dict(zip("ACGT", "CATG"))                                             # 校正活性のある酵素は、3' 末端から4塩基までを削って直す
    assert [ext(P[:20 - k] + swap[P[20 - k]] + P[21 - k:], Q5) > 0 for k in (1, 4, 5, 6)] == [False, False, True, True]


def test_terminal_defects_are_counted_once(ev):
    P = "GCAGTCGGATCTACGTGACC"
    for site, mm, gap, pos in ((P[:-1] + "A", 1, 0, 1), (P[:-2] + "G" + P[-1], 1, 0, 2), ("T" + P[1:], 1, 0, 20), (P[:-3] + P[-2:], 0, 1, 3)):
        h = ev.site(ev.primer(P), site)
        assert (h.n_mismatch, h.n_gap, h.from3) == (mm, gap, pos), h.alignment


def test_extension_loss_uses_the_best_reachable_structure():
    """3' 側の損は、作れる構造のうち最も損の小さいもの (最安定構造から 3 kcal/mol を超えて不安定な分は、損に足す) = 総当たり"""
    rng, cond, n = random.Random(4), conditions("takara_taq"), 0
    for _ in range(25):
        P = "".join(rng.choice("ACGT") for _ in range(9))
        x = list(P)
        for q in rng.sample(range(3, 9), 2):
            x[q] = rng.choice(["A", "C", "G", "T", "", "AC"])
        d = Duplex(P, "N" + comp("".join(x)) + "N", MODEL, cond)
        if not d.nodes:
            continue
        T = d._T(45.0)
        every = every_structure(d, T)
        low = min(g for _, g in every) + RULES["end_closing_dG"]
        for proof in (False, True):
            c = [extension_loss(d.P, d.B, s, proof) + max(0.0, g - low) / (R * T * math.log(2.0)) for s, g in every]
            assert reachable_loss(d, d.best(45.0), 45.0, proof) == pytest.approx(min(c), abs=1e-6)
            n += 1
    assert n > 30


@pytest.mark.parametrize("buffer,primer,site,t", [("neb_taq_standard", "AACTTCGAGGATTTAGATTGTGATA", "AACTTCGAGGATTTAGATGTGATG", 55), ("promega_gotaq_green_mm", "ACGTAATGACATGTTATCCAT", "ACGTAATGACATGTTACCAC", 50)])
def test_no_jump_with_temperature(buffer, primer, site, t):
    """末端のミスマッチの近くにギャップがあっても、1 C の違いで予測が大きく変わらない"""
    e = evaluator(buffer)
    a, b = (e.site(e.primer(primer), site, ta=float(x)) for x in (t, t + 1))
    assert abs(a.delay_ext - b.delay_ext) < 1 and (a.n_mismatch, a.n_gap) == (b.n_mismatch, b.n_gap) == (1, 1)


def test_priming_loss_shape():
    G50 = RULES["priming"]["G50"]
    assert priming_loss(G50, 55.0, 0.4e-6, G50) == pytest.approx(1.0, abs=1e-6)              # G50 では1サイクルに半分が写し取られる
    v = [priming_loss(g, 55.0, 0.4e-6, G50) for g in np.arange(-20, 0, 0.5)]
    assert all(b >= a - 1e-12 for a, b in zip(v, v[1:])) and v[0] < 1e-6 and v[-1] > 15
    assert cycle_loss(0.0) == pytest.approx(0.0) and cycle_loss(2.0) > cycle_loss(1.0) > 0
    c, rt = RULES["priming"], R * 328.15
    assert priming_loss(G50 - rt * math.log(2.0), 55.0, 0.2e-6, G50) == pytest.approx(1.0, abs=1e-6)       # プライマーが半分なら、RT ln 2 だけ強い結合が要る
    want = lambda g, t: -math.log2(1 - math.exp(-math.log(2) * (t / 30) ** c["a"] * math.exp(-c["h"] * (g - G50) / rt)))
    for g, t in ((G50, 60.0), (G50 + 1, 15.0), (G50 + 5, 30.0)):                             # アニーリングの時間 t 秒
        assert priming_loss(g, 55.0, 0.4e-6, G50, t) == pytest.approx(want(g, t), rel=1e-6)
    assert priming_loss(G50 + 500, 55.0, 0.4e-6, G50) == RULES["loss_cap"]


def test_level_limits():
    assert [level(x) for x in (0, 3.0, 3.01, 14.0, 14.01)] == ["高い", "高い", "中間", "中間", "低い"]


def test_first_copy_is_relative_to_the_product():
    """最初の写し取りの遅れは、産物に付くときの損を引いたもの。産物に付くときの損は、毎サイクル効く"""
    e = evaluator(ta=62.0)
    p = e.primer(SAR)
    h, own = e.site(p, "CGACTGTTTACCAAAAACAT"), e.site(p, SAR)
    a, b = (priming_loss(x.dG, 62.0, e.cond.primer, e.G50) for x in (h, own))
    assert b > 1 and h.delay_bind == pytest.approx(a - b) and h.delay_cycle == pytest.approx(cycle_loss(b)) and own.delay_bind == 0


def test_pair_delay_is_the_sum():
    e = evaluator(ta=50.0)
    a, b = e.site(e.primer(SAR), "CGACTGTTTACCAAAAACAC"), e.site(e.primer(SBR), SBR[:-1] + "C")
    for t in (50.0, 62.0):
        want = a.first(t) + b.first(t) + a.delay_ext + b.delay_ext + cycle_loss(a.own(t), b.own(t))
        assert e.pair_delay([a, b], t) == pytest.approx(min(want, RULES["loss_cap"]))


def test_delay_at_ta_max_is_one_cycle(ev):
    """Ta_max の定義どおり、その温度で、結合の弱さによる遅れが1サイクルになる (完全に合う鋳型でも、合わない鋳型でも)"""
    for site in (SAR, "CGACTGTTTACCAAAAACAT", SAR[:9] + SAR[10:]):
        p = ev.primer(SAR)
        h = ev.site(p, site, ta=ev.site(p, site).ta_max)
        assert h.delay_bind + h.delay_cycle == pytest.approx(1.0, abs=0.01)


def test_amount_equals_an_explicit_recursion(ev):
    """遅れを産物の量に直したものが、1サイクルずつ数えた値と合う"""
    p = ev.primer(SAR)
    for site, ta in ((SAR, 57.5), ("CGACTGTTTACCAAAAACAT", 48.0)):
        h, n = ev.site(p, site, ta=ta), RULES["cycles"]
        e = 2.0 ** -h.own(ta)                                           # 産物に付いて伸びる確率。もう一方の鎖のプライマーは、いつも付くとする
        assert h.log2_less == pytest.approx(h.delay_bind + h.delay_ext + n * (1.0 - math.log2(1.0 + math.sqrt(e))), abs=1e-6)
        assert h.log2_less <= h.delay


def test_tailed_primers_lose_only_the_first_copy():
    """5' 側に尾部が付くと、2サイクル目からは尾部ごと産物に付くので、結合の弱さで損をするのは最初の1回だけ"""
    a, b, p = evaluator(uncertainty=False), evaluator(uncertainty=False, tailed=True), "TGTAGGAGAGATTGGG"
    x, y = (e.site(e.primer(p), p, ta=t) for e, t in ((a, 40.0), (b, 40.0)))
    assert x.delay == pytest.approx(y.delay, abs=0.05) and x.tm == y.tm and x.dG == y.dG                     # 低い温度では変わらない
    t = b.perfect_ta_max(b.primer(p))
    x, y = (e.site(e.primer(p), p, ta=t) for e in (a, b))
    assert t > a.perfect_ta_max(a.primer(p)) and y.delay == pytest.approx(1.0, abs=0.01) and y.delay_cycle == 0.0 and x.delay > 1.5
    assert b.pair_delay([y, y]) == pytest.approx(2 * y.delay)
    # Weng 2026 の実測: 50 mM + Mg2+ 3 mM とみなした SYBR 試薬、0.4 uM、59 C で、尾部つきなら遅れは 1 サイクル未満
    c = dict(na=0.05, mg=0.003, dntp=0.0008, primer=0.4e-6)
    x, y = (Evaluator(MODEL, Conditions(**c), uncertainty=False, tailed=q) for q in (False, True))
    assert x.site(x.primer(p), p, ta=59.0).delay > 14 and y.site(y.primer(p), p, ta=59.0).delay < 5


def test_tm_counts_folding(ev):
    """折りたたみが強い配列でも、Tm はちょうど半分に結合する温度"""
    for a, b in (("ACCCGTCAAGGATGACGGGTA", "ACCCGTCAAGCATGACGGGTA"), ("GTCTGAACTATCAGACAA", "GTCTGAACGATCAGACAA")):
        p = ev.primer(a)
        assert ev.site(p, b, ta=ev.site(p, b).tm).bound == pytest.approx(0.5, abs=0.002)


def test_vendor_temperature_rules():
    gc = "GCCGGCACGTCCGAGCTGCGTCACCGCCGT"
    ta = lambda b, s: (lambda e: e.rule_ta([e.primer(s)]))(evaluator(b))
    assert [ta("takara_primestar_gxl", s) for s in (SAR, SBR)] == [55.0, 60.0]                # 2(A+T)+4(G+C)-5 = 49 と 63
    assert [ta(b, gc) for b in ("neb_taq_standard", "neb_onetaq_standard", "toyobo_kod_one")] == [68.0] * 3
    assert ta("kapa_hifi_hs_readymix", SAR) == 65.0 and ta("takara_mightyamp_v3", gc) == 60.0
    for b in presets():                                                 # 規則の温度が高すぎるプライマーでは下げるので、推奨温度なら、完全に合う鋳型は遅れない
        e = evaluator(b)
        for s in (SAR, SBR, gc):
            p = e.primer(s)
            h = e.site(p, s)
            assert h.ta == e.standard_ta([p]) == min(e.rule_ta([p]), e.perfect_ta_max(p) - 1.0) == pytest.approx(h.ta_rec) and h.delay < 1.0 and h.level == "高い"
    e = evaluator("kapa_hifi_hs_readymix")
    assert e.standard_ta([e.primer(SAR)]) == pytest.approx(60.2, abs=0.05) and e.standard_ta([e.primer(SBR), e.primer(SAR)]) == e.standard_ta([e.primer(SAR)])
    e, q5 = evaluator("neb_taq_standard"), evaluator("neb_q5")
    assert e.standard_ta([e.primer(SAR)]) == pytest.approx(e.primer(SAR).perfect()[0] + presets()["neb_taq_standard"]["ta_offset_C"])
    assert q5.G50 == RULES["priming"]["G50_proofreading"] != e.G50 and evaluator(G50=-9.0).G50 == -9.0


def test_standard_temperature_follows_the_weakest():
    """2本のうち Tm の低いほう、混合塩基なら、最も弱い配列に合わせる"""
    e, off = evaluator(), RULES["taq_offset_C"]
    a, b, m = e.primer(SAR), e.primer(SBR), e.primer("GTGYCAGCMGCCGCGGTAA")
    assert e.standard_ta([a, b]) == e.standard_ta([b, a]) == pytest.approx(min(a.perfect()[0], b.perfect()[0]) + off)
    assert e.standard_ta([m]) == pytest.approx(min(72.0, min(m.product(v).tm() for v in variants(m.seq)) + off), abs=0.01)


def test_memory_can_be_released(ev):
    e = evaluator(uncertainty=False)
    a = e.site(e.primer(SAR), "CGACTGTTTACCAAAAACAT").tm
    e.clear()
    assert not e._cache and e.site(e.primer(SAR), "CGACTGTTTACCAAAAACAT").tm == a


def test_recommended_temperature(ev):
    p = ev.primer(SAR)
    ok, bad = ev.site(p, SAR), ev.site(p, "CGACTGTTTACCAAGAACAT")
    assert ok.ta_rec == pytest.approx(p.perfect()[0] + RULES["taq_offset_C"], abs=0.01)
    assert bad.ta_rec < ok.ta_rec and ev.site(p, "CGACTGTTTACCAAGAACAT", ta=bad.ta_rec).delay_bind < 0.5
    # 遅れ始める温度との差は 3 C。標準の温度にもともと余裕がない試薬では 1 C
    for buffer, margin in (("takara_taq", 3.0), ("kapa_hifi_hs_readymix", 1.0)):
        e = evaluator(buffer)
        h = e.site(e.primer(SAR), "CGACTGTTTACCAAAAACAT")
        assert h.ta_rec == pytest.approx(h.ta_max - margin, abs=0.01)


# ---------------------------------------------------------------- 鋳型から探す
def test_search_finds_planted_sites(ev):
    bg = background(0)
    a, b = "CGCCTGTTAACAAAAACAT", "CGCTTGTTTACCAAAAACAT"                                    # 1塩基ギャップ + 1 ミスマッチ / 2 ミスマッチ
    x, y, z = bg(3000), bg(2500), bg(1500)
    hits = ev.search(ev.primer(SAR), x + a + y + revcomp(b) + z, top=2)
    for start, n, strand in ((len(x) + 1, len(a), "+"), (len(x + a + y) + 1, len(b), "-")):   # 端の数塩基は、隣の配列によって整列が変わりうる
        assert any(h.strand == strand and abs(h.start - start) <= 4 and abs(h.end - start - n + 1) <= 4 for h in hits)
    e, t = evaluator(uncertainty=False), "N" * 300 + bg(100) + SAR[:9] + "C" + SAR[10:] + bg(100) + "N" * 300
    h = e.search(e.primer(SAR), t.lower())[0]                                               # N の続く配列。小文字でもよい
    assert (h.start, h.end, h.n_mismatch) == (401, 420, 1)
    a, b = "CGCCTGTTTATCGAAACAT", "CGCCGGTTTATCAAGAACAT"                                     # 概算では b のほうがよく見えるが、正確に計算すると a
    t = "GATTACCGAG" + a + "GTCAGGTACC" + b + "CTGGAGTCAC"
    assert min(ev.spots(ev.primer(SAR), t), key=lambda x: x.dG).start == 40 and [ev.search(ev.primer(SAR), t, top=k)[0].start for k in (1, 2)] == [11, 11]
    assert ev.search(ev.primer(SAR), t, top=2)[1].start == 40


def test_search_covers_gaps_up_to_six_bases(ev):
    """長い鋳型から探しても、部位の切り出しが足りずに Tm が低く出ることがない"""
    bg, p = background(5), ev.primer(SAR)
    for extra in ("CTCCT", "CTCCTC"):                                  # 鋳型に5塩基、6塩基の余分
        x, site, y = bg(300), SAR[:9] + extra + SAR[9:], bg(300)
        wide = ev.site(p, x[-14:] + site + y[:14], x[-15], y[14])     # 部位の両側に14塩基の余裕をつけて計算した値
        for t in (x + site + y, revcomp(x + site + y)):
            h = ev.search(p, t)[0]
            assert h.end - h.start + 1 == len(site) and h.n_gap == len(extra) and h.tm == pytest.approx(wide.tm, abs=0.1)


def test_search_handles_ambiguous_templates(ev):
    p, x = ev.primer(SAR), "GATTACAGATTACCAGG"
    r = ev.search(p, x + SAR.replace("ATC", "RTC", 1) + x)[0]
    assert r.n_mismatch == 0 and r.ambiguous == 1                      # R (A か G) は A に合うとみなす
    assert ev.search(p, x + "NN" + SAR + "NN" + x)[0].ambiguous == 0   # 数えるのは、部位の中だけ
    n = ev.search(p, x + SAR[:9] + "N" + SAR[10:] + x)[0]
    assert n.n_mismatch == 1                                           # N は合わないとみなす


def test_folding_of_the_template_site_is_included():
    """鋳型の結合部位が自分で折りたたむと、その分だけ結合が弱まる"""
    ev = Evaluator(default_model(), conditions("takara_taq"), ta=45.0, uncertainty=False)
    p = ev.primer("CGCCTGTTTATCAAAAACAT")
    h = ev.site(p, "CGACTGTTTACCAAAAACAT")
    fold = Hairpin(revcomp(h.site), ev.model, ev.cond).penalty(45.0)
    assert h.site_fold == pytest.approx(fold, abs=0.05) and fold > 0.5
    d = Duplex(p.seq, "N" + "".join(COMP[c] for c in h.site) + "N", ev.model, ev.cond)
    assert h.dG == pytest.approx(d.dG(45.0) + p.fold(p.seq).penalty(45.0) + h.site_fold, abs=1e-6)
    s = "GAAGGAGAAGAGGAAGAGGA"                                            # 相補鎖はピリミジンだけなので、折りたためない
    assert ev.site(ev.primer(s), s).site_fold < 0.01
    bg, p = background(11), ev.primer("ACCCGTCAAGGATGACGGGTA")              # 数えるのは、プライマーと向かい合う部分だけ
    h = ev.search(p, bg(80) + "GGCC" + "ACCCGTCAAGCATGACGGGTA" + "GGCC" + bg(80))[0]
    assert h.site_fold == pytest.approx(Hairpin(revcomp(h.site[h.span[0]:h.span[1] + 1]), MODEL, ev.cond).penalty(45.0), abs=1e-6) and h.site_fold > 1


def test_hairpin_loop_rules():
    """紫外融解で測ったヘアピンの Tm (Ke 2025) に、ループの種類によらず、かたよりなく合うこと"""
    uv = {"GAAA": [("GTTTTTGGAAACAAAAAC", 1.05, 67.0), ("CGTGTCGGAAACGATACG", 1.05, 63.7), ("GTTCAAGGAAACTTGAAC", 1.05, 70.0),
                   ("GTCTAAGGAAACTTAGAC", 0.075, 54.2), ("GTATCGAAAGATAC", 0.075, 53.8), ("GATAAGGGAAACCTTATC", 0.075, 51.8)],
          "4塩基": [("GATCATGAATATGATC", 0.075, 53.0), ("CAATCTCGGTAGATTG", 0.075, 48.3), ("GATCCATGACTGGATC", 0.075, 47.3), ("GATCTTTCGCAAGATC", 0.075, 41.3),
                  ("GATCTGACACCAGATC", 0.075, 45.4), ("GATCTTGCTGAAGATC", 0.075, 38.9), ("CCAAATCAGTATTTGG", 0.075, 36.0), ("GCTTTCAATCGAAAGC", 0.075, 43.5),
                  ("CGACTGGACTCAGTCG", 0.075, 45.0), ("GATCCAGAGATGGATC", 0.075, 50.1)],
          "3塩基": [("GATCTCTTCGAGATC", 0.075, 54.4), ("GATCTCATAGAGATC", 0.075, 53.6), ("GATCAGCACCTGATC", 0.075, 51.3), ("GATCGAACATCGATC", 0.075, 52.6),
                  ("GATCTGGGTCAGATC", 0.075, 47.3), ("GATCGAAAATCGATC", 0.075, 47.8), ("GATCGACAATCGATC", 0.075, 47.8)]}
    for kind, rows in uv.items():
        e = np.array([Hairpin(s, MODEL, Conditions(na=na)).tm() - obs for s, na, obs in rows])
        assert abs(e.mean()) < 2.5 and (e ** 2).mean() ** 0.5 < 6.5, (kind, e.round(1))


def test_long_hairpin_loops():
    assert [hairpin_loop(n) for n in (4, 30, 60)] == pytest.approx([3.5, 6.3, 6.3 + 2.44 * R * 310.15 * math.log(2)])


def test_clean_accepts_alignment_gaps_and_rna():
    assert clean("cgcc-ugtt aa\n") == "CGCCTGTTAA"


def test_buffers_are_complete():
    for k, b in presets().items():
        assert {"name", "mono_mM", "mg_mM", "dntp_mM", "primer_uM", "vendor_rule", "source"} <= set(b), k
        assert set(b["assumed"]) <= {"mono_mM", "mg_mM", "dntp_mM"} and isinstance(b["proofreading"], bool), k


def test_alignment_does_not_depend_on_the_evaluated_temperature(ev):
    """ミスマッチとギャップの数は、評価する温度によらない (Octopus minor の 16Sar の部位。Tm は約 35 C)"""
    got = {(h.n_mismatch, h.n_gap, h.from3, h.alignment) for h in (ev.site(ev.primer(SAR), "TTTTGTCTGTTTTATCAAAAACATGTCT", ta=t) for t in (35.0, 45.0, 55.0, 65.0))}
    assert len(got) == 1 and got.pop()[:3] == (2, 1, 11)


# ---------------------------------------------------------------- 推定し直す道具 (fit/)
def test_share_of_the_designed_structure():
    """fit/screen.py は、推定し直すときにだけ使うので、本体の計算を変えたときに動かなくなっても気づきにくい"""
    pytest.importorskip("pandas")
    pytest.importorskip("scipy")
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "fit"))
    import screen
    screen.init()
    top = "GCGTACCTGATTCGAC"
    share = lambda bottom, pairs: screen.p_design(top, bottom, pairs, 320.0, 0.067, False)
    every = [(i, i) for i in range(len(top))]
    assert 0.9 < share(comp(top), every) <= 1.0
    assert share(comp(top), every[:4]) < 0.01                          # 設計が4塩基対だけなら、ほとんどの分子は設計と違う構造になる


@pytest.mark.parametrize("args, word", [(("fep/ddg.py", "fep"), "46 脚の結果"), (("oxdna/compare.py", "oxdna", "oxdna_specs"), "16Sar_pm")])
def test_simulation_summaries(args, word):
    """simulation/README.md の集計のコマンドが動く (比べる相手の表は、配布先にはないことがある)。日本語を表せない文字コードでも止まらない"""
    here = os.path.join(ROOT, "simulation")
    for enc in ("utf-8", "ascii"):
        r = subprocess.run([sys.executable, os.path.join(here, args[0]), *(os.path.join(here, "results", x) for x in args[1:])],
                           capture_output=True, env={**os.environ, "PYTHONIOENCODING": enc})
        assert r.returncode == 0 and word.encode(enc, "replace") in r.stdout, r.stderr.decode(enc, "replace")
