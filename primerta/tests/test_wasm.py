"""ウェブ版の計算エンジン (../web/primerta.js と、その中の WebAssembly) が、Python 版と同じ値を出すこと。Node.js 18 以上が必要。
python -m pytest tests/test_wasm.py -q"""
import base64
import csv
import importlib.util
import itertools
import json
import math
import os
import random
import shutil
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."), HERE]
from primerta import cli   # noqa: E402
from primerta.cli import columns   # noqa: E402
from primerta.conditions import Conditions   # noqa: E402
from primerta.energy import LETTERS, default_model   # noqa: E402
from primerta.hybrid import R, Duplex, falling_root   # noqa: E402
from primerta.motifs import BASES, COMP, IUPAC   # noqa: E402
from primerta.pcr import Evaluator, Spot, conditions, presets   # noqa: E402
from primerta.scan import revcomp   # noqa: E402
from test_scan import SAR, SBR, templates   # noqa: E402

NODE, WEB = shutil.which("node"), os.path.join(HERE, "..", "..", "web")
pytestmark = pytest.mark.skipif(not NODE or not os.path.exists(os.path.join(WEB, "primerta.js")), reason="Node.js か、ウェブ版のファイル (../web/) がない")
MIFISH = "GYYGGTAAAWCTCGTGCCAGC", "CATAGKRGGGTRTCTAATCCYMGTTTG"
TAQ = dict(preset="takara_taq", mono=55, mg=1.5, dntp=.8, primer=.2, dmso=0, ta=None, tailed=False)


def node(mode, jobs, fails=False):
    p = subprocess.run([NODE, os.path.join(HERE, "web.mjs"), mode], input=json.dumps(jobs), capture_output=True, text=True, encoding="utf-8", timeout=300)
    assert p.returncode == 0, p.stderr
    out = json.loads(p.stdout)
    assert fails or not [x["error"] for x in out if "error" in x]
    return out


def search(primers, data, cond=TAQ, min_tm=30, min_id=0, max_product=5000, workers=2, heads=None):
    """ウェブ版で探す。primers = F と R の組が並んだもの (heads = 見出しを与えるなら、どんな並びでもよい)、data = ファイルの中身"""
    return dict(primers=[[heads[k] if heads else f"{k // 2}-{'FR'[k % 2]}", p] for k, p in enumerate(primers)],
                source=base64.b64encode(data if isinstance(data, bytes) else data.encode()).decode(), cond=cond, minTm=min_tm, minId=min_id, maxProduct=max_product, workers=workers)


def raw_setup(name="takara_taq"):
    c = conditions(name)
    return ["setup", [c.mono, c.mg, c.dntp, c.conc_eff, c.tm_shift] + [None] * 6 + [0, 0]]


def raw_primer(p):
    return ["primer", [], [sum(1 << BASES.index(b) for b in IUPAC[x]) for x in p]]


def fasta(seqs):
    return "".join(f">{k} x\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n" for k, s in enumerate(seqs))


def same(a, b):
    """画面の値 a が、b と同じか。計算の途中の丸めのために、最後の桁が1つ違うのはかまわない"""
    if a == str(b):
        return True
    try:
        digits = len(a.split(".")[1]) if "." in a else 0
        return math.isclose(float(a), float(b), rel_tol=1e-3 if "e" in a or float(a) < 1 else 0, abs_tol=1.01 * 10 ** -digits)
    except ValueError:
        return False


def test_the_built_file_is_up_to_date():
    """primerta/data/ の値か wasm/ のプログラムを変えたら、wasm/build.py で作り直す"""
    spec = importlib.util.spec_from_file_location("wasm_build", os.path.join(HERE, "..", "wasm", "build.py"))
    build = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(build)
    with open(os.path.join(WEB, "primerta.data.js"), encoding="utf-8") as f:
        s = f.read()
    data = json.loads(s[s.index("{"):s.rindex("}") + 1])
    del data["wasm"]
    assert data == json.loads(json.dumps(build.settings()))


@pytest.mark.parametrize("change", [{}, dict(preset="toyobo_kod_one", mono=50, mg=2, primer=.3, ta=50, tailed=True), dict(preset="neb_q5", mono=50, mg=2, primer=.5, dmso=5),
                                    dict(preset="takara_primestar_gxl", mono=50, mg=1), dict(mono=100, mg=0, dntp=0, primer=1)])
def test_every_value_matches_the_python_version(change):
    c = {**TAQ, **change}
    ev = Evaluator(default_model(), conditions(c["preset"], na=c["mono"] / 1e3, mg=c["mg"] / 1e3, dntp=c["dntp"] / 1e3, primer=c["primer"] / 1e6, dmso=c["dmso"]), None,
                   presets()[c["preset"]], tailed=c["tailed"])
    rng, P = random.Random(str(change)), (SAR, SBR, *MIFISH)
    seqs = templates(rng, SAR, SBR, 5) + templates(rng, *MIFISH, 5)
    got, = node("search", [search(P, fasta(seqs), c, 20)])
    for k, seq in enumerate(P):
        p, x, pair = ev.primer(seq), got["primers"][k], [ev.primer(s) for s in P[k & ~1:][:2]]
        hairpin, own = p.self_structures()
        want = (*p.perfect(), ev.rule_ta([p]), ev.perfect_ta_max(p), ev.standard_ta([p]), hairpin, c["ta"] or ev.standard_ta(pair))
        assert [x[name] for name in ("lo", "hi", "ruleTa", "taMax", "standardTa", "hairpin", "ta")] == pytest.approx(want, abs=3e-3)
        if set(seq) <= set(BASES):
            assert [d["tm"] for d in got["dimers"] if d["a"] == d["b"] == k] == pytest.approx([own], abs=3e-3)
    assert len(got["rows"]) >= 20
    for x in got["rows"]:
        k, s, n = int(x["query_id"][0]) * 2 + "FR".index(x["query_id"][2]), seqs[int(x["contig"])], len(x["expanded_query"])
        h = ev.at(ev.primer(P[k]), Spot(0., x["strand"], 0, 0, s, x["at"] if x["strand"] == "+" else len(s) - x["at"] - n), got["primers"][k]["ta"])
        names = ("Tm", "Tm_sd", "Tm_perfect", "dTm", "dTm_sd", "Ta_rec", "Ta_max", "Ta", "dG_Ta", "bound", "delay_cycles", "delay_3end", "site_fold", "level", "mismatch", "gap", "defect_from_3end",
                 "ambiguous", "missing")
        want = {"expanded_query": h.variant, "start": h.start, "end": h.end, **dict(zip(names, columns(h)))}
        assert not [(name, x[name], b) for name, b in want.items() if not same(x[name], b)], x
        # 整列は、ギャップを除くと、プライマーと鋳型の配列になる
        q, t = (x[name].replace("-", "") for name in ("query_align", "db_align"))
        assert (q if x["strand"] == "+" else revcomp(q)) == h.variant and t == s[h.start - 1:h.end]


def test_the_rule_of_every_reagent():
    """試薬ごとの、推奨アニーリング温度の決め方。2本目のプライマーは Tm が高く、上限のある試薬では上限の温度になる"""
    P = SAR, "GCGGCCTGCCGGACGCCTGCGGACCTGC"
    for (name, preset), x in zip(presets().items(), node("search", [search(P, fasta([SAR]), {**TAQ, "preset": name}) for name in presets()])):
        ev = Evaluator(default_model(), conditions(name, na=.055, mg=1.5e-3, dntp=.8e-3, primer=.2e-6), None, preset)
        for p, y in zip(map(ev.primer, P), x["primers"]):
            assert [y["ruleTa"], y["standardTa"]] == pytest.approx([ev.rule_ta([p]), ev.standard_ta([p])], abs=3e-3), (name, p.seq)


def test_loop_energies_match_the_python_version():
    m, rng, jobs, want = default_model(), random.Random(3), [raw_setup()], []
    for a, b in ((a, b) for a in range(11) for b in range(11) if a + b <= (10 if a and b else 6)):
        for _ in range(100):
            x, y, *loops = rng.choice("ACGT"), rng.choice("ACGT"), *("".join(rng.choice("ACGTN" if rng.random() < .1 else "ACGT") for _ in range(n)) for n in (a, b))
            want.append(m.loop(COMP[x], loops[0], COMP[y], x, loops[1], y))
            jobs.append(["energy", [], [LETTERS.index(x), LETTERS.index(y), a, *map(LETTERS.index, "".join(loops))]])
    for (_, *got), x in zip(node("raw", jobs)[1:], want):
        assert got == pytest.approx([float(v) for v in x], abs=1e-9)


def windows(p, strand):
    """プライマー p を、鎖の上の位置 off に1塩基ずつずらして置く、WebAssembly の計算 (30 C で) -> [(off, 仕事)]"""
    return [(off, ["site", [0, off - max(0, off - 8), 30], list(strand[max(0, off - 8):off + len(p) + 8].encode())]) for off in range(1 - len(p), len(strand))]


def test_every_site_is_found():
    """すべての位置を1つずつ計算した結果と比べる。部位は、表示する整列の右端が、ちょうどプライマーを置いた位置を示す所。
    手早い計算で場所を絞ってから探すので、塩基対が半分しかないような部位は、まれに見落とす (search.rs の初めを参照)"""
    rng, total, lost = random.Random(4), 0, 0
    # mixed = 鋳型の塩基を混合塩基にする割合、unit = 繰り返しの単位。繰り返しの中では、少しずつずれたどの位置にも、同じくらい強く結合する
    known = [(x, 0, "") for x in (SAR, SBR, *MIFISH, "GTGYCAGCMGCCGCGGTAA", "GGACTACNVGGGTWTCTAAT", "TCDGGRTGNCCRAARAAYCA")] + [(SBR, .3, "")]
    repeats = [("TACGCATCCCAGTTTGAGACG" + "CAG" * 4, 0, "CAG"), ("GGCCCC" * 3 + "G", 0, "GCC"), ("TGTGGGAGTTTCCA" + "CCG" * 4, 0, "CCG"), ("ACACACACACTTTCTGTCAT", 0, "AC")]
    for p, mixed, unit in known + repeats:
        text = "".join(x for x in templates(rng, p, p, 60) if len(x) < 100)[:200 if unit else 1100]
        text += "".join(rng.choice("ACGT") if rng.random() < .05 else c for c in unit * 80)[:160]
        text = "".join(rng.choice([k for k in "RYSWKMBDHVN" if c in IUPAC[k]]) if mixed and c in "ACGT" and rng.random() < mixed else c for c in text)
        both = [windows(p, t) for t in (text, revcomp(text))]
        jobs = [raw_setup(), raw_primer(p), ["text", [], list(text.encode())], ["aim", [30, .65]], ["find", [0]], ["aim", [30, 0]], ["find", [0]]] + [job for w in both for _, job in w]
        out = iter(node("raw", jobs)[4:])
        finds = [next(out), next(out), next(out)][::2]
        tm, dg, place, same_bases = {}, {}, {}, {}
        for side, w in enumerate(both):
            for off, _ in w:
                n, *v = next(out)
                pairs = list(zip(v[18 + len(p)::2], v[19 + len(p)::2]))
                if not n or v[0] is None or v[0] < 30:                          # None = どの温度でも、半分も結合しない
                    continue
                extra = sum(max(0, (k2 - k) - (i2 - i)) for (i, k), (i2, k2) in zip(pairs, pairs[1:]))
                tm[side, off], dg[side, off], place[side, off], same_bases[side, off] = v[0], v[5], (side, int(pairs[-1][1] - pairs[-1][0]) + max(0, off - 8)), len(pairs) / (len(p) + extra)
        near = lambda x, y: x[0] == y[0] and abs(x[1] - y[1]) < len(p) / 2
        for (_, *found), min_id in zip(finds, (.65, 0)):
            found = {(int(side), int(off)) for _, side, off, _ in zip(*[iter(found)] * 4)}
            assert not [x for x in itertools.combinations([place[y] for y in found], 2) if near(*x)]
            for x in found:                                                     # まれに、2つの位置が互いを示すことがある
                assert same_bases[x] >= min_id and x in (place[x], place[place[x]]), (p, min_id, x)
            for x in (x for x in tm if place[x] == x and same_bases[x] >= min_id):      # 半分より多く重なる部位は、結合の強いほうだけが出る
                if not any(near(x, place[y]) and dg[y] < dg[x] + .5 for y in found):
                    assert not min_id and tm[x] < 35, (p, x, tm[x])
                    lost += 1
            total += len(found)
    assert total >= 200 and lost <= 2


@pytest.mark.parametrize("p, text, want", [
    (MIFISH[0], "CTTCGACTCGAGGCGGGTTAATAGAGTTTGACTGGCTGGCCCGCAGGA", [("13", "36", "-", 37.90)]),
    (SBR, "GTCTAGTGGGCTACGTGTCGTAGTTCAAACGTGATGAGACTGAC", [("13", "32", "-", 34.78)]),
    (MIFISH[0], "CGCGCAGAAAAACTCGATAAACCGTCTTGCCAATCAGCAATCAATG", [("13", "34", "+", 35.84)]),
    ("CCTACGGGNGGCWGCAG", "GTGCAGCCTTATAGCCCCGGTTCGCCTCTTTACTTTGCACTGCCCCGTGGCCGCCCGGAACATTTATGTCATACTCGACGGATAAGCGTA", [("35", "50", "-", 43.18)]),
    # 繰り返し配列。同じ場所を2回出したり、弱いほうの位置を出したりしない
    ("CCTTACTAACACACACA", "CACTATGTTAACGTGCAGTCAGCGTAGTCACCGAGTTGGGCCTTACTAAACACACAACACACACACACACACACACACACACACGGGAACGTCTAT", [("41", "56", "+", 39.73)]),
    ("CTAGTTCCACGATAACTGTC", "GATCCATGCAAGTCCATTGCACCGGGTGTCGTCTAGTTCCACGACTAGTTCCACGATAACTGTCCTAGAACGAACTTGATAGAGTGAAACGTAGGCATCAGTTGCA", [("45", "64", "+", 56.46), ("33", "50", "+", 43.37)]),
    ("TACGCATCCCAGTTTGAGACGCAGCAGCAGCAGCAG", "GCAGCAGCAGCAGCAACAGCAGCAGCAGCAACAGCAGCAGCAGCAGCAGCAGCAGCAGCAG", [("30", "61", "+", 64.77), ("2", "34", "+", 60.81)]),
    ("GGCCCCGGCCCCGGCCCCG", "GCCGCCGCCTCCGCCGCCGCCGCCGCCGCCGCCGCCGCCGCCCA", [("7", "31", "+", 42.34)]),
    ("CTAGTGGGGTATCTAGTGGGGTATCT", "CCATCTAGCGTGGTCTGTCGTGCGTTATCTATAGGGGAATCTAGCTGGGTATCTTGTGGGATATCT", [("41", "66", "+", 49.09), ("17", "42", "+", 41.12)]),
    # 同じ構造が、いくつかの位置にできるときは、Tm を計算した位置のものを出す (7-22 の Tm は 36.95)
    ("AGCTATACGCCCCGGCC", "GGCCGCGGCCCCGGCCCCGGCCCCGGCCCCGGCCC", [("13", "28", "+", 51.28)]),
    # 弱い部位が先に見つかっても、半分より多く重なる、もっと強い部位を出す
    ("TGGCAAGTTCTGTAGCGCCTGCAGG", "CTGAGCGACATGGATGTCTCCTCGAAGCTATCCCACGCAAGTTCTGTAGCGCCTGCAGGACTCATGAAGATGTTAAGATATATTTGTACATCCAA", [("35", "59", "+", 68.13), ("43", "64", "-", 36.80)]),
    # 欠失を入れるプライマーのように、前半と後半が、少し離れた2か所に合うもの
    ("ACGGGCGCTTTCTTGTGCGACTAGGTAATAACTTTATAGAGCC", "AAAAGAGCTGCTAACTGTACGGGCGCTTTCTTGTGCGACTGGGCATCTCCCTCTAGGTAATAACTTTATAGAGCCAACCACTCGGTATATAGCCGCC", [("19", "59", "+", 68.80)]),
    ("GGGTACTAAATGATGAGTAGAACGTCATATCTCGGTTCTTGCCTGTA", "TTATGCTGCGACTCTCCGACGGGGTACTAAATGATGAGTAGAACGTCATTACGATGCCGGACAATCTCGGTTCTTGCCTGTATTGAACGCTGGTTCCAACA", [("22", "61", "+", 63.22)]),
])
def test_weak_sites_are_not_lost(p, text, want):
    got, = node("search", [search((p, SAR), fasta([text]), min_id=65)])
    rows = [x for x in got["rows"] if x["query_id"] == "0-F"][:len(want)]
    assert [(x["start"], x["end"], x["strand"]) for x in rows] == [x[:3] for x in want] and all(same(x["Tm"], y[3]) for x, y in zip(rows, want)), rows


@pytest.mark.parametrize("p, text, limits, want", [
    # 5' 側に長いバルジができるもの、片側だけにギャップが続くものなど、手早い計算が、実際より弱いとみなしやすい部位。Tm の下限を上げても下げても、同じものが出る
    ("CCGAGGGGGGGCGCCGTGATACTGTGTAGG", "GGAAGCACTCCGACCCGCTAGAGCGGGGGCGCCGTTGGGAGGCCCTTGCGTGTG", (30, 50, 55), ("19", "42", "+", 60.11)),
    ("CCGGGGGGCGCTGGGTTATTAC", "CTGGGCTCTAGTGCTGCCGGGCGGCGCTGGGGGCGGGGGACGGTTG", (30, 50, 55), ("17", "34", "+", 56.80)),
    ("CACGGGGGCGCAGTTAGG", "GCCCTTAGCCACGGATTGCGAAGGAATAGGGACGCAGGATAA", (30, 35), ("10", "30", "+", 36.80)),
    ("TCAGCGCGGTTTCATCGTACGTT", "AAATGTTCTAGAGGTCAGCGACTGACAGCGGCGTTTTCGAGAGTCGG", (30, 35), ("15", "35", "+", 36.32)),
    ("ACGGCGCGCGGGGACCCT", "CCGGACATGGACGACAGTCGGGGAGCACCGGCGCGCCCTGCC", (30, 40), ("11", "30", "+", 49.93)),
    ("CGCGTGAAAAGTCGTGCGAATATCCATACGTA", "CGTGCGAATATCCAGTTAAAAGTCGTGAGAATACTCGTTGACGA", (30, 42), ("11", "39", "+", 49.33)),
    ("CGATTAATTTTTTTAGTACCTGAATCATC", "AGTACCTGAATCATTTAATTTTCTAGTACCTGATCG", (30, 40), ("12", "35", "+", 44.19)),
])
def test_sites_at_other_limits(p, text, limits, want):
    for got in node("search", [search((p, SAR), fasta([text]), min_tm=x, min_id=65) for x in limits]):
        assert [x for x in got["rows"] if x["query_id"] == "0-F" and (x["start"], x["end"], x["strand"]) == want[:3] and same(x["Tm"], want[3])], got["rows"]


def test_sites_shown_only_by_other_windows():
    """低い温度まで探すとき。混合塩基を含むプライマーでは、部位の位置に置いた窓を手早く計算すると、弱すぎるように見えることがある。
    少しずれた窓がその部位を示すなら、正確に計算して出す"""
    for p, text, want in (("GRCTRGAATGAAWGGTTTGACG", "TACTCATTCTAGCAGGGTCACTCCCATGGGGGCATGGGACGGTTCGGTAAAACTAGGGGTGGAGGAAAGG", ("31", "47", "+", 18.19)),
                          ("TCTHRRANAGGATTGCGCTGTTA", "CAAGCAACAGAAAATCTGACCAAGATGATCCGGCAAATTTGCCGATTAACGGAACAAGTTACCCTAGGGA", ("29", "48", "+", 5.42))):
        got, = node("search", [search((p, SAR), fasta([text]), min_tm=0, min_id=50)])
        assert [x for x in got["rows"] if x["query_id"] == "0-F" and (x["start"], x["end"], x["strand"]) == want[:3] and same(x["Tm"], want[3])], (p, got["rows"])


def test_short_repeats():
    """TGCC の繰り返しの中では、4塩基ずつずれたどの位置にも、同じように結合する。半分より多くは重ならない位置を、端から端まで出す"""
    got, = node("search", [search(("TACCGTGCCTGCCTGCCTGC", SAR), fasta(["TAGTTCTCGCCCGGTAGCGAGTGGTGTGACTACCG" + "TGCC" * 30 + "CTACTCGTTGCGGCGTACCTCGATAAGTTA"]), min_tm=55, min_id=65)])
    at = sorted(int(x["end"]) for x in got["rows"] if x["query_id"] == "0-F")
    assert at[0] == 50 and at[-1] > 135 and all(10 <= b - a < 20 for a, b in zip(at, at[1:])), got["rows"]


def test_long_templates_are_cut_seamlessly():
    """長い鋳型は、5 万塩基ごとに区切って探す。その境目のまわりだけを切り出して探した結果と同じになる"""
    rng = random.Random(1)
    t = "".join(templates(rng, SAR, SBR, 900))[:120_000]
    part = lambda a: t[a - 1000:a + 1500]
    whole, *parts = node("search", [search((SAR, SBR), fasta([s])) for s in (t, part(50_000), part(100_000))])
    assert len(t) == 120_000 and whole["records"] == [dict(name="0", length=120_000, dna=True)]
    for a, got in zip((50_000, 100_000), parts):
        near = lambda rows, shift: sorted((x["query_id"], x["strand"], int(x["start"]) + shift, int(x["end"]) + shift, x["Tm"], x["db_align"]) for x in rows if abs(int(x["start"]) + shift - a - 250) < 600)
        want = near(got["rows"], a - 1000)
        assert len(want) >= 10 and near(whole["rows"], 0) == want


def test_sites_across_a_border():
    """区切りの境目 (50,256 塩基) の前後に、位置を 5 塩基ずつずらして部位を並べる。まわりだけを切り出したときと同じ値になる"""
    rng = random.Random(2)
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    s, site = rnd(60_000), "".join(rng.choice(IUPAC[c]) for c in MIFISH[1])
    row = "".join(site + rnd(7) for _ in range(20))
    seqs = [s[:49_900 + q] + row + s[49_900 + q + len(row):] for q in range(1, 34, 5)]
    got = node("search", [search((MIFISH[1], SAR), fasta([t])) for t in seqs] + [search((MIFISH[1], SAR), fasta([t[49_000:52_000]])) for t in seqs])
    near = lambda x, shift: sorted((r["strand"], int(r["start"]) + shift, int(r["end"]) + shift, r["Tm"]) for r in x["rows"] if r["query_id"] == "0-F" and 49_300 < int(r["start"]) + shift < 51_500)
    for whole, part in zip(got, got[len(seqs):]):
        assert len(near(whole, 0)) >= 20 and near(whole, 0) == near(part, 49_000)


def test_repeats_across_a_border():
    """繰り返し配列が区切りの境目をまたいでも、半分より多く重なる部位を2回出さない"""
    rng = random.Random(3)
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    for a, n in ((200, 1500), (270, 340), (654, 1500)):
        got, = node("search", [search(("TTAGGG" * 4, SAR), fasta([rnd(50_256 - a) + ("TTAGGG" * n)[:n] + rnd(3000)]), min_tm=50, min_id=90)])
        at = sorted((x["strand"], int(x["start"])) for x in got["rows"] if x["query_id"] == "0-F")
        assert len(at) >= n / 24 - 2 and got["primers"][0]["found"] == len(at) and not [x for x, y in zip(at, at[1:]) if x[0] == y[0] and y[1] - x[1] < 12], (a, n, at)


def test_limits_and_columns():
    data = fasta(templates(random.Random(5), SAR, SBR, 30))
    got, few, alone = node("search", [search((SAR, SBR), data), search((SAR, SBR), data, min_tm=40, min_id=75), search((SAR, SBR), data, workers=0)])
    rows = got["rows"]
    assert (got.pop("workers"), alone.pop("workers")) == (2, 0) and got == alone      # Worker を使っても使わなくても同じ
    assert list(rows[0])[:11] == ["query_id", "expanded_query", "Tm", "contig", "start", "end", "strand", "identity", "query_align", "db_align", "Tm_sd"]
    for x in (x for x in rows if x["ambiguous"] == "0"):
        assert x["identity"] == f"{100 * sum(a == b for a, b in zip(x['query_align'], x['db_align'])) / len(x['query_align']):.1f}", x
    key = lambda v: [(x["query_id"], x["contig"], x["strand"], x["start"], x["end"]) for x in v]
    assert len(few["rows"]) > 10 and key(few["rows"]) == key(x for x in rows if float(x["Tm"]) >= 40 and float(x["identity"]) >= 75)


def test_long_primers_show_the_template():
    """長いプライマーの一部だけが結合するときも、整列の鋳型の側に、鋳型の配列が全部出る"""
    rng = random.Random(7)
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    p, seqs = rnd(60), []
    for a in (0, 10, 20, 30, 40):
        seqs += [rnd(100) + rnd(a) + p[a:a + 20] + rnd(40 - a) + rnd(100)]
    got, = node("search", [search((p, SAR), fasta(seqs + [revcomp(x) for x in seqs]), min_tm=40)])
    rows = [x for x in got["rows"] if x["query_id"] == "0-F"]
    assert len(rows) >= 10
    for x in rows:
        assert x["db_align"].replace("-", "") == (seqs + [revcomp(x) for x in seqs])[int(x["contig"])][int(x["start"]) - 1:int(x["end"])] and int(x["end"]) - int(x["start"]) >= 55, x


def test_products_match_scan(tmp_path):
    path, out = os.path.join(HERE, "..", "examples", "targets.fa"), str(tmp_path / "scan.tsv")
    for ta in (None, 58):                                                       # 58 C では、2サイクル目以降も遅れる
        cli.main(["scan", path, "-f", SAR, "-r", SBR, "-o", out, *(["--ta", str(ta)] if ta else [])])
        with open(out, encoding="utf-8-sig") as f:
            want = list(csv.DictReader(f, delimiter="\t"))
        with open(path, "rb") as f:
            got, = node("search", [search((SAR, SBR), f.read(), {**TAQ, "ta": ta}, min_tm=0)])
        got = {x["contig"]: x for x in got["products"]}
        assert len(want) == 5
        for x in want:
            y = got[x["template"]]
            assert all(same(y[name], x[name]) for name in ("product", "Ta_rec_pair", "Ta_max_pair", "delay_pair", "level_pair", "F_start", "F_end", "R_start", "R_end", "F_Tm", "R_Tm")), (x, y)


def test_choice_among_several_products(tmp_path):
    rng = random.Random(6)
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    R, weak = revcomp(SBR), SAR[:10] + rnd(1).translate(str.maketrans("ACGT", "CATG")) + SAR[11:14] + "T" + SAR[15:]
    seqs = [rnd(50) + SAR + rnd(150) + SAR + rnd(200) + R + rnd(90) + R + rnd(40),            # 同じ強さの4組のうち、最も短いもの
            rnd(50) + SAR + rnd(150) + weak + rnd(200) + R + rnd(40),                          # 短くても、ミスマッチのある部位は選ばない
            rnd(50) + SAR[:-1] + "G" + rnd(150) + weak + rnd(200) + R + rnd(40),               # Tm が低くても、3' 末端が合うほう
            rnd(50) + SBR + rnd(150) + revcomp(SAR) + rnd(40),                                 # R が + 鎖にある
            rnd(50) + SAR + rnd(5100) + R + rnd(40)]                                           # 長すぎる
    path, out = tmp_path / "t.fa", str(tmp_path / "scan.tsv")
    path.write_text(fasta(seqs))
    cli.main(["scan", str(path), "-f", SAR, "-r", SBR, "-o", out])
    with open(out, encoding="utf-8-sig") as f:
        *want, far = csv.DictReader(f, delimiter="\t")
    got, longer = node("search", [search((SAR, SBR), fasta(seqs)), search((SAR, SBR), fasta(seqs), max_product=6000)])
    names = ("product", "F_start", "F_end", "R_start", "R_end", "F_strand", "R_strand")
    assert [[x["contig"], *(x[n] for n in names)] for x in got["products"]] == [[x["template"], *(x[n] for n in names)] for x in want]
    n = int(longer["products"][-1]["product"])
    assert n == 5100 + len(SAR) + len(SBR) and far["note"] == f"too_long:{n}" and len(longer["products"]) == 5 and not longer["notes"]
    assert len(got["notes"]) == 1 and f"{n:,} bp" in got["notes"][0]


def test_shorter_products_and_the_longest_allowed():
    """短いほうを選ぶのは、弱い方の Tm の差が 1 C 以内のときだけ。最大の産物長は、ちょうどその長さまで"""
    rng = random.Random(11)
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    t = rnd(50) + SAR + rnd(150) + "A" + SAR[1:] + rnd(200) + revcomp(SBR) + rnd(40)      # 2つ目の F は、Tm が約 2 C 低い
    got = node("search", [search((SAR, SBR), fasta([t]), min_tm=45, max_product=n) for n in (5000, 412, 411, 242, 241)])
    assert [[x["product"] for x in y["products"]] for y in got] == [["412"], ["412"], ["242"], ["242"], []]


def test_all_kinds_of_files_are_read():
    s = templates(random.Random(2), SAR, SBR, 6)
    s = "".join(s)
    text = fasta([s])
    kinds = {"UNIX": text, "Windows": text.replace("\n", "\r\n"), "BOM": "\ufeff" + text, "UTF-16": ("\ufeff" + text).encode("utf-16-le"), "小文字": text.lower(), "見出しなし": s, "U": text.replace("T", "U"),
             "ギャップ": f">0\n{'--'.join(s[i:i + 7] for i in range(0, len(s), 7))}", "番号と空白": ">0\n" + "\n".join(f"{i + 1:9d} {s[i:i + 10]} {s[i + 10:i + 60]}" for i in range(0, len(s), 60)),
             "名前が日本語": f">アユ\n{s}".encode("cp932"), "名前が日本語で、見出しが長い": f">アユ_ミトコンドリア {'あ' * 400}\n{s}", "字下げ": text.replace("\n", "\n  ").replace(">", " \t>"),
             "隠した所": text + "x" * 300 + "?" * 300 + "\n>1\n" + "X" * 300 + s[:300], "見えない文字": "\u200b" + text.replace("\n", "\u00a0\n\u3000"), "途中にも BOM": ">p\nMKVLAAGIVGLCAKAYLEHEDRLPQQ\n\ufeff" + text, "タンパク質も入っている": ">p\nMKVLAAGIVGLCAKAYLEHEDRLPQQ\n" + text}
    out = dict(zip(kinds, node("search", [search((SAR, SBR), x) for x in kinds.values()])))
    values = lambda x: [{k: v for k, v in row.items() if k != "contig"} for row in x["rows"]]
    assert len(values(out["UNIX"])) > 5
    hidden = out.pop("隠した所")                                                # X と ? が多くても、DNA として読む
    assert [x["dna"] for x in hidden["records"]] == [True, True] and [x for x, y in zip(values(hidden), hidden["rows"]) if y["contig"] == "0"] == values(out["UNIX"])
    assert not [k for k, x in out.items() if values(x) != values(out["UNIX"])]
    names = {k: x["records"][-1]["name"] for k, x in out.items() if x["records"][-1]["name"] != "0"}
    assert names == {"名前が日本語": "アユ", "名前が日本語で、見出しが長い": "アユ_ミトコンドリア", "見出しなし": "genome1"}
    assert [k for k, x in out.items() if x["notes"]] == ["U", "ギャップ", "途中にも BOM", "タンパク質も入っている"]


def test_many_primers_with_every_letter():
    """17 本以上 (lib.rs の FINDERS より多い) を一度に探しても、どのプライマーも自分の部位を見つける。混合塩基の文字は、1本に1つずつ全部使う。最後は、混ざっている配列が 64 より多いもの"""
    rng, ev = random.Random(8), Evaluator(default_model(), conditions("takara_taq"), None, presets()["takara_taq"])
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    P = [rnd(9) + x + rnd(10) for x in IUPAC] + [rnd(20) for _ in range(3)] + ["GGNTGRNTNGGNYTNCCNGC"]
    got, = node("search", [search(P, fasta([rnd(30) + "".join("".join(rng.choice(IUPAC[c]) for c in p) + rnd(30) for p in P)]), min_tm=40, workers=0)])
    for k, (p, x) in enumerate(zip(map(ev.primer, P), got["primers"])):
        assert [x[name] for name in ("lo", "hi", "taMax")] == pytest.approx([*p.perfect(), ev.perfect_ta_max(p)], abs=3e-3), P[k]
        assert any(y["query_id"] == x["id"] and y["start"] == str(50 * k + 31) and y["mismatch"] == "0" for y in got["rows"]), P[k]


def test_the_strongest_sites_are_kept():
    """部位が 2 万か所 (primerta.js の TOP) を超えたら、結合の強いほうを残す"""
    weak = SAR[:4] + "A" + SAR[5:12] + "T" + SAR[13:]
    got, = node("search", [search((SAR, "ACACACACACACACACACAC"), fasta([(weak + "GATTACA") * 10_500 + (SAR + "GATTACA") * 10_500]), min_tm=20, min_id=60)])
    rows = [x["db_align"] for x in got["rows"] if x["query_id"] == "0-F"]
    assert len(rows) == 20_000 and rows.count(SAR) == 10_500 and len(got["notes"]) == 1


def test_wrong_input_is_refused():
    s = "".join(templates(random.Random(2), SAR, SBR, 6))
    P, job = (SAR, SBR), lambda **kw: search(P, fasta([s]), **kw)
    for words, x in {"塩基ではない文字があります (OI/)": search(P, f"ORIGIN\n        1 {s}\n//\n"), "塩基ではない文字があります (ZEFI)": search(P, f"zebrafish\n{s}"),
                     "塩基ではない文字": search(P, s * 200 + "\n//\n"), "最初の行が > で始まっていません": search(P, s + "\n" + fasta([s])), "DNA の配列ではない": search(P, ">p\nMKVLAAGIVGLCAKAYLEHEDRLPQQ\n"),
                     "鋳型の配列がありません": search(P, " \n"), "展開してから": search(P, b"\x1f\x8b\x08" + bytes(50)), "min Tm は": job(min_tm=1000), "min identity は": job(min_id=101), "最大の産物長は": job(max_product=0),
                     "長さは 6〜80 塩基": search((SAR, "ACG"), fasta([s])), "使えない文字があります: I": search((SAR, "ACGTIACGTACGT"), fasta([s])), "塩の濃度が 0": job(cond={**TAQ, "mono": 0, "mg": 0}),
                     "アニーリング温度は": job(cond={**TAQ, "ta": 100})}.items():
        got, = node("search", [x], fails=True)
        assert words in got.get("error", ""), (words, got)


def test_a_search_can_be_cancelled_while_the_file_is_read():
    assert node("cancel", [search((SAR, SBR), ""), search((SAR, SBR), "", workers=0)], fails=True) == [{"error": "AbortError: 中止しました"}] * 2


def test_notes_about_primers():
    got = node("search", [search((p, SAR), fasta([SAR]), {**TAQ, "ta": ta}) for p, ta in (("ATTATATA", None), ("ATTATATA", 50), (SAR, 50), (SAR, 70), ("U" + SAR[1:], 50))])
    weak, hot, good, high, rna = ("".join(x["primers"][0]["notes"]) for x in got)
    assert "Ta に入力してください" in weak and "高すぎます" not in weak and "Ta に入力してください" not in hot and "どの温度でも増幅が遅れます" in hot
    assert "推奨" not in good + high and "高すぎます" not in good and "56.5 °C より高いと" in high and "U を T と読み" in rna


def test_note_about_tails():
    note = "プライマーダイマーは、入力した部分だけで調べました。5' 側の尾部が関わるダイマーは出ません"
    got = node("search", [search((SAR, SBR), fasta([SAR]), {**TAQ, "tailed": x}) for x in (True, False)])
    assert [x["notes"].count(note) for x in got] == [1, 0]


def test_queries_and_groups():
    """画面の入力欄の読み方と、F と R の組の決め方 (web/queries.js)"""
    def read(*lines):
        out, = node("read", ["\n".join(lines)], fails=True)
        if "error" in out:
            return out["error"]
        name = lambda k: out["primers"][k]["name"]
        return [(g["label"], [f"{name(x['F'])}+{name(x['R'])}" for x in g["pairs"]]) for g in out["groups"]], [x["label"] for g in out["groups"] for x in g["pairs"]], out["primers"], out["notes"]
    fa = lambda *heads: read(*(x for h in heads for x in (f">{h}", "ACGT ACGT")))
    # 名前の最後の文字だけが違う2本
    assert fa("Mi-F", "Mi-R", "b_f", "B_R", "xF", "xr", "LCO", "Mi_R", "F", "R")[:2] == (
        [("Mi", ["Mi-F+Mi-R"]), ("b", []), ("B", []), ("x", ["xF+xr"]), ("Mi", []), ("F/R", ["F+R"])], ["Mi", "x", "F/R"])
    # 全角の F と R も読む。区切りの記号だけが違う組が並ぶときは、記号も付けて見分ける
    assert fa("Mi-Ｆ", "Mi-Ｒ", "x-Ｆ", "x-R")[:2] == ([("Mi", ["Mi-Ｆ+Mi-Ｒ"]), ("x", ["x-Ｆ+x-R"])], ["Mi", "x"])
    assert fa("Mi-F", "Mi-R", "Mi_F", "Mi_R", "Mi_r", "x-F", "x-R", "x_F")[:2] == (
        [("Mi-", ["Mi-F+Mi-R"]), ("Mi_", ["Mi_F+Mi_R", "Mi_F+Mi_r"]), ("x", ["x-F+x-R"]), ("x", [])], ["Mi-", "Mi_: Mi_F × Mi_R", "Mi_: Mi_F × Mi_r", "x"])
    # 名前のあとに、組の名前と F か R。そのあとの言葉は読まない
    groups, labels, primers, notes = fa("LCO COI F", "HCO\tCOI\tR", "x\u3000ITS\u3000Ｆ extra words", "  y  ITS  r ", "Mi-F forward primer", "Mi-R reverse primer", "z its R")
    assert groups == [("COI", ["LCO+HCO"]), ("ITS", ["x+y"]), ("Mi", ["Mi-F+Mi-R"]), ("its", [])] and labels == ["COI", "ITS", "Mi"]
    assert primers[:2] == [dict(id="LCO", name="LCO", seq="ACGTACGT", group="COI", role="F"), dict(id="HCO", name="HCO", seq="ACGTACGT", group="COI", role="R")] and primers[4] == dict(id="Mi-F", name="Mi-F", seq="ACGTACGT") and not notes
    # 何本あっても、F と R のすべての組み合わせ。書かれた組の名前は、名前の最後の文字より優先する。最後の文字で決まる組も、名前が同じなら合わせる
    groups, labels, *_ = fa("U-F Mi F", "E-R Mi F", "Mi-F", "U-R Mi R", "Mi_R", "V-F Mi R", "V-R")
    assert groups == [("Mi", ["U-F+U-R", "U-F+Mi_R", "U-F+V-F", "E-R+U-R", "E-R+Mi_R", "E-R+V-F", "Mi-F+U-R", "Mi-F+Mi_R", "Mi-F+V-F"]), ("V", [])] and labels[:2] == ["Mi: U-F × U-R", "Mi: U-F × Mi_R"]
    assert fa("a F", "b R", "c X G", "d X FR")[0] == []                          # 組の名前か、F か R がない
    # FASTA でない入力
    lines = read("LCO COI F\tACGTACGT", "HCO COI R\tACGT ACGT", "", "ACGTACGTAC GTACGTACGT", "acgtry", "\tACGTAC")
    assert lines[0] == [("COI", ["LCO+HCO"])] and [(q["id"], q["seq"]) for q in lines[2]] == [("LCO", "ACGTACGT"), ("HCO", "ACGTACGT"), ("q1", "ACGTACGTACGTACGTACGT"), ("q2", "acgtry"), ("q3", "ACGTAC")]
    # タブで区切った行では、空白の入った名前も使える
    lines = read("MiFish U F\tACGTAC", "MiFish U R\tACGTAG", "Mi F\tACGTAC", " Mi R \tACGTAG")
    assert lines[:2] == ([("U", ["MiFish+MiFish"]), ("Mi", ["Mi F+Mi R"])], ["U", "Mi"]) and [q["id"] for q in lines[2]] == ["MiFish U F", "MiFish U R", "Mi F", "Mi R"] and not lines[3]
    for wrong in ("MiFish-F GTCGGTAAAACTCGTGCCAGC", "LCO COI F GGTCAACAAATCATAAAGATATTGG", "A GTCGGTAAAACTCGTGCCAGC"):
        assert "タブで区切ってください" in read(wrong)


def test_names_used_more_than_once():
    """同じ名前のプライマーは、見出しの続きか番号を付けて見分ける。組は、書かれたままの名前で決める。名前も配列も同じものは、1本にまとめる"""
    def read(*primers):
        out, = node("read", ["".join(f">{head}\n{seq}\n" for head, seq in primers)])
        return [x["id"] for x in out["primers"]], [(g["label"], [x["label"] for x in g["pairs"]]) for g in out["groups"]], out["notes"]
    a, b, c = "ACGTACGTAC", "ACGTACGTAG", "ACGTACGTAT"
    assert read(("12S Mi F", a), ("12S Mi R", b), ("LCO COI F", c)) == (["12S Mi F", "12S Mi R", "LCO"], [("Mi", ["Mi"]), ("COI", [])], [])
    assert read(("U1 A F", a), ("R1 A R", b), ("U1 B F", a), ("R3 B R", c)) == (["U1 A F", "R1", "U1 B F", "R3"], [("A", ["A"]), ("B", ["B"])], [])       # 1本を2つの組で使う
    ids, groups, notes = read(("Mi-F", a), ("Mi-F", b), ("Mi-R", c), ("x X F", a), ("x X F", c), ("y X R", b))
    assert ids == ["Mi-F (1)", "Mi-F (2)", "Mi-R", "x X F (1)", "x X F (2)", "y"] and notes == ["名前が同じで配列の違うプライマーに、番号を付けました (Mi-F、x X F)"]
    assert groups == [("Mi", ["Mi: Mi-F (1) × Mi-R", "Mi: Mi-F (2) × Mi-R"]), ("X", ["X: x X F (1) × y", "X: x X F (2) × y"])]
    # 見出しの続きで見分けられるなら、番号は付けない。番号を付けた名前は、書かれているほかの名前と重ならない
    d = "ACGTACGTAA"
    assert read(("Primer 3", a), ("Primer 1", b), ("Primer 2 rev", c), ("Primer 4", d)) == (["Primer 3", "Primer 1", "Primer 2 rev", "Primer 4"], [("Prime", [])], [])
    assert read(("MiFish F", a), ("MiFish  R", b)) == (["MiFish F", "MiFish R"], [], [])
    assert read(("x", a), ("x", b), ("x (1)", c), ("y", d)) == (["x (2)", "x (3)", "x (1)", "y"], [], ["名前が同じで配列の違うプライマーに、番号を付けました (x)"])
    assert read(("Mi-F", a), ("Mi-F", a.lower()), ("Mi-R", c), ("Mi-F", a)) == (["Mi-F", "Mi-R"], [("Mi", ["Mi"])], ["名前も配列も同じプライマーは、1本にまとめました (Mi-F)"])
    # 結果のどこにも、見分けられる名前で出る
    text = fasta([a + "GATTACA" * 5 + revcomp(c) + "GATTACA" * 5])
    got, = node("search", [search((a, b, c), text, min_tm=5, heads=("12S Mi F", "12S Mi F", "12S Mi R"))])
    assert {x["query_id"] for x in got["rows"]} == {"12S Mi F (1)", "12S Mi F (2)", "12S Mi R"} == {x["id"] for x in got["primers"]} and "12S Mi F (1)" in {x["F_id"] for x in got["products"]}
    assert [x["text"].split(" とのプライマーダイマー: ")[0] for x in got["primers"][2]["dimers"] if " とのプライマーダイマー: " in x["text"]]


def test_all_combinations_in_a_group():
    """同じ組の F と R は、1組ずつ探したときと同じ産物になる。アニーリング温度は、組の中で最も低い推奨温度にそろえる"""
    rng = random.Random(10)
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    F, B = [MIFISH[0], "GTCGGTAAAACTCGTGCCAGC", SAR], [MIFISH[1], SBR]
    text = fasta([rnd(60) + "".join(rng.choice(IUPAC[c]) for c in rng.choice(F)) + rnd(150) + revcomp("".join(rng.choice(IUPAC[c]) for c in rng.choice(B))) + rnd(60) for _ in range(12)])
    heads = [f"f{k} X F" for k in range(3)] + [f"r{k} X R" for k in range(2)]
    whole, = node("search", [search(F + B, text, heads=heads)])
    ta = min(x["standardTa"] for x in whole["primers"])
    assert {x["ta"] for x in whole["primers"]} == {ta} and ta < max(x["standardTa"] for x in whole["primers"]) - 1
    order = [(i, j) for i in range(3) for j in range(2)]
    parts = node("search", [search((F[i], B[j]), text, {**TAQ, "ta": ta}, heads=(heads[i], heads[3 + j])) for i, j in order])
    key = lambda v, name=None: sorted(tuple({**x, "pair": name or x["pair"]}.items()) for x in v)
    assert len(whole["products"]) >= 15 and key(whole["products"]) == key(x for (i, j), y in zip(order, parts) for x in [{**x, "pair": f"X: f{i} × r{j}"} for x in y["products"]])
    assert sorted((d["a"], d["b"]) for d in whole["dimers"]) == [(a, b) for a in range(5) for b in range(a, 5)]


def test_unusual_groups():
    rng = random.Random(14)
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    text = fasta([rnd(60) + SAR + rnd(900) + revcomp(SBR) + rnd(60) for _ in range(3)])
    alone, blank, far, further, plain = node("search", [search((SAR, MIFISH[0], SBR), text, heads=("a X F", "b X F", "c Y R")), search((SAR, "NNNNNN", SBR), text, heads=("a X F", "n X F", "c X R")),
                                                 search((SAR, SBR), text, min_tm=45, max_product=500), search((SAR, SAR[1:], SBR), text, min_tm=45, max_product=500, heads=("a X F", "b X F", "c X R")),
                                                        search((SAR, MIFISH[0], SBR), text, heads=("Primer 1", "Primer 2", "Primer 3"))])
    # F しかない組でも、その中の二量体は調べる。温度は、1本ずつの推奨値
    assert sorted((d["a"], d["b"]) for d in alone["dimers"]) == [(0, 0), (0, 1), (1, 1), (2, 2)] and not alone["products"] and all(x["ta"] == x["standardTa"] for x in alone["primers"])
    # 組の名前を書いていないなら、相手のいないものは組とみなさない (Primer は、最後の文字がたまたま r)
    assert [(d["a"], d["b"]) for d in plain["dimers"]] == [(0, 0), (1, 1), (2, 2)] and [x["id"] for x in plain["primers"]] == ["Primer 1", "Primer 2", "Primer 3"]
    # 推奨温度の求まらないプライマーがあっても、組の温度は、残りで決める
    assert not math.isfinite(blank["primers"][1]["standardTa"] or math.nan) and {x["ta"] for x in blank["primers"]} == {min(blank["primers"][k]["standardTa"] for k in (0, 2))} and len(blank["products"]) == 3
    # 長すぎる産物の注意には、組み合わせと鋳型を、別々に数えて書く
    n = 900 + len(SAR) + len(SBR)
    assert not far["products"] and far["notes"] == [f"0: Tm の最も高い F と R の部位が、3 本の鋳型で、最大の産物長 (500 bp) より長く離れています (最も短いもので {n:,} bp)。この産物は表に入っていません"]
    assert further["notes"] == [f"X: Tm の最も高い F と R の部位が、2 通りの組み合わせ、3 本の鋳型で、最大の産物長 (500 bp) より長く離れています (最も短いもので {n - 1:,} bp)。この産物は表に入っていません"]


def variants(p):
    """混合塩基を含むプライマー p に混ざっている配列"""
    return ["".join(x) for x in itertools.product(*(IUPAC[c] for c in p))]


def dimer(a, b, c):
    """プライマーどうしの二量体 -> [どちらかの 3' 末端の塩基が対合した構造だけの dG, 全体の dG (37 C、1 M NaCl), 条件 c での Tm]。
    3' 末端の塩基を使う構造の会合定数は、全体から、その塩基に対を作らせないときの値を引いて求める。混合塩基は、混ざっている配列のすべての組を1つずつ計算して平均する"""
    m, plain, own, both = default_model(), Conditions(na=1.0), a == b, (variants(a), variants(b))
    one, real = [[Duplex(x, y[::-1], m, cond) for x in both[0] for y in both[1]] for cond in (plain, c)]
    shift = sum(sum(map(c.shift, v)) / len(v) for v in both) / 2                # 塩補正は、2本の GC 含量での値の平均にする
    for d in real:
        d.S = d.E[:, 1] + d.E[:, 2] * shift
    k = lambda v, t: sum(math.exp(d.lnK(t)) for d in v) / len(one)
    inner = [(d, [x for x in d.nodes if x[0] < len(a) - 1 and x[1] > 0]) for d in one]
    inner = [Duplex(d.P, d.B, m, plain, nodes=x) for d, x in inner if x]
    dg = lambda x: -R * 310.15 * math.log(x / (2 if own else 1))
    return dg(k(one, 37) - k(inner, 37)), dg(k(one, 37)), falling_root(lambda t: math.log(k(real, t) * c.conc_eff / 2), 55., lo=-95.)


@pytest.mark.parametrize("change", [{}, dict(preset="neb_q5", mono=50, mg=2, primer=.5, dmso=5)])
def test_primer_dimers(change):
    c, rng = {**TAQ, **change}, random.Random(12)
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    P = {"ITS1 ITS F": "TCCGTAGGTGAACCTGCGG", "ITS4 ITS R": "TCCTCCGCTTATTGATATGC", "LCO COI F": "GGTCAACAAATCATAAAGATATTGG", "HCO COI R": "TAAACTTCAGGGTGACCAAAAAATCA", "Mi-F": MIFISH[0], "Mi-R": MIFISH[1],
         "short x F": "AACCGG", "long x R": rnd(45)}
    for q in range(8):                                                          # 3' 末端どうしや、3' 末端と途中が相補なもの
        a, b, k = rnd(20), rnd(24), 3 + q
        P[f"a{q} g{q} F"], P[f"b{q} g{q} R"] = a, b[:-k] + revcomp(a[-k:]) if q % 2 else b[:8] + revcomp(a[-k:]) + b[8 + k:]
    P["m1 m F"], P["m2 m F"], P["m3 m R"] = "GTGYCAGCMGCCGCGGTAA", rnd(10) + "RYN" + rnd(9), "GGACTACNVGGGTWTCTAAT"
    heads, seqs = list(P), list(P.values())
    got, = node("search", [search(seqs, fasta([rnd(200)]), c, heads=heads)])
    cond = conditions(c["preset"], na=c["mono"] / 1e3, mg=c["mg"] / 1e3, dntp=c["dntp"] / 1e3, primer=c["primer"] / 1e6, dmso=c["dmso"])
    assert len(got["dimers"]) == len(P) + 4 + 8 + 3
    levels = {}
    for x in got["dimers"]:
        a, b = seqs[x["a"]], seqs[x["b"]]
        want, ta = dimer(a, b, cond), min(got["primers"][x[k]]["ta"] for k in "ab")
        assert (x["end"], x["all"]) == pytest.approx(want[:2], abs=1e-5) and [x["tm"]] == pytest.approx([want[2]], abs=3e-3), (a, b)
        end, whole, tm, limit = (round(v, 1) for v in (*want, ta - 10))
        levels[heads[x["a"]].split()[0], heads[x["b"]].split()[0]] = x["level"]
        assert x["level"] == ("high" if end <= -9 or tm > limit else "mid" if end <= -5 or whole <= -9 else "low"), (a, b, want)
    # 書く順番を変えても、値は変わらない
    back, = node("search", [search(seqs[::-1], fasta([rnd(200)]), c, heads=heads[::-1])])
    values = lambda r: {frozenset((r["primers"][x["a"]]["id"], r["primers"][x["b"]]["id"])): (x["level"], [x["end"], x["all"], x["tm"]]) for x in r["dimers"]}
    one, two = values(got), values(back)
    assert set(one) == set(two) and all(level == two[k][0] and v == pytest.approx(two[k][1], abs=1e-6) for k, (level, v) in one.items())
    assert set(levels.values()) == {"high", "mid", "low"} and (levels["LCO", "HCO"], levels["ITS1", "ITS4"], levels["ITS1", "ITS1"]) == ("low", "mid", "high")
    # 表に書く文。同じ組の相手とのものはいつも、セルフダイマーは低くないときだけ
    notes = {h.split()[0]: x["dimers"] for h, x in zip(heads, got["primers"])}
    assert [x["text"].split(":")[0] for x in notes["ITS1"]] == ["ITS4 とのプライマーダイマー", "セルフダイマー"] and [x["level"] for x in notes["ITS1"]] == ["mid", "high"]
    assert [(x["level"], x["shape"]) for x in notes["LCO"]] == [("low", None)] and notes["LCO"][0]["text"].startswith("HCO とのプライマーダイマー: 低い (3' 末端 -3.9、全体 -6.5 kcal/mol)")
    # 構造の図。上は 5'→3'、下は相手の 3'→5' で、| の所は対合できる塩基
    shapes = [(seqs[k], x["shape"]) for k, h in enumerate(heads) for x in notes[h.split()[0]] if x["shape"]]
    assert len(shapes) >= 20
    for p, (top, mid, bottom) in shapes:
        letters = lambda s: s.strip()[3:-3].replace("-", "")
        assert letters(top) == p and top.strip()[:3] + top.strip()[-3:] == "5'--3'" and bottom.strip()[:3] + bottom.strip()[-3:] == "3'--5'" and letters(bottom)[::-1] in seqs
        at = [i for i, c in enumerate(mid) if c == "|"]
        assert at and all(any(COMP[y] in IUPAC[top[i]] for y in IUPAC[bottom[i]]) for i in at)


def test_drawings_of_dimers():
    """図にするのは、度合いを決めた構造"""
    rng = random.Random(15)
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    a = rnd(26)
    P = {"tm X F": a, "tm X R": revcomp(a[:16]) + rnd(9) + "A", "edge Y F": "ATATAAAAGTTGTACGCACC", "edge Y R": "CGGGAACGTTCATTTTTAGC", "cold Z F": "ATTATATA", "cold Z R": "TATAATAT", "warm W F": "GTGCGCCATAGCGTACCA", "warm W R": "TACGCTATGGCGTTTTTTTT"}
    got, = node("search", [search(list(P.values()), fasta([rnd(200)]), heads=list(P))])
    notes = {x["id"]: next(d for d in x["dimers"] if "とのプライマーダイマー: " in d["text"]) for x in got["primers"]}
    paired = lambda x: [i for i, c in enumerate(x["shape"][1]) if c == "|"]
    ends = lambda x: (len(x["shape"][0].rstrip()) - 4, x["shape"][2].index("3'-") + 3)                                                                        # 上と下の 3' 末端の塩基の位置
    # Tm で「高い」になったら、最も安定な、5' 側の 16 塩基対
    x = notes["tm X F"]
    assert x["level"] == "high" and "|" * 16 in x["shape"][1] and not set(ends(x)) & set(paired(x)), x
    # 3' 末端の値で決まったら、丸めるとちょうど境目の値になるときも、3' 末端が対合したもの
    x = notes["edge Y F"]
    assert x["level"] == "mid" and "3' 末端 -5.0、" in x["text"] and set(ends(x)) & set(paired(x)), x
    # 推奨温度か、二量体の Tm が 0 C より低いときは、dG だけで決める
    for x in node("search", [search((p, SAR), fasta([SAR])) for p in ("TATCGGAT", "CTTGCAA", "TTTACTGTAA")]):
        assert 0 < x["primers"][0]["ta"] < 10 and x["primers"][0]["ta"] - 10 < x["dimers"][0]["tm"] < 0 and x["dimers"][0]["level"] == "low" and not x["primers"][0]["notes"], x
    assert got["primers"][4]["ta"] < 0 and notes["cold Z F"]["level"] == "low" and [d["level"] for x in got["primers"][4:6] for d in x["dimers"]] == ["low", "low"]


def test_dimers_of_many_variants():
    """どちらのプライマーに混合塩基がいくつあっても、混ざっている配列のすべての組の平均になる"""
    for p, q in (("ACRYGTSAAGCNGTTGCAT", "ATGWACKTGCMACBGT"), ("GCDTAHCGVATTGCAGA", "TCNGCABTRCGATAGC"), ("TTGCANNNTGCAAGT", "ACTTGCGRATGCAAC"), ("ACCNNNGGTACR", "ACCNNNGGTACR")):
        a, b = variants(p), variants(q)
        _, _, _, mix, *rest = node("raw", [raw_setup(), raw_primer(p), raw_primer(q), ["dimer", [0, 1]]] + [raw_primer(x) for x in a + b] + [["dimer", [2 + i, 2 + len(a) + j]] for i in range(len(a)) for j in range(len(b))])
        each = rest[len(a) + len(b):]
        rt, mean = R * 310.15, lambda k: sum(math.exp(-x[k] / (R * 310.15)) for x in each if x[k] is not None) / len(each)                                    # None = 塩基対をまったく作れない
        assert len(each) == len(a) * len(b) >= 128 and mix[1:3] == pytest.approx([-rt * math.log(mean(1)), -rt * math.log(mean(2))], abs=1e-6), (p, q)
    # 数えきれないほど多くてもよい。NNNNNN を含む尾部は、鋳型に合う部分よりも、強いダイマーを作りやすい
    tails = ["ACACTCTTTCCCTACACGACGCTCTTCCGATCT" + "NNNNNN" + "GTCGGTAAAACTCGTGCCAGC", "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT" + "NNNNNN" + "CATAGTGGGGTATCTAATCCCAGTTTG"]
    *_, x, y, z = node("raw", [raw_setup(), *map(raw_primer, tails), raw_primer("N" * 80), raw_primer("ACGTTGCAAC" + "BDHVN" * 14), ["dimer", [0, 1]], ["dimer", [2, 3]], ["dimer", [3, 3]]])
    assert x[1:3] == pytest.approx([-15.24, -17.19], abs=.01) and all(math.isfinite(v) for v in y + z)


def test_primers_in_a_large_group():
    """相手の多い組では、強いものから5本までを書き、残りはまとめる"""
    rng = random.Random(13)
    rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
    a = rnd(20)
    P = [a] + [rnd(14) + revcomp(a[-7:]) for _ in range(8)] + ["ACACACACACACACACACAC", "CACACACACACACACACACA"]
    got, = node("search", [search(P, fasta([rnd(200)]), heads=["a G F"] + [f"b{k} G R" for k in range(10)])])
    text = [x["text"] for x in got["primers"][0]["dimers"]]
    assert [x.split("とのプライマーダイマー")[1][:2] for x in text[:5]] == [": "] * 5 or all("とのプライマーダイマー: " in x for x in text[:5])
    assert text[5] == "ほかの 3 本とのプライマーダイマーも、中程度以上です" and text[6].startswith("残りの 2 本とのプライマーダイマー: どれも低い (最も強いもので 3' 末端 "), text
    ends = [float(x.split("3' 末端 ")[1].split("、")[0]) for x in text[:5] if ": 高い" in x], [float(x.split("3' 末端 ")[1].split("、")[0]) for x in text[:5] if ": 中程度" in x]
    assert all(v == sorted(v) for v in ends)
