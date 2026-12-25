"""コマンドの入出力。 python -m pytest tests -q"""
import argparse
import csv
import ctypes
import gzip
import io
import json
import os
import random
import re
import signal
import subprocess
import sys
import time
from collections import Counter

import pytest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)
from primerta import cli   # noqa: E402
from primerta.cli import OUT, check, main, make_evaluator, read_pairs, too_hot   # noqa: E402
from primerta.energy import default_model   # noqa: E402
from primerta.pcr import Evaluator, conditions, presets   # noqa: E402
from primerta.scan import revcomp   # noqa: E402

SAR = "CGCCTGTTTATCAAAAACAT"
SBR = "CCGGTCTGAACTCAGATCACGT"


def run(capsys, *a):
    main([str(x) for x in a])
    return capsys.readouterr().out


def table(path):
    return list(csv.DictReader(io.StringIO(path.read_text(encoding="utf-8-sig")), delimiter="\t"))


def background(seed):
    rng = random.Random(seed)
    return lambda n: "".join(rng.choice("ACGT") for _ in range(n))


def fails(*a):
    """エラーで終わるはずのコマンド -> メッセージ"""
    with pytest.raises(SystemExit) as e:
        main([str(x) for x in a])
    assert e.value.code not in (0, None)
    return str(e.value.code)


def evaluator(**kw):
    return Evaluator(default_model(), conditions(), preset=presets()["takara_taq"], **kw)


# ---------------------------------------------------------------- tm
def test_tm(capsys, tmp_path):
    out = run(capsys, "tm", SAR, "CGCCTGTTTATCACAAAACAT", "--buffer", "neb_q5", "--dmso", "3")
    assert "ギャップ1塩基" in out and "推奨アニーリング" in out and "?" in out
    j = json.loads(run(capsys, "tm", SAR, "ATGTTTTTGATAAACAGGCG", "--json"))
    assert j["n_mismatch"] == 0 and j["level"] == "高い"
    assert "結合の dG" in run(capsys, "tm", SAR, background(1)(200) + SAR + background(2)(200))
    run(capsys, "tm", SAR, SAR, "-o", tmp_path / "x.txt")
    assert "Tm" in (tmp_path / "x.txt").read_text(encoding="utf-8-sig")


def test_warns_when_the_temperature_is_too_high(capsys, tmp_path):
    kapa = lambda *a: run(capsys, "tm", SAR, "--buffer", "kapa_hifi_hs_readymix", *a)       # 65 C と決まっているが、SAR は 61.2 C から遅れる
    assert "65.0 C ですが" in kapa() and "60.2 C に下げました" in kapa() and "高すぎます" not in kapa()
    assert "65.0 C はこのプライマーには高すぎます" in kapa("--ta", "65") and "61.0 C はこのプライマーにとって上限に近い温度" in kapa("--ta", "61")
    assert "注意" not in run(capsys, "tm", SBR, "--buffer", "neb_q5")
    assert "高すぎます" in run(capsys, "tm", SAR, SAR, "--ta", "65") and "高すぎます" not in run(capsys, "tm", SAR, SAR, "--ta", "50")
    assert "このプライマーの混合塩基のうち、弱い配列には高すぎます" in run(capsys, "tm", "GACTACHVGGGTATCTAATCC", "--ta", "55")
    f = tmp_path / "in.csv"
    f.write_text(f"primer,target\n{SAR},{SAR}\n{SBR},{SBR}\n")
    log = run(capsys, "batch", f, "--ta", "62", "-o", tmp_path / "o.tsv")
    assert "高すぎるプライマー" in log and "上限に近い" not in log and SAR in log and SBR not in log
    log = run(capsys, "batch", f, "--ta", "61", "-o", tmp_path / "o.tsv", "--buffer", "kapa_hifi_hs_readymix")
    assert "上限に近いプライマー" in log and "高すぎる" not in log and SAR in log and SBR not in log
    log = run(capsys, "batch", f, "-o", tmp_path / "o.tsv", "--buffer", "kapa_hifi_hs_readymix")
    assert f"{SAR} 65.0 -> 60.2 C" in log and SBR not in log and [(x["Ta"], x["Ta_rec"], x["level"]) for x in table(tmp_path / "o.tsv")] == [("60.2", "60.2", "high"), ("65.0", "65.0", "high")]
    f.write_text(f">a\n{SAR}\n")
    assert "高すぎます" in run(capsys, "scan", f, "-f", SAR, "-o", tmp_path / "o.tsv", "--ta", "62")
    log = run(capsys, "scan", f, "-f", SBR, "-r", SAR, "-o", tmp_path / "o.tsv", "--buffer", "kapa_hifi_hs_readymix")
    assert "R は、完全に合う鋳型でも 61.2 C より高いと" in log and "評価したアニーリング温度 60.2 C" in log and "高すぎます" not in log
    e = evaluator()
    p = e.primer(SAR)
    t = e.perfect_ta_max(p)
    assert too_hot(e, p, t - 1.1) is None and too_hot(e, p, t - 0.9) == t


@pytest.mark.parametrize("a", ["ACGTXX", "ACG", SAR + " --buffer nothing", SAR + " --mg -1", SAR + " --ta 500", SAR + " --ta nan", SAR + " --g50 7.4",
                               SAR + " --mono 0 --mg 0", SAR + " --params no_such_folder", SAR + " --json"])
def test_rejects_bad_values(a):
    fails("tm", *a.split())


def test_messages_are_in_japanese(capsys):
    fails("tm", SAR, "--ta", "50C")
    assert "引数を読み取れません" in capsys.readouterr().err
    assert "鋳型の配列がありません" in fails("tm", SAR, "")
    assert "N に替えると" in fails("tm", "GGICTGTTTATCAAAAACAT") and "イノシン" not in fails("tm", "MiFish-U-F")
    assert "1 以上" in fails("scan", "x.fa", "-f", SAR, "--max-product", "0")
    fasta = os.path.join(ROOT, "examples", "targets.fa")
    assert all("ファイルの名前です" in fails("tm", *a) for a in ((SAR, fasta), (fasta,)))
    a = argparse.Namespace(**dict.fromkeys(("mono", "mg", "dntp", "primer", "dmso", "formamide", "shift", "g50", "ta")), threads=100)
    check(a)
    assert a.threads == 61                                              # これより多いと、Windows では動かない


def test_warns_about_wrong_units(capsys):
    for k, v, word in (("primer", 200, "大きい"), ("primer", 2e-7, "小さい"), ("mono", 0.05, "小さい"), ("ta", 5, "小さい")):
        main(["tm", SAR, f"--{k}", str(v)])
        err = capsys.readouterr().err
        assert f"--{k}" in err and word in err
    main(["tm", SAR, "--dmso", "0", "--dntp", "0.8"])
    assert capsys.readouterr().err == ""


def test_notes_of_tm(capsys):
    assert "プライマー自身の構造が安定" in run(capsys, "tm", "GCGAATTCGCGAATTCGC") and "プライマー自身の構造が安定" not in run(capsys, "tm", SBR)
    assert "反対の向き" in run(capsys, "tm", SBR, revcomp(SBR), "--strand", "same") and "注意" not in run(capsys, "tm", SBR, SBR, "--strand", "same")
    assert "3'->5' の向きに書かれている" in run(capsys, "tm", SBR, revcomp(SBR)[::-1])
    assert "端の 3 塩基には、向かい合う塩基がありません" in run(capsys, "tm", SBR, SBR[:-3])
    wide = run(capsys, "tm", SAR, "CGCCTGTTTGACTGACATCAAAAACAT")            # 間に偶然合う塩基があると、短いギャップ2つに分かれる
    assert "ギャップが合わせて 7 塩基あります" in wide and "この値は使わないでください" in wide


def test_reads_full_width_letters(capsys):
    wide = lambda s: "".join(chr(ord(c) + 0xFEE0) for c in s)
    assert run(capsys, "tm", wide(SAR), wide(SAR[:9]) + "\u3000" + wide("-." + SAR[9:])) == run(capsys, "tm", SAR, SAR)
    assert "プライマーに U があります" in run(capsys, "tm", wide(SAR.replace("T", "U")))
    assert "使えない文字があります: …" in fails("tm", "GTCGG…CAGC")                      # 途中を省いた配列を、つながった配列として読まない


def test_tells_how_to_install_numpy():
    """numpy がないときは、英語のエラーではなく、入れ方を表示する"""
    code = "import runpy, sys; sys.modules['numpy'] = None; runpy.run_module('primerta', run_name='__main__')"
    r = subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, env={**os.environ, "PYTHONIOENCODING": "utf-8"})
    assert r.returncode == 1 and "pip install numpy" in r.stderr.decode("utf-8") and "Traceback" not in r.stderr.decode("utf-8")


def test_one_thread_for_each_process():
    """行列の計算のスレッドを、numpy を読み込む前に1つに決めていること (決めないと、プロセスどうしが待ち合って数倍遅くなる)"""
    code = """import os, runpy, sys
sys.modules["numpy"] = None
try:
    runpy.run_module("primerta", run_name="__main__")
except SystemExit:
    print(os.environ.get("OMP_NUM_THREADS"), os.environ.get("OPENBLAS_NUM_THREADS"))"""
    env = {k: v for k, v in os.environ.items() if not k.endswith("_NUM_THREADS")}
    assert subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, env=env).stdout.split() == [b"1", b"1"]


@pytest.mark.parametrize("k,v,name,want", [("mono", 100, "na", .1), ("mg", 4, "mg", 4e-3), ("dntp", 2, "dntp", 2e-3), ("primer", 1, "primer", 1e-6), ("dmso", 5, "dmso", 5),
                                           ("formamide", 5, "formamide", 5), ("shift", 3, "extra_shift", 3), ("g50", -9, None, -9)])
def test_every_option_reaches_the_calculation(k, v, name, want):
    a = argparse.Namespace(**{**dict.fromkeys(("mono", "mg", "dntp", "primer", "dmso", "formamide", "shift", "g50", "ta", "params")), "buffer": "takara_taq", "tailed": False, k: v})
    e, d = make_evaluator(a), evaluator()
    got, default = (getattr(x.cond, name) if name else x.G50 for x in (e, d))
    assert got == pytest.approx(want) and got != default


def test_tm_explains_what_the_numbers_leave_out(capsys):
    low, end = run(capsys, "tm", SAR, "CGACTGTTTACCAAAAACAT"), run(capsys, "tm", SAR, SAR[:-1] + "G")
    assert "目的外の産物" in low and "目的外の産物" not in end                    # 推奨温度が 40 C より低いとき
    assert "勧めではなく" in low and "勧めではなく" not in end                    # 遅れ始める温度も 45 C より低いとき
    short = run(capsys, "tm", "CAGGCCCTTC", "CAGGCCCTTC")
    assert "目的外の産物" in short and "勧めではなく" not in short               # 完全に合う鋳型でも低いのは、プライマーが短いため
    assert "温度を下げても残ります" in end and "温度を下げても残ります" not in low     # 3'側の欠陥による遅れがあるとき


def test_tm_without_a_template(capsys):
    out, e = run(capsys, "tm", SAR), evaluator()
    p = e.primer(SAR)
    for name, v in (("Ta_rec", e.standard_ta([p])), ("Ta_max", e.perfect_ta_max(p))):
        assert re.search(rf"\({name}\) +{v:.1f} C", out)
    assert "最も弱い配列の値" in run(capsys, "tm", "GACTACHVGGGTATCTAATCC") and "最も弱い配列" not in out


def test_tm_explains_a_low_bound_fraction(capsys):
    """遅れがないのに結合する割合が 50 % 未満のときだけ、説明を付ける"""
    show = lambda ta: run(capsys, "tm", SAR, SAR, "--ta", str(ta))
    assert ["低くても遅れるとは限りません" in show(t) for t in (45, 55.4, 62)] == [False, True, False]


def test_long_primers_may_include_a_tail(capsys, tmp_path):
    """アダプターごと入力すると、推奨温度が高くなりすぎる"""
    tail, f, t = "ACACTCTTTCCCTACACGAC", tmp_path / "in.csv", tmp_path / "t.fa"
    f.write_text(f"primer,target\n{SAR},{SAR}\n{tail + SAR},{SAR}\n")
    t.write_text(f">a\n{SAR}\n")
    o = tmp_path / "o.tsv"
    for a in (["tm", tail + SAR], ["scan", t, "-f", tail + SAR, "-o", o]):
        assert "40 塩基あります。アダプターなどの尾部" in run(capsys, *a)
    assert "長いプライマーがあります (3 行目)。アダプターなどの尾部" in run(capsys, "batch", f, "-o", o)
    assert "--tailed を付けて" not in run(capsys, "tm", SAR) and "尾部が付くプライマーとして計算します" in run(capsys, "tm", SAR, "--tailed")
    assert "尾部は除いて" in fails("tm", "ACGT" * 21) and "尾部は除いて" not in fails("tm", "ACGT")


def test_tailed_primers(capsys, tmp_path):
    """尾部つきのプライマーは、2サイクル目から尾部ごと産物に付くので、高い温度でも遅れにくい"""
    f = tmp_path / "in.fa"
    f.write_text(f">a\n{background(1)(50) + SAR + background(2)(80) + revcomp(SBR) + background(3)(50)}\n")
    a, b = (json.loads(run(capsys, "tm", SAR, SAR, "--json", "--ta", "60", *x)) for x in ([], ["--tailed"]))
    assert (a["level"], b["level"]) == ("低い", "中間") and a["tm"] == b["tm"] and b["ta_max"] > a["ta_max"]
    for x, want in (([], "low"), (["--tailed"], "mid")):
        run(capsys, "scan", f, "-f", SAR, "-r", SBR, "--threads", "1", "--ta", "60", "-o", tmp_path / "o.tsv", *x)
        assert table(tmp_path / "o.tsv")[0]["level_pair"] == want


# ---------------------------------------------------------------- batch
def test_tm_searches_long_templates(capsys):
    t = background(9)(20) + SAR + background(10)(20)
    assert "鋳型 60 塩基の中の最良の場所 21-40 (+鎖)" in run(capsys, "tm", SAR, t) and "鋳型 60 塩基の中の最良の場所 21-40 (-鎖)" in run(capsys, "tm", SAR, revcomp(t))


def test_batch(capsys, tmp_path):
    f, o = tmp_path / "in.tsv", tmp_path / "out.tsv"
    bg = background(3)
    rows = [("a", SAR, SAR), ("b", SAR, "CGCCTG-TTACCAAAAACAT"), ("長い鋳型", SAR, bg(150) + "CGACTGTTTACCAAAAACAT" + bg(150)), ("site", SAR, "CGACTGTTTACCAAAAACAT"),
            ("逆向き", SBR, revcomp(SBR)), ("鋳型なし", SAR), ("イノシン", "CGICTGTTTATCAAAAACAT", SAR), ("a2", SAR, SAR)]
    f.write_text("name\tprimer\ttarget\tnote\n" + "\n".join("\t".join(r) for r in rows) + "\n", encoding="utf8")
    out = run(capsys, "batch", f, "-o", o)
    r = table(o)
    assert [x["level"] for x in r] == ["high", "high", "mid", "mid", "low", "NA", "NA", "high"]
    assert float(r[1]["Tm"]) < float(r[0]["Tm"]) - 5 and (r[1]["gap"], r[1]["mismatch"]) == ("1", "1")
    assert float(r[2]["Tm"]) == pytest.approx(float(r[3]["Tm"]), abs=1.5)                    # 長い鋳型は、中から探す
    assert [bool(x["error"]) for x in r] == [False] * 5 + [True, True, False] and all(x["note"] == "" for x in r)
    e = evaluator()
    lo, hi = (e.standard_ta([e.primer(s)]) for s in (SAR, SBR))
    assert "7, 8 行目" in out and "6 行目: 反対の向き" in out and f"{lo:.1f} - {hi:.1f}" in out and "鋳型の配列が短く" not in out
    assert {k: v for k, v in r[0].items() if k != "name"} == {k: v for k, v in r[7].items() if k != "name"}
    r = table(o) if run(capsys, "batch", f, "-o", o, "--strand", "auto") else []
    assert r[4]["level"] == "high"
    f.write_text(f"primer\ttarget\n{SAR}\t{SAR}\n{SAR}\t{SAR[:-2]}\n{SAR}\t{SAR[5:]}\n", encoding="utf8")
    assert "注意: 3, 4 行目: 鋳型の配列が短く" in run(capsys, "batch", f, "-o", o) and [x["missing"] for x in table(o)] == ["0", "2", "5"]
    f.write_text(f"a {SAR} {SAR}\n", encoding="utf8")
    assert "タブかコンマ" in fails("batch", f, "-o", o)


def test_batch_of_templates_in_the_wrong_direction(capsys, tmp_path):
    """鋳型は全長あるので、短いという注意は出さない。行番号は20行まで"""
    f, bg = tmp_path / "in.csv", background(6)
    f.write_text("primer,target\n" + "".join(f"{p},{revcomp(p)}\n" for p in (bg(20) for _ in range(25))))
    out = run(capsys, "batch", f, "-o", tmp_path / "o.tsv")
    assert "20, 21 行目、ほか 5 行: 反対の向き" in out and "鋳型の配列が短く" not in out
    rows = table(tmp_path / "o.tsv")
    assert any(int(r["missing"]) for r in rows)
    p, t = next((r["primer"], r["target"]) for r in rows if int(r["missing"]))
    one = run(capsys, "tm", p, t, "--strand", "same")
    assert "反対の向き" in one and "鋳型の配列が短く" not in one


def test_batch_columns(capsys, tmp_path):
    f, o, site = tmp_path / "in.csv", tmp_path / "o.tsv", "CGACTGTTTACCAAAAACAC"
    f.write_text(f"primer,target\n{SAR},{site}\n")
    run(capsys, "batch", f, "-o", o, "--ta", "50")
    (r,), e = table(o), evaluator(ta=50.0)
    h = e.site(e.primer(SAR), site)
    for k, v in dict(Tm=h.tm, Tm_sd=h.tm_sd, Tm_perfect=h.tm_perfect, dTm=h.tm - h.tm_perfect, dTm_sd=h.dtm_sd, Ta_rec=h.ta_rec, Ta_max=h.ta_max, Ta=50, dG_Ta=h.dG, bound=h.bound,
                     delay_cycles=h.delay, delay_3end=h.delay_ext, site_fold=h.site_fold, mismatch=h.n_mismatch, gap=h.n_gap, defect_from_3end=h.from3, missing=h.missing).items():
        assert float(r[k]) == pytest.approx(v, abs=0.051, rel=1e-3), k
    assert h.delay_ext > 0.5 and h.ta_rec < h.ta_max - 1 and [r["aln_primer"], r["aln_match"], r["aln_target"]] == h.alignment.split("\n")


def test_batch_of_a_previous_result(capsys, tmp_path):
    """前の結果の列は除き、利用者が自分で入れた同じ名前の列は残して知らせる"""
    f, o, o2 = tmp_path / "in.csv", tmp_path / "o.tsv", tmp_path / "o2.tsv"
    f.write_text(f"name,primer,target,memo\na,{SAR},{SAR},x\n")
    run(capsys, "batch", f, "-o", o, "--ta", "50")
    log, want = run(capsys, "batch", o, "-o", o2, "--ta", "50"), o.read_bytes()
    assert o2.read_bytes() == want and "前の計算結果の列は除きました" in log and "同じ名前の列" not in log
    f.write_text(f"name,primer,target,Tm\na,{SAR},{SAR},58\n")
    log = run(capsys, "batch", f, "-o", o)
    assert "同じ名前の列があります (Tm)" in log and "前の計算結果" not in log
    x = [r.split("\t") for r in o.read_text(encoding="utf-8-sig").splitlines()]
    assert x[0][3:5] == ["Tm", "Tm"] and x[1][3] == "58" and 54 < float(x[1][4]) < 56


def test_batch_in_parallel_keeps_the_order(capsys, tmp_path):
    f, rng = tmp_path / "in.tsv", random.Random(4)
    sites = ["".join(c if rng.random() > 0.1 else rng.choice("ACGT") for c in SAR) for _ in range(120)]
    f.write_text("primer,target\n" + "".join(f"{SAR},{s}\n" for s in sites), encoding="utf8")
    run(capsys, "batch", f, "-o", tmp_path / "1.tsv", "--threads", "1")
    run(capsys, "batch", f, "-o", tmp_path / "2.tsv", "--threads", "2")
    a, b = table(tmp_path / "1.tsv"), table(tmp_path / "2.tsv")
    assert a == b and [x["target"] for x in a] == sites


def test_scan_in_parallel_keeps_the_order(capsys, tmp_path, monkeypatch):
    f, bg = tmp_path / "t.fa", background(7)
    f.write_text("".join(f">t{k}\n{bg(k * 7 % 5 * 300)}{SAR[:20 - k % 4]}{bg(50)}\n" for k in range(40)), encoding="utf8")
    run(capsys, "scan", f, "-f", SAR, "-o", tmp_path / "1.tsv", "--threads", "1")
    monkeypatch.setattr(cli, "bundles", lambda jobs, *_: ([(*x, None)] for x in jobs))                # 1本ずつ、別のプロセスに渡す
    run(capsys, "scan", f, "-f", SAR, "-o", tmp_path / "2.tsv", "--threads", "2")
    a, b = table(tmp_path / "1.tsv"), table(tmp_path / "2.tsv")
    assert a == b and [x["template"] for x in a] == [f"t{k}" for k in range(40)]


@pytest.mark.parametrize("seconds, n, sizes", [(0.2, 1, [23, 14]), (9.0, 2, [19, 18])])
def test_scan_uses_more_processes_when_it_takes_longer_than_expected(capsys, tmp_path, monkeypatch, seconds, n, sizes):
    """少しの鋳型は1プロセスで計算し始め、1つ目のまとまりに時間がかかったら、残りをプロセスの数に分け直して、並列に計算する"""
    f, bg, used, real = tmp_path / "t.fa", background(8), [], cli.run

    def spy(work, parts, a, *more):
        parts = list(parts)
        used.append((a.threads, [len(x) for x in parts]))
        return real(work, parts, a, *more)

    f.write_text("".join(f">t{k}\n{bg(k * 7 % 5 * 40)}{SAR[:20 - k % 4]}{bg(50)}\n" for k in range(60)), encoding="utf8")
    run(capsys, "scan", f, "-f", SAR, "-o", tmp_path / "1.tsv", "--threads", "1")
    monkeypatch.setattr(cli.time, "perf_counter", iter((0.0, seconds)).__next__)
    monkeypatch.setattr(cli, "run", spy)
    run(capsys, "scan", f, "-f", SAR, "-o", tmp_path / "2.tsv", "--threads", "2")
    a, b = table(tmp_path / "1.tsv"), table(tmp_path / "2.tsv")
    assert a == b and [x["template"] for x in a] == [f"t{k}" for k in range(60)] and used == [(n, sizes)]


@pytest.mark.parametrize("n, text", [(3, "GPU は使いませんでした"), (400, "候補の場所は GPU で探しました: 試験用の GPU")])
def test_scan_says_whether_it_used_the_gpu(capsys, tmp_path, monkeypatch, n, text):
    f, bg, asked = tmp_path / "t.fa", background(8), []

    class Gpu:
        name = "試験用の GPU"

        def many(self, scanners, texts, top, margin):
            asked.extend(texts)
            return [s.many(texts, top, margin) for s in scanners]

    monkeypatch.setattr(pytest.importorskip("primerta.gpu"), "Gpu", Gpu)
    f.write_text("".join(f">t{k}\n{bg(20)}{SAR}{bg(20)}\n" for k in range(n)), encoding="utf8")
    run(capsys, "scan", f, "-f", SAR, "-o", tmp_path / "1.tsv", "--threads", "1")
    log = run(capsys, "scan", f, "-f", SAR, "-o", tmp_path / "2.tsv", "--threads", "1", "--gpu")
    assert text in log and len(asked) == (n if n > 3 else 0) and table(tmp_path / "1.tsv") == table(tmp_path / "2.tsv")


@pytest.mark.parametrize("threads", [1, 2])
def test_changed_arguments_are_used(tmp_path, monkeypatch, threads):
    """Python から、同じ引数を書き換えて2回呼んでも、前の条件の値が残らない"""
    f, real = tmp_path / "t.fa", cli.cmd_scan
    f.write_text(f">t\n{SAR}\n", encoding="utf8")

    def twice(a):
        for a.ta in (50.0, 60.0):
            real(a)

    monkeypatch.setattr(cli, "cmd_scan", twice)
    main(["scan", str(f), "-f", SAR, "-o", str(tmp_path / "x.tsv"), "--threads", str(threads)])
    assert table(tmp_path / "x.tsv")[0]["F_Ta"] == "60.0"


def test_no_process_is_left_when_the_parent_is_killed():
    """親だけが強制終了されても (PowerShell の | Select-Object -First 3 など)、計算用のプロセスが残らない"""
    code = """if True:
        import argparse, os, time
        from concurrent.futures import ProcessPoolExecutor
        from primerta import cli
        a = argparse.Namespace(buffer="takara_taq", tailed=False, **dict.fromkeys(("params", "ta", "g50", "mono", "mg", "dntp", "primer", "dmso", "formamide", "shift")))
        pool = ProcessPoolExecutor(1, initializer=cli._child, initargs=(a,))
        print(pool.submit(os.getpid).result(), flush=True)
        time.sleep(99)"""

    def alive(pid):
        if os.name == "nt":
            k = ctypes.windll.kernel32
            h = k.OpenProcess(0x100000, False, pid)
            return bool(h) and k.WaitForSingleObject(h, 0) != 0
        try:
            os.kill(pid, 0)
        except ProcessLookupError:
            return False
        return True

    parent = subprocess.Popen([sys.executable, "-c", code], cwd=ROOT, stdout=subprocess.PIPE, text=True)
    pid = int(parent.stdout.readline())
    assert alive(pid)
    parent.kill()
    parent.wait()                                       # communicate() だと、残ったプロセスが出力を開いたままなので、返ってこないことがある
    parent.stdout.close()
    end = time.time() + 20
    while alive(pid) and time.time() < end:
        time.sleep(0.05)
    left = alive(pid)
    if left:
        os.kill(pid, signal.SIGTERM)
    assert not left


def test_reads_the_alignment_table(capsys):
    path = os.path.join(ROOT, "examples", "tmtest.tsv")
    _, rows, _, ip, it = read_pairs(path)
    assert ip == 1 and it == 9 and rows[0][1] in (SAR, SBR)
    assert len(run(capsys, "batch", path).strip().splitlines()) == len(rows) + 1


@pytest.mark.parametrize("code", ["utf-8", "utf-8-sig", "utf-16", "cp932"])
def test_reads_common_encodings(tmp_path, code):
    f = tmp_path / "in.csv"
    for end in ("\r\n", "\r"):
        f.write_bytes(f"名前,プライマー,鋳型{end}サンマ,{SAR},{SAR}{end}".encode(code))
        head, rows, lines, ip, it = read_pairs(str(f))
        assert (head[0], rows[0][0], rows[0][ip], rows[0][it], lines) == ("名前", "サンマ", SAR, SAR, [2])


def test_reads_difficult_tables(tmp_path):
    f, long = tmp_path / "in.tsv", background(3)(200_000)
    f.write_text(f'name\tprimer\ttarget\n"5 prime\t{SAR}\t{long}\nb\t{SAR}\t{SAR}\n"3 prime\t{SAR}\t{SAR}\n')      # 閉じていない引用符と、長い欄
    _, rows, lines, _, it = read_pairs(str(f))
    assert [r[0] for r in rows] == ['"5 prime', "b", '"3 prime'] and rows[0][it] == long and lines == [2, 3, 4]
    f.write_text(f'name,primer,target\n"a, ""b""\nc",{SAR},{SAR}\n')                                                    # 正しく閉じた引用符 (改行とコンマ入り)
    assert read_pairs(str(f))[1] == [['a, "b"\nc', SAR, SAR]]
    f.write_text(f'name,primer,target\n"a,{SAR},{SAR}\nb,{SAR},{SAR}\nc,{SAR},{SAR}\n')
    assert "引用符" in fails("batch", f)
    f.write_bytes(b"PK\x03\x04\x14\x00\x06\x00")                                                                        # Excel のブックは zip
    assert "Excel のブックは読めません" in fails("batch", f)


def test_reads_the_column_that_holds_the_sequences(tmp_path):
    """primer が名前で primer_seq が配列の表。どちらも配列でなければ、読んだ列を知らせる"""
    f = tmp_path / "in.csv"
    for head, want in ((("primer", "primer_seq", "target", "target_seq"), ("primer_seq", "target_seq")), (("primer_seq", "primer", "template", "target"), ("primer_seq", "template"))):
        text = {"primer_seq": SAR, "target_seq": SAR, "template": SAR, "primer": "16Sar", "target": "サンマ"}
        f.write_text(",".join(head) + "\n" + ",".join(text[k] for k in head) + "\n", encoding="utf8")
        h, _, _, ip, it = read_pairs(str(f))
        assert (h[ip], h[it]) == want
    f.write_text(f"primer,target,template\n{SAR},Thunnus,{SAR}\n{SAR},Thunnus thynnus,{SAR}\n")
    assert read_pairs(str(f))[4] == 2                                                  # 混合塩基の文字だけでできた種名
    f.write_text(f"primer,primer_seq,target\n{SAR},{SBR},{SAR}\n")
    assert read_pairs(str(f))[3] == 0                                                  # どちらも配列なら primer
    f.write_text("primer,target\n16Sar,サンマ\n", encoding="utf8")
    assert "primer の列をプライマー、target の列を鋳型として読みました" in fails("batch", f)


def test_missing_templates_are_errors(capsys, tmp_path):
    """NA や nan は、混合塩基の配列としても読めてしまう"""
    f, o = tmp_path / "in.csv", tmp_path / "o.tsv"
    bad = ["NA", "nan", "", "ND", "Trachurus", "Thunnus thynnus"]
    f.write_text("primer,target\n" + "".join(f"{SAR},{x}\n" for x in bad + [SAR, SAR[5:], "N" * 8 + SAR[8:]]))
    log = run(capsys, "batch", f, "-o", o)
    assert [x["level"] for x in table(o)][:7] == ["NA"] * 6 + ["high"] and all((x["error"] == "") == (q > 5) for q, x in enumerate(table(o)))
    assert "2, 3, 4, 5, 6, 7 行目" in log and "(NAN)" in table(o)[1]["error"]


def test_csv_output(capsys, tmp_path):
    """名前が .csv ならコンマ区切り (Excel でそのまま開ける)。Excel のブックの名前は断る"""
    f, c, t = tmp_path / "in.tsv", tmp_path / "o.CSV", tmp_path / "o.tsv"
    f.write_text(f"name\tprimer\ttarget\na, b\t{SAR}\t{SAR}\n")
    fa = tmp_path / "t.fa"
    fa.write_text(f">a,b\n{SAR}\n")
    for a in (["batch", f], ["scan", fa, "-f", SAR, "--threads", "1"]):
        for o in (c, t):
            run(capsys, *a, "-o", o)
        got = list(csv.DictReader(io.StringIO(c.read_text(encoding="utf-8-sig"))))
        assert got == table(t) and "\t" not in c.read_text(encoding="utf-8-sig") and len(got) == 1
        assert ".csv にしてください" in fails(*a, "-o", tmp_path / "o.xlsx")
    run(capsys, "batch", f, "-o", c)
    before = c.read_bytes()
    run(capsys, "batch", c, "-o", tmp_path / "again.csv")                                # 自分の結果も読める
    assert (tmp_path / "again.csv").read_bytes() == before and not (tmp_path / "o.xlsx").exists()


def test_unusable_table_is_an_error_and_keeps_the_previous_result(tmp_path):
    f, o = tmp_path / "in.tsv", tmp_path / "o.tsv"
    o.write_text("前の結果", encoding="utf8")
    for text, message in (("foo\tbar\tbaz\tqux\n1\t2\t3\t4\n", "見出し"), ("name\tprimer\ttarget\n", "データの行がありません"), ("", "入力が空"),
                          (f"name\tprimer\ttarget\na\t{SAR}\tMKVLIL\n", "2 行目: 使えない文字")):
        f.write_text(text, encoding="utf8")
        assert message in fails("batch", f, "-o", o)
        assert o.read_text(encoding="utf8") == "前の結果" and len(os.listdir(tmp_path)) == 2


def test_output_that_cannot_be_written(capsys, tmp_path):
    f, o = tmp_path / "in.csv", tmp_path / "o.tsv"
    f.write_text(f"primer,target\n{SAR},{SAR}\n")
    assert "フォルダーです" in fails("batch", f, "-o", tmp_path) and "フォルダーがありません" in fails("batch", f, "-o", tmp_path / "no" / "o.tsv")
    assert "同じファイル" in fails("batch", f, "-o", f)
    o.write_text("前の結果", encoding="utf8")
    os.chmod(o, 0o444)
    if not os.access(o, os.W_OK):                                       # 書けないファイルなら、計算する前に止まる
        assert "開けません" in fails("batch", f, "-o", o) and len(os.listdir(tmp_path)) == 2
    os.chmod(o, 0o644)
    if os.name == "nt":                                                 # 計算の間に、ほかのソフトが開いた: 結果は .part に残る
        with open(o, encoding="utf8"):
            assert "o.tsv.part に残してあります" in fails("batch", f, "-o", o)
        assert table(tmp_path / "o.tsv.part")[0]["level"] == "high" and o.read_text(encoding="utf8") == "前の結果"


def test_damaged_gzip(tmp_path):
    whole = gzip.compress(f">a\n{background(5)(5000)}\n".encode())
    for name, data in (("cut.fa.gz", whole[:len(whole) // 2]), ("plain.fa.gz", b">a\nACGT\n")):
        (tmp_path / name).write_bytes(data)
        assert "gzip として読めません" in fails("scan", tmp_path / name, "-f", SAR)


# ---------------------------------------------------------------- scan
def scan(capsys, tmp_path, fasta, *a):
    f, o = tmp_path / "t.fa", tmp_path / "o.tsv"
    f.write_text(fasta, encoding="utf8")
    log = run(capsys, "scan", f, "-f", SAR, "-r", SBR, "-o", o, "--threads", "1", *a)
    return {x["template"]: x for x in table(o)}, log


def test_scan(capsys, tmp_path):
    bg = background(1)
    x, mid, y = bg(700), bg(500), bg(300)
    good = x + SAR + mid + revcomp(SBR) + y
    r, log = scan(capsys, tmp_path, f">sp1 test\n{good}\n>aligned\n{good[:705]}---{good[705:]}\n>none\n{bg(900)}\n>same\n{x}{SAR}{mid}{SBR}{y}\n>long\n{x}{SAR}{mid * 11}{revcomp(SBR)}{y}\n", "--ta", "50")
    a = r["sp1"]
    assert (a["product"], a["F_start"], a["R_end"], a["level_pair"], a["note"]) == ("542", "701", "1242", "high", "")
    assert [r["aligned"][k] for k in a if k != "template"] == [a[k] for k in a if k != "template"] and "1 本は整列済み" in log
    assert [(r[k]["note"], r[k]["level_pair"], r[k]["product"]) for k in ("none", "same", "long")] == [
        ("no_site", "low", "NA"), ("not_facing", "low", "NA"), ("too_long:5542", "low", "NA")]
    assert r["none"]["F_level"] == r["none"]["R_level"] == "low"
    assert (r["long"]["F_start"], r["long"]["R_end"], r["long"]["F_level"], r["long"]["R_level"]) == ("701", str(700 + 5542), "high", "high")


def test_scan_marks_sites_cut_at_the_end_of_the_template(capsys, tmp_path):
    """部位の途中で終わる登録配列は、足りない塩基が合わない塩基に数えられるので、note で知らせる"""
    inner = background(4)(300)
    whole = SBR + inner + revcomp(SAR)
    r, log = scan(capsys, tmp_path, f">whole\n{whole}\n>f\n{whole[:-4]}\n>both\n{whole[3:-4]}\n", "--ta", "50")
    assert [r[k]["note"] for k in ("whole", "f", "both")] == ["", "partial_site:F", "partial_site:F+R"] and "が 2 本あります" in log and "除いた FASTA" in log
    assert [(r[k]["F_missing"], r[k]["R_missing"]) for k in ("whole", "f", "both")] == [("0", "0"), ("4", "0"), ("4", "3")]
    assert (r["f"]["product"], r["whole"]["product"], r["f"]["F_mismatch"]) == (str(len(whole) - 4), str(len(whole)), "4") and r["f"]["Ta_max_pair"] != "NA"
    assert "partial_site" not in scan(capsys, tmp_path, f">whole\n{whole}\n", "--ta", "50")[1]
    (tmp_path / "t.fa").write_text(f">left\n{SAR + inner}\n>right\n{inner + SAR}\n")                                              # ちょうど端にある部位は、切れていない
    run(capsys, "scan", tmp_path / "t.fa", "-f", SAR, "-o", tmp_path / "o.tsv", "--threads", "1")
    assert [(x["note"], x["F_missing"], x["F_mismatch"], x["F_Tm"]) for x in table(tmp_path / "o.tsv")] == [("", "0", "0", "54.23"), ("", "0", "0", "53.61")]
    (tmp_path / "t.fa").write_text(f">right\n{inner + SAR[:-1]}Y\n")                                                             # 端の塩基が混合塩基でも
    run(capsys, "scan", tmp_path / "t.fa", "-f", SAR, "-o", tmp_path / "o.tsv", "--threads", "1")
    assert [(x["note"], x["F_missing"], x["F_mismatch"], x["F_ambiguous"], x["F_Tm"]) for x in table(tmp_path / "o.tsv")] == [("", "0", "0", "1", "53.61")]
    # 切れ目の塩基対が弱いと、最も安定な構造では、端の塩基が離れた所と対合する (5' 側が切れた鋳型と、3' 側が切れた鋳型)
    for p, site in (("TCCGTAGGTGAACCTGCGG", lambda n: p[n:] + inner), ("CATTTTACGGAGGATACCAA", lambda n: inner + p[:-n])):
        (tmp_path / "t.fa").write_text("".join(f">{n}\n{site(n)}\n" for n in range(1, 7)))
        run(capsys, "scan", tmp_path / "t.fa", "-f", p, "-o", tmp_path / "o.tsv", "--threads", "1")
        assert [(x["note"], x["F_missing"], x["F_gap"]) for x in table(tmp_path / "o.tsv")] == [("partial_site:F", str(n), "0") for n in range(1, 7)]


def test_scan_multicopy_and_circular(capsys, tmp_path):
    bg = background(2)
    unit = bg(400) + SAR + bg(300) + revcomp(SBR) + bg(300)
    ring = bg(150) + revcomp(SBR) + bg(2000) + SAR + bg(100)
    fa = f">copies\n{unit * 8}\n>ring\n{ring}\n"
    r, _ = scan(capsys, tmp_path, fa)
    assert (r["copies"]["product"], r["copies"]["level_pair"], r["ring"]["note"]) == ("342", "high", "not_facing")
    r, _ = scan(capsys, tmp_path, fa, "--circular")
    a = r["ring"]
    assert (a["product"], a["F_start"], a["F_end"], a["R_start"], a["R_end"], a["level_pair"]) == (str(20 + 100 + 150 + 22), "2173", "2192", "151", "172", "high")
    # 環状なら、始点がどこにあっても (部位の中でも) 同じ結果になる
    cut = {q: scan(capsys, tmp_path, f">x\n{ring[q:] + ring[:q]}\n", "--circular")[0]["x"] for q in (0, 5, 160, 1000, 2180)}
    assert len({tuple(v for k, v in x.items() if not k.endswith(("_start", "_end"))) for x in cut.values()}) == 1
    for q, x in cut.items():
        assert [int(x[k]) for k in ("F_start", "F_end", "R_start", "R_end")] == [(v - 1 - q) % len(ring) + 1 for v in (2173, 2192, 151, 172)]


def test_circular_genomes_give_the_same_result_wherever_they_start(capsys, tmp_path):
    """部位に余分な塩基があって、始点が部位の端に当たる場合も"""
    bg = background(7)
    x, y, z, f, r = bg(300), bg(200), bg(300), SAR[:9] + "G" + SAR[9:], revcomp(SBR[:12] + "TA" + SBR[12:])
    ring = x + f + y + r + z
    q = [100] + [len(x) + k for k in range(-2, len(f) + 3)] + [len(x + f + y) + k for k in range(-2, len(r) + 3)]
    a, _ = scan(capsys, tmp_path, "".join(f">{k}\n{ring[k:] + ring[:k]}\n" for k in q), "--circular")
    place = lambda v, k: (int(v) - 1 + k) % len(ring) + 1
    rows = {tuple(place(v, int(k)) if c.endswith(("_start", "_end")) else v for c, v in row.items() if c != "template") for k, row in a.items()}
    assert len(a) == len(q) and len(rows) == 1 and (a["100"]["F_gap"], a["100"]["R_gap"], a["100"]["note"]) == ("1", "2", "")
    ring = x + SAR[:11] + "CCTTTC" + SAR[11:] + y + r + z                      # 計算の対象でいちばん長いギャップ (6塩基)
    a, _ = scan(capsys, tmp_path, "".join(f">{k}\n{ring[k:] + ring[:k]}\n" for k in (100, 301, 302, 303)), "--circular")
    assert {(v["product"], v["note"], v["F_Tm"], v["F_gap"]) for v in a.values()} == {(a["100"]["product"], "", a["100"]["F_Tm"], "6")}


def test_scan_chooses_the_pair_that_amplifies_best(capsys, tmp_path):
    """同じ F に組める R の部位が2つあれば、産物が長くなっても、よく結合するほうを選ぶ。差がなければ短いほう"""
    bg, fa = background(4), ""
    for name, near in (("ミスマッチが3'末端", SBR[:-1] + "C"), ("弱いが遅れはない", "CCGGTCTAAAATCAGATCACGT"), ("同じ", SBR)):
        fa += f">{name}\n{bg(200) + SAR + bg(200) + revcomp(near) + bg(200) + revcomp(SBR) + bg(200)}\n"
    r, _ = scan(capsys, tmp_path, fa)
    assert [(x["product"], x["R_mismatch"]) for x in r.values()] == [("464", "0"), ("464", "0"), ("242", "0")]


def test_scan_primers_facing_away(capsys, tmp_path):
    """5' 側が重なって、外向きに並んだプライマー (部位特異的変異の導入など)。直線なら産物はなく、環状なら1周する"""
    bg = background(8)
    f, ring = "TACTAGGTCTGATACTAAAAGCGG", None
    ring = bg(1000) + f + bg(1976)
    r = revcomp(ring[988:1012])
    (tmp_path / "t.fa").write_text(f">a\n{ring}\n")
    got = []
    for extra in ([], ["--circular"]):
        run(capsys, "scan", tmp_path / "t.fa", "-f", f, "-r", r, "-o", tmp_path / "o.tsv", "--threads", "1", *extra)
        got += [(x["note"], x["product"], x["level_pair"]) for x in table(tmp_path / "o.tsv")]
    assert got == [("not_facing", "NA", "low"), ("", "3012", "high")]


def test_scan_values(capsys, tmp_path):
    bg = background(1)
    fa = f">a\n{bg(200) + SAR[:9] + 'C' + SAR[10:] + bg(300) + SAR + bg(150) + revcomp(SBR) + bg(200)}\n"
    r, log = scan(capsys, tmp_path, fa)
    a, e = r["a"], evaluator()
    assert (a["F_start"], a["product"]) == ("521", str(20 + 150 + 22))          # よく合うほうの F の部位
    for ps in ((SAR, SBR), (SBR, SAR)):                                         # 評価する温度は、弱いほうのプライマーに合わせる
        run(capsys, "scan", tmp_path / "t.fa", "-f", ps[0], "-r", ps[1], "-o", tmp_path / "o.tsv", "--threads", "1")
        a = table(tmp_path / "o.tsv")[0]
        assert float(a["F_Ta"]) == float(a["R_Ta"]) == pytest.approx(e.standard_ta([e.primer(SAR)]), abs=0.051)
        for k in ("Ta_rec", "Ta_max"):
            assert float(a[k + "_pair"]) == min(float(a["F_" + k]), float(a["R_" + k]))
    assert "この試薬での推奨温度" in log and "この試薬での推奨温度" not in scan(capsys, tmp_path, fa, "--ta", "50")[1]
    row = next(x for x in log.splitlines() if x.strip().startswith("高い ")).split()[1:]
    assert row[0] == "100" and row[-1] == "0"                                   # 温度を変えたときの表


def test_scan_records_that_are_not_dna(capsys, tmp_path):
    good = background(1)(100) + SAR + background(2)(100) + revcomp(SBR) + background(3)(50)
    r, log = scan(capsys, tmp_path, f">a\n{good}\n>protein\nMKVLILAFPEQWMKVLILAFPEQW\n>b\n{good}\n")
    assert [(k, x["level_pair"], x["note"]) for k, x in r.items()] == [("a", "high", ""), ("protein", "NA", "not_dna"), ("b", "high", "")]
    assert "2 本の鋳型: 増幅の見込み 高い 2 " in log and "DNA の配列ではない 1" in log and "同じ名前" not in log


def test_scan_tells_when_names_are_the_same(capsys, tmp_path):
    f = tmp_path / "t.fa"
    f.write_text(f">Oncorhynchus keta\n{SAR}\n>Oncorhynchus mykiss\n{SAR}\n>Salmo salar\n{SAR}\n")
    log = run(capsys, "scan", f, "-f", SAR, "-o", tmp_path / "o.tsv", "--threads", "1")
    assert "同じ名前の配列があります" in log and "Oncorhynchus 2 本" in log and "Salmo" not in log


def test_scan_reads_names_in_common_encodings(capsys, tmp_path):
    f = tmp_path / "t.fa"
    for code in ("utf-8", "utf-16", "cp932"):
        f.write_bytes(f">サンマ x\r\n{background(1)(50) + SAR}\r\n>タラ\r\n{SAR}\r\n".encode(code))
        run(capsys, "scan", f, "-f", SAR, "-o", tmp_path / "o.tsv", "--threads", "1")
        assert [x["template"] for x in table(tmp_path / "o.tsv")] == ["サンマ", "タラ"]


@pytest.mark.parametrize("code, end", [("utf-8", "\n"), ("utf-8", "\r"), ("cp932", "\r\n"), ("utf-16", "\r\n"), ("utf-16-be", "\r\n")])
def test_fasta_is_read_in_pieces(tmp_path, code, end):
    """ファイルは少しずつ読む。文字や改行の途中で区切られても、名前と配列が変わらない"""
    bg, f = background(3), tmp_path / "t.fa"
    want, seen = [(f"{'さかな' * (5 + k % 40)}{k}", bg(1 + k * 13 % 70)) for k in range(300)], Counter()
    text = "".join(f">{n} 説明{end}" + "".join(s[q:q + 60] + "--" * 20 + end for q in range(0, len(s), 60)) for n, s in want)
    f.write_bytes((("\ufeff" if code == "utf-16-be" else "") + text).encode(code))
    assert os.path.getsize(f) > 5 * 8192 and list(cli.read_fasta(str(f), seen)) == want and seen["gap"] == seen["dna"] == 300


def test_scan_hints_at_a_reversed_primer(capsys, tmp_path):
    f = tmp_path / "t.fa"
    f.write_text(f">a\n{background(1)(100) + SAR + background(2)(100) + revcomp(SBR) + background(3)(50)}\n")
    log = run(capsys, "scan", f, "-f", SAR, "-r", revcomp(SBR), "-o", tmp_path / "o.tsv", "--threads", "1", "--circular")
    assert "逆相補の配列で入力" in log and "--circular を付けて" not in log


def test_scan_failure_keeps_the_previous_result(tmp_path):
    o, f = tmp_path / "o.tsv", tmp_path / "x.fq"
    o.write_text("前の結果", encoding="utf8")
    for path, text, message in ((tmp_path / "no_such.fa", "", "見つかりません"), (f, "@r1\nACGT\n+\nIIII\n", "FASTA ではない"), (f, ">p\nMKVLILAFPEQW\n", "DNA の配列ではない")):
        f.write_text(text)
        assert message in fails("scan", path, "-f", SAR, "-o", o)
        assert o.read_text(encoding="utf8") == "前の結果" and len(os.listdir(tmp_path)) == 2


def test_scan_with_one_primer_and_very_short_templates(capsys, tmp_path):
    f, bg = tmp_path / "t.fa", background(7)
    f.write_text(f">hit\n{bg(50) + SAR + bg(50)}\n>a\nACGTACGT\n>n\n{'N' * 40}\n>empty\n\n>polyA\n{'A' * 60}\n", encoding="utf8")
    for extra in ([], ["-r", SBR], ["-r", SBR, "--circular"]):
        run(capsys, "scan", f, "-f", SAR, "-o", tmp_path / "o.tsv", "--threads", "1", *extra)
        r = table(tmp_path / "o.tsv")
        assert [x["note"] for x in r] == ["no_site" if extra else ""] + ["no_site"] * 4 and r[0]["F_level"] == "high"


def test_scan_reads_gzip(capsys, tmp_path):
    f = tmp_path / "t.fa.gz"
    with gzip.open(f, "wt") as g:
        g.write(f">a\n{background(5)(100) + SAR + background(6)(100)}\n")
    assert "\thigh\t" in run(capsys, "scan", f, "-f", SAR, "--threads", "1")


def test_buffers(capsys):
    out = run(capsys, "buffers")
    assert "neb_q5" in out and "仮定" in out


def test_documents_match_the_program(capsys, tmp_path):
    """README の列の説明と examples/ の結果の見出しが、今のプログラムの出力と同じ"""
    head = lambda path: open(path, encoding="utf-8-sig").readline().rstrip("\n").split("\t")
    ex = lambda name: os.path.join(ROOT, "examples", name)
    run(capsys, "batch", ex("tmtest.tsv"), "-o", tmp_path / "b.tsv", "--threads", "1")
    assert (tmp_path / "b.tsv").read_bytes() == open(ex("tmtest_result.tsv"), "rb").read()
    f = tmp_path / "a.fa"
    f.write_text(f">a\n{SAR + background(5)(100) + revcomp(SBR)}\n")
    run(capsys, "scan", f, "-f", SAR, "-r", SBR, "-o", tmp_path / "s.tsv", "--threads", "1")
    assert head(tmp_path / "s.tsv") == head(ex("aquatic_16S_scan.tsv"))
    text = open(os.path.join(ROOT, "README.md"), encoding="utf-8").read().split("### 出力の主な列")[1].split("## 精度")[0]
    each, pair = ({x for r in re.findall(r"^\| (`.*?) \|", t, re.M) for x in re.findall(r"`(.*?)`", r)} for t in text.split("`scan` では"))
    assert each == set(OUT) | {"error"}
    assert pair | {f"{x}_{c}" for x in "FR" for c in OUT} == set(head(tmp_path / "s.tsv"))


def test_warns_about_rna(capsys, tmp_path):
    rna, f, o = SAR.replace("T", "U"), tmp_path / "t.tsv", tmp_path / "o.tsv"
    a, b = run(capsys, "tm", rna, SAR), run(capsys, "tm", SAR, SAR)
    note = [x for x in a.splitlines() if "プライマーに U があります" in x]
    assert len(note) == 1 and a.replace(note[0] + "\n", "") == b                              # 値は、T と書いたときと同じ
    assert "プライマーと鋳型に U があります" in run(capsys, "tm", rna, rna.lower()) and "U があり" not in b
    main(["tm", SAR, rna, "--json"])
    x = capsys.readouterr()
    assert json.loads(x.out)["tm"] > 50 and "鋳型に U があります" in x.err                     # JSON は壊さない
    f.write_text(f"name\tprimer\ttarget\na\t{SAR}\t{SAR}\nb\t{SAR}\t{rna}\nc\t{SAR}\tunknown\n", encoding="utf-8")
    assert "注意: 3 行目のプライマーか鋳型に U があります" in run(capsys, "batch", f, "-o", o)
    bg = background(3)
    f.write_text(f">x\n{(bg(60) + SAR + bg(60)).replace('T', 'U')}\n>y\n{bg(60) + SAR + bg(60)}\n", encoding="utf-8")
    log = run(capsys, "scan", f, "-f", rna, "-o", o, "--threads", "1")
    assert "プライマー F に U があります" in log and "1 本の鋳型に U がありました" in log
    assert "U があり" not in run(capsys, "scan", f, "-f", SAR, "-o", o, "--threads", "1").replace("鋳型に U がありました", "")


def test_warns_when_the_recommendation_is_meaningless(capsys, tmp_path):
    f, o, many = tmp_path / "t.tsv", tmp_path / "o.tsv", "N" * 20
    out = run(capsys, "tm", many, SAR)
    assert "0 C 未満になりました。意味のある値ではありません" in out and "混合塩基が多く" in out and "下げました" not in out
    assert "も使えません" in out and "も使えません" not in run(capsys, "tm", many, SAR, "--ta", "50")
    out = run(capsys, "tm", "CGCCNNNNNNNNNNAAACAT")
    assert "混合塩基が多く" in out and "意味のある値ではありません" not in out
    out = run(capsys, "tm", "AAAAAA")
    assert "意味のある値ではありません" in out and "混合塩基" not in out
    for p in ("TTYGAYCCNGCNGAYAAYGG", "GCHCCHGAYATRGCHTTYCC", "GTGYCAGCMGCCGCGGTAA", SAR):                # 実際に使われている縮重プライマー
        assert "混合塩基が多く" not in run(capsys, "tm", p)
    f.write_text(f"name\tprimer\ttarget\na\t{many}\t{SAR}\nb\t{SAR}\t{SAR}\n", encoding="utf-8")
    assert run(capsys, "batch", f, "-o", o).count("意味のある値ではありません") == 1
    f.write_text(f">x\n{background(4)(60) + SAR + background(5)(60)}\n", encoding="utf-8")
    assert "注意: F は、推奨アニーリング温度が 0 C 未満" in run(capsys, "scan", f, "-f", many, "-o", o, "--threads", "1")


def test_primers_too_weak_for_any_temperature(capsys, tmp_path):
    """ランダムヘキサマーのように、推奨温度が求まらない (-inf) プライマー。どこにも結合しないとして、ほかの行の計算は続ける"""
    f, o = tmp_path / "t.tsv", tmp_path / "o.tsv"
    assert "(結合なし)" in run(capsys, "tm", "NNNNNN", "ACGTAC") and "(結合なし)" not in run(capsys, "tm", "NNNNNN", "ACGTAC", "--ta", "25")
    f.write_text(f"name\tprimer\ttarget\na\t{SAR}\t{SAR}\nb\tNNNNNN\tACGTAC\nc\t{SBR}\t{SBR}\n", encoding="utf-8")
    run(capsys, "batch", f, "-o", o)
    assert [x["Tm"] == "NA" for x in table(o)] == [False, True, False]
    f.write_text(f">x\n{background(4)(60) + SAR + background(5)(60)}\n", encoding="utf-8")
    for a in ([], ["-r", SAR]):
        assert "評価したアニーリング温度 -inf C" in run(capsys, "scan", f, "-f", "NNNNNN", *a, "-o", o)
        assert [(x["note"], x["F_start"], x["F_Tm"]) for x in table(o)] == [("no_site", "1", "NA")]
