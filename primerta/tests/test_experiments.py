"""実験計画と解析 (experiments/) と、実験で求めた値を使う部分のテスト。実行: python -m pytest tests"""
import csv
import glob
import json
import os
import subprocess
import sys

import numpy as np
import pytest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path[:0] = [ROOT, os.path.join(ROOT, "experiments")]
import analyze   # noqa: E402
import design_oligos   # noqa: E402
import make_plates   # noqa: E402
import simulate_design   # noqa: E402
from assay import COMMON, CONC, CQ_MAX, CQ_MIN, EXTRA, PRIMERS, Assay, buffer, build, default_g50, load_cov, options, proofreading   # noqa: E402
from primerta.cli import main   # noqa: E402
from primerta.energy import Model, default_model   # noqa: E402
from primerta.pcr import RULES, interactions, shown, simplest   # noqa: E402
from primerta.scan import revcomp   # noqa: E402

SAR, SBR = "CGCCTGTTTATCAAAAACAT", "CCGGTCTGAACTCAGATCACGT"
pytestmark = pytest.mark.skipif(PRIMERS != {"16Sar": SAR, "16Sbr": SBR}, reason="assay.py の PRIMERS が、テストで使う例 (16Sar と 16Sbr) から書き換えられている")
TAQ = "takara_taq"


def says(f, *a):
    """f が止まるときのメッセージ"""
    with pytest.raises(SystemExit) as e:
        f(*a)
    return str(e.value)


def test_analyze_output_can_be_piped(tmp_path):
    """画面に出す文の文字コードを、ふつうの print と同じにする (Windows で UTF-8 に変えると、PowerShell で | や > を使ったときに文字化けする)"""
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONIOENCODING", "PYTHONUTF8")}
    f = lambda *a: subprocess.run([sys.executable, *a], capture_output=True, env=env, cwd=tmp_path)
    word = f("-c", "import sys; sys.stdout.reconfigure(errors='replace'); print('数値は架空のものです')").stdout.strip()
    r = f(analyze.__file__, "simulate", "out")
    assert r.returncode == 0, r.stderr
    assert word and word in r.stdout


# ---------------------------------------------------------------------- 相互作用の項
def count(a, b):
    """整列 a (プライマー) / b (鋳型) と同じ欠陥が、配列だけから数えられること"""
    d = Assay(a.replace("-", ""), b.replace("-", ""), default_model(), buffer(TAQ)).d
    return interactions(len(d.P), simplest(d.P, d.B, shown(d, d.best(50.0), 50.0)[0].pairs))


def test_interactions_names():
    assert count(SAR, SAR) == {}
    assert count("CGCCTGTTTA-TCAAAAACAT", "CGCCTGTTAACTCAAAAACAT") == {"level:mm": 1, "level:gap": 1, "gapmm:1": 1}
    assert count("CGCCTGTTT-ATCAAAAACAT", "CGCCTGTTCCATCAAAAACAT") == {"level:mm": 1, "level:gap": 1}      # 隣り合う欠陥は1つのループ
    assert count(SAR, "CGCCT-GGTATCAAAAACAT") == {"level:mm": 1, "level:gap": 1}                      # 欠陥の少ない整列で数える
    assert count(SAR, "CGCCTGTTTATCAAAAAGAT") == {"level:mm": 1, "end:3": 1}
    assert count(SAR, "CGACTGTTTACCAAAAACAT") == {"level:mm": 2, "end:3": 1}
    assert count(SAR, "CGCCTGATTACCAAAAACAT") == {"level:mm": 2, "mmmm:3": 1}


def test_coupling_shifts_dG_and_has_right_derivative():
    b = "CGCCTGTTAACTCAAAAACAT"
    val = {"gapmm:1": 1.0, "level:gap": 0.2, "end:2": 0.4}
    f = lambda v, b=b: Assay(SAR, b, default_model(), buffer(TAQ), inter=v).coupling
    assert f({})(45.0) == pytest.approx(0.0, abs=1e-9)
    assert 0.9 < f(val)(45.0) <= 1.2 + 1e-9                                 # らせんの中央の欠陥では、ほぼそのまま足される
    e = f(val).expected(45.0)
    for k in ("gapmm:1", "level:gap", "level:mm"):
        up, dn = (f({**val, k: val.get(k, 0.0) + h})(45.0) for h in (1e-3, -1e-3))
        assert (up - dn) / 2e-3 == pytest.approx(e[k], abs=1e-3)
    # 末端の弱い欠陥は、外側がほどけて「ない」状態をとれるので、足した分より小さくしか効かない
    assert f({"end:2": 3.0}, "CTCCTGTTTATCAAAAACAT")(45.0) < 2.0


# ---------------------------------------------------------------------- 溶液の条件
def test_buffer_conditions_and_unknown_reagent():
    a = type("A", (), dict(primer=0.5, mg=2.5, mono=None, dntp=None, dmso=3.0))
    kw, text = options(a)
    c = buffer(TAQ, **kw)
    assert (c.primer, c.mg, c.dmso) == pytest.approx((0.5e-6, 2.5e-3, 3.0)) and text == " --primer 0.5 --mg 2.5 --dmso 3"
    assert c.na == buffer(TAQ).na and buffer("1M", **kw).na == 1.0
    assert "--buffer KOD_One は登録がありません。一覧: takara_taq" in says(buffer, "KOD_One")


def test_proofreading_enzyme_repairs_the_3prime_end():
    s = "CGCCTGTTTATCAAAAAGAT"                         # 3' 末端から3塩基目のミスマッチ
    loss = lambda p: Assay(SAR, s, default_model(), buffer("toyobo_kod_one"), proofreading=p).terms(45.0)[1]
    assert proofreading("toyobo_kod_one") and not proofreading(TAQ)
    assert loss(False) > 1.5 and loss(True) < 0.1
    assert default_g50("toyobo_kod_one") == RULES["priming"]["G50_proofreading"] != default_g50(TAQ)


# ---------------------------------------------------------------------- 鋳型の設計
def test_oligos_are_consistent():
    book = analyze.oligos()
    assert len(book) == 98 and len({r["template_5to3"] for r in book.values()}) == 98
    for r in book.values():
        site, P = r["site_aligned_same_sense"].replace("-", ""), PRIMERS[r["primer"]]
        assert r["primer_aligned"].replace("-", "") == P and r["template_5to3"] == build(site)
        t = r["template_5to3"]
        assert len(t) == 80 and t.startswith(COMMON["R"]) and t.endswith(COMMON["tail"]) and revcomp(site) in t
        assert float(r["template_fold_loss_50C"]) <= design_oligos.FOLD_MAX
        if r["tube"] == "1":
            assert site == P


def test_long_sites_leave_no_spacer():
    size = lambda n: len(build("A" * n))
    assert size(20) == size(28) == 80
    assert size(29) == 81 and size(33) == 85


def test_design_stops_early_with_a_clear_message():
    check = design_oligos.check
    check(PRIMERS)
    mifish = {"F": "GTCGGTAAAACTCGTGCCAGC", "R": "CATAGTGGGGTATCTAATCCCAGTTTG"}
    m = says(check, mifish)                             # 例の共通配列は、MiFish-U-F の結合部位と折りたたむ
    assert "F の結合部位と折りたたみます" in m and "--new-common" in m and "COMMON" in m
    assert "混合塩基" in says(check, {"F": "GGWACWGGWTGAACWGTWTAYCCYCC", "R": SBR})
    assert "2本" in says(check, {"F": SAR})


def scan_table(path, rows, P=SAR):
    """primerta scan の出力のうち、設計に使う列だけの表。rows = [(種, 順方向プライマー P の部位, 産物の長さ, 不明な塩基の数)]"""
    aln = lambda p, s: (f"5'-{p}-3'", "3'-" + "".join({"A": "T", "C": "G", "G": "C", "T": "A"}[c] for c in s) + "-5'")
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["template", "product", "F_aln_primer", "F_aln_target", "F_delay_cycles", "F_ambiguous", "R_aln_primer", "R_aln_target", "R_delay_cycles", "R_ambiguous"])
        w.writerows([n, size, *aln(P, s), 1.0, amb, *aln(SBR, SBR), 0.0, 0] for n, s, size, amb in rows)
    return str(path)


def test_most_common_real_sites_are_measured_first(tmp_path):
    one, two, near, weak = "CGCCTGTTTACCAAAAACAT", "CGACTGTTTACCAAAAACAT", "TGCCTGTTTATCAAAAACAT", "CGACTGTTTCGCAAAAACTA"
    rows = [(one, 5), (two, 4), (weak, 4), (near, 3), ("CGCCTGTTTATCAAAAACAA", 9), (SAR, 6)]
    v = [(f"s{q}_{k}", s, 600, int(s.endswith("CAA"))) for q, (s, n) in enumerate(rows) for k in range(n)] + [("other", two, 5000, 0)]
    f = scan_table(tmp_path / "scan.tsv", v)
    v, n = design_oligos.haplotypes("16Sar", f, "430-950")
    comma = tmp_path / "scan.csv"                       # -o の名前を .csv にした scan の結果
    comma.write_text(open(f, encoding="utf-8").read().replace("\t", ","), encoding="utf-8-sig")
    assert design_oligos.haplotypes("16Sar", str(comma), "430-950") == (v, n)
    assert [(x[1], x[2]) for x in v] == [(one, 5), (two, 4), (weak, 4), (near, 3)] and n == 16       # 不明な塩基のある9種は数えない
    real = [design_oligos.Site("16Sar", a, s, design_oligos.REAL, note, c) for a, s, c, note in v]
    used = set()
    got = design_oligos.common_sites(real, used, {k: 1 if k == design_oligos.ONE else 2 for k, *_ in design_oligos.QUOTA})
    assert [(s.seq, s.kind) for s in got] == [(one, design_oligos.ONE), (two, design_oligos.REAL), (near, design_oligos.REAL)]
    assert used == {weak}                               # 弱すぎて測れない部位は飛ばす
    assert "--product 100-200" in says(design_oligos.haplotypes, "16Sar", f, "100-200")
    assert "別のプライマーの結果" in says(design_oligos.haplotypes, "16Sar", scan_table(tmp_path / "x.tsv", [("s", SBR, 600, 0)], SBR), "430-950")


def test_sites_that_no_temperature_can_measure_are_skipped():
    why = lambda s: design_oligos.Site("16Sar", SAR, s, design_oligos.REAL).unusable()
    assert why("CGCCTGTTTACCAAAAACAT") is None
    assert why("CGACTGTTTCGCAAAAACTA") == "結合が弱すぎる"
    assert "40 C でも" in why("CGACTGTTTAACAAAAACAT")      # 結合は足りるが、勾配の下限の温度でも、増幅が遅れすぎて測れない
    long = lambda P, site: design_oligos.Site("16Sar", P, site, design_oligos.REAL).unusable()
    P = "CATAGTGGGGTATCTAATCCCAGTTTG"                     # 27 塩基。プレートで注文できるのは 80 塩基まで
    assert long(P, P[:9] + "A" + P[9:]) != "鋳型が 80 塩基を超える" == long(P, P[:9] + "AA" + P[9:])


# ---------------------------------------------------------------------- 注文とプレート
def table(folder, name):
    with open(os.path.join(analyze.HERE, folder, name), encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def test_orders_and_plates_agree_with_the_oligo_list():
    book, common = analyze.oligos(), {r["name"]: r["sequence_5to3"] for r in table("", "oligos_common.csv")}
    perfect = {r["primer"]: n for n, r in book.items() if r["tube"] == "1"}
    seq = {**common, **{n: r["template_5to3"] for n, r in book.items()}}
    ordered = {}
    for step in (1, 2, 3):
        rows = [r for kind in ("tubes", "plate") if (step, kind) not in ((1, "plate"), (3, "tubes")) for r in table("order", f"step{step}_{kind}.csv")]
        assert all(r["sequence_5to3"] == seq[r["name"]] for r in rows)
        ordered[step] = {r["name"] for r in rows}
        need = {n for n, r in book.items() if r["step"] == str(step)}
        melt, qpcr = ([table("plates", os.path.basename(f)) for f in sorted(glob.glob(os.path.join(analyze.HERE, "plates", f"step{step}_{k}_*.csv")))] for k in ("melt", "qpcr"))
        for plates in (melt, qpcr):
            assert need <= {r["name"] for p in plates for r in p}
            assert all(len({r["well"] for r in p}) == len(p) and len({r["plate"] for r in p}) == 1 for p in plates)
            assert all([r["well"] for r in p] == sorted((r["well"] for r in p), key=lambda w: (w[0], int(w[1:]))) for p in plates)     # 装置の書き出しと同じ順
        tail = {r["name"] for p in qpcr for r in p if r["primer"] == "tail"}
        assert {n + "_tail" for n in need} <= tail                          # 鋳型の量をすべて測る
        for p in qpcr:
            primers = {r["primer"] for r in p} - {"tail"}
            for n in primers:
                assert {perfect[n], perfect[n] + "_1/10", perfect[n] + "_1/100", "NTC"} <= {r["name"] for r in p}
                assert len({float(r["Ta"]) for r in p if r["primer"] == n}) == 8
                assert all(book[r["name"]]["primer"] == n for r in p if r["name"] in book)
    assert set(common) - {"16Sbr_TxR", "16Sbr"} <= ordered[1] and {"16Sbr_TxR", "16Sbr"} <= ordered[2]
    assert all(r["精製"].startswith("逆相カラム(ウルトラオリゴ)" if int(r["length"]) == 80 else ("HPLC", "逆相カラム(定額オリゴ)")) for r in table("order", "step1_tubes.csv"))


def test_make_plates_chooses_the_range_from_the_templates(tmp_path, monkeypatch, capsys):
    """遅れの出る温度が大きく違う鋳型を渡すと、プレートごとに温度の範囲が変わる。前の設計のファイルは残らない"""
    book = analyze.oligos()
    v = sorted((r for r in book.values() if r["primer"] == "16Sbr" and r["tube"] != "1"), key=lambda r: float(r["pred_dCq_55C"]))
    use = [n for n, r in book.items() if r["tube"] == "1" or n in ("T05", "T08")] + [r["name"] for r in v[:4] + v[-8:]]
    analyze.write(str(tmp_path / "oligos.csv"), [{**book[n], "step": min(int(book[n]["step"]), 2)} for n in use])
    analyze.write(str(tmp_path / "oligos_common.csv"), table("", "oligos_common.csv"))
    for d in ("order", "plates"):
        (tmp_path / d).mkdir()
        (tmp_path / d / "step2_old_9.csv").write_text("well,name,Ta,plate,copies,primer\n")
    monkeypatch.setattr(make_plates, "HERE", str(tmp_path))
    make_plates.main(["--buffer", TAQ, "--primer", "0.4", "--g50", "-8.2"])
    out = capsys.readouterr().out
    n = sum(book[x]["tube"] != "1" for x in use)
    assert n < 48 and f"step2_plate.csv は {n} 本ですが" in out and f"足りない {48 - n} 本" in out and "本実験 118,310" in out          # プレートの注文は 48 本から
    assert "G50 -8.20" in out and not glob.glob(str(tmp_path / "*" / "step2_old_9.csv"))
    ta = {}
    for f in glob.glob(str(tmp_path / "plates" / "step2_qpcr_16S*.csv")):
        rows = analyze.read(f)
        t = sorted({float(r["Ta"]) for r in rows})
        ta[os.path.basename(f)] = t
        assert t[-1] - t[0] == pytest.approx(16.0, abs=0.11)
        cond, m = buffer(TAQ, 0.4e-6), default_model()
        own = Assay(SBR, SBR, m, cond)
        for n in {r["name"] for r in rows if r["name"] in book and book[r["name"]]["tube"] != "1" and r["primer"] == "16Sbr"}:
            x = Assay(SBR, book[n]["site_aligned_same_sense"].replace("-", ""), m, cond)
            d = [x.loss(u, -8.2) - own.loss(u, -8.2) for u in t]
            assert any(CQ_MIN <= y < CQ_MAX for y in d), n                 # どの鋳型にも、遅れを測れる行がある
    low, high = ta["step2_qpcr_16Sbr_1.csv"], ta["step2_qpcr_16Sbr_2.csv"]
    assert low[0] < high[0]
    # 測定値を書き込んだ配置表や、装置のデータが plates/ にあれば、消さずに止まる (Excel が cp932 や UTF-16 で保存していても)
    f = tmp_path / "plates" / "step1_qpcr_1.csv"
    plain, raw = f.read_text(encoding="utf-8-sig").splitlines(), tmp_path / "plates" / "step1_melt_1_raw.csv"
    for col, code, sep in (("Cq,メモ", "cp932", ","), ("Ct,メモ", "utf-8-sig", ","), ("Cq (mean),メモ", "utf-16", "\t")):
        f.write_bytes("\n".join(x + ("," + (col if q == 0 else "20.1,") if x else "") for q, x in enumerate(plain)).replace(",", sep).encode(code))
        before = f.read_bytes()
        assert "step1_qpcr_1.csv" in says(make_plates.main, ["--buffer", TAQ]) and f.read_bytes() == before
    f.rename(tmp_path / "qpcr1.csv")
    raw.write_text("Temperature,A1\n20,1000\n")
    assert "step1_melt_1_raw.csv" in says(make_plates.main, ["--buffer", TAQ]) and raw.exists()
    raw.rename(tmp_path / "raw.csv")
    make_plates.main(["--buffer", TAQ])
    assert f.exists()


def test_plates_are_not_made_from_the_design_of_other_primers(tmp_path, monkeypatch):
    """PRIMERS を書き換えたあと、設計し直さないまま注文用の一覧を作ると、前のプライマーの一覧ができてしまう"""
    for n in ("oligos.csv", "oligos_common.csv"):
        analyze.write(str(tmp_path / n), table("", n))
    old = tmp_path / "order" / "step1_tubes.csv"
    old.parent.mkdir()
    old.write_text("前の一覧", encoding="utf-8")
    monkeypatch.setattr(make_plates, "HERE", str(tmp_path))
    for new in ({"16Sar": "GTCGGTAAAACTCGTGCCAGC", "16Sbr": SBR}, {"F": SAR, "R": SBR}, {"16Sbr": SBR, "16Sar": SAR}):
        monkeypatch.setattr(make_plates, "PRIMERS", new)
        assert "design_oligos.py" in says(make_plates.main, ["--buffer", TAQ]) and old.read_text(encoding="utf-8") == "前の一覧"


def test_prices():
    row = make_plates.order_row
    assert [make_plates.yen(row("x", "A" * n)) for n in (20, 30, 80)] == [990, 990, 4500]
    assert make_plates.yen(row("x", "A" * 80), True) == 1760
    assert make_plates.yen(row("x", SAR, "Texas Red")) == 27900 and make_plates.yen(row("x", "A" * 30, "", "BHQ-1")) == 22100


# ---------------------------------------------------------------------- 表の読み込み
def test_read_accepts_common_file_formats(tmp_path):
    want = [{"name": "T01", "Ta": "42.5", "Cq": "18.25"}, {"name": "T02", "Ta": "42.5", "Cq": ""}]
    rows = lambda sep, dot=".": ["name,Ta,Cq".replace(",", sep)] + [sep.join(r.values()).replace(".", dot) for r in want]
    f = tmp_path / "x.txt"
    for text, code in (("\n".join(rows(",")), "utf-8"), ("\n".join(rows(",")), "utf-8-sig"), ("\r\n".join(rows("\t")), "utf-16"), ("\n".join(rows("\t")), "utf-16-le"),
                       ("\n".join(rows(";", ",")), "utf-8"), ("\n".join(["装置,試験機", "", "Name,実験1", *rows(","), ",,", ""]), "cp932")):
        f.write_bytes(text.encode(code))
        assert analyze.read(str(f)) == want, code
    f.write_text("a,b\n1,2\n")
    assert "見出し" in says(analyze.read, str(f))
    f.write_text("name,Ta\nT01,42\n")
    assert "Cq の列がありません" in says(analyze.read, str(f), ("name", "Ta", "Cq"))
    assert analyze.number("1,234.5") == 1234.5 and analyze.number("N/A") is analyze.number("nan") is analyze.number("") is None


# ---------------------------------------------------------------------- 融解曲線
def test_curves_give_back_the_tm(tmp_path):
    """模擬の融解曲線 (色素の温度依存と雑音つき) から、元の Tm が 0.3 C 以内で戻る。縦長の書き出しも読める"""
    T, rng = np.arange(20.0, 95.1, 0.5), np.random.default_rng(1)
    dye = 1000 * (1 - 0.004 * (T - 20))
    F = {"A1": dye * (1 - 0.85 * analyze.bound_fraction(T, 58.3, -130.0)), "B2": dye * (1 - 0.7 * analyze.bound_fraction(T, 41.0, -90.0)), "C3": dye, "D4": dye * 0.5}
    F = {k: v + rng.normal(0, 4.0, len(T)) for k, v in F.items()}
    plate = [{"well": w, "name": n, "buffer": "1M", "plate": "p", "quencher": q, "primer": "x"} for w, n, q in (("A1", "T01", "あり"), ("B2", "T02", "あり"), ("C3", "T01", "なし"), ("D4", "T03", "あり"))]
    analyze.write(str(tmp_path / "plate.csv"), plate)
    analyze.write(str(tmp_path / "wide.csv"), [{"Temperature": t, **{k: v[i] for k, v in F.items()}} for i, t in enumerate(T)])
    analyze.write(str(tmp_path / "long.csv"), [{"Well Position": k.replace("1", "01").replace("2", "02"), "Temperature": t, "Fluorescence": v[i]} for k, v in F.items() for i, t in enumerate(T)])
    wide, long = (analyze.read_curves(str(tmp_path / f))[0] for f in ("wide.csv", "long.csv"))
    assert set(wide) == set(long) == set(F) and all(np.array_equal(wide[w][0][2], long[w][0][2]) for w in F)
    out = str(tmp_path / "melt.csv")
    analyze.main(["curves", str(tmp_path / "long.csv"), str(tmp_path / "plate.csv"), "-o", out])
    r = {x["name"]: float(x["Tm"]) for x in analyze.read(out)}
    assert r["T01"] == pytest.approx(58.3, abs=0.3) and r["T02"] == pytest.approx(41.0, abs=0.5)
    assert "T03" not in r                                       # 融解の見えないウェルは使わない


def test_curves_report_bad_wells_and_hysteresis(tmp_path, capsys):
    up = np.arange(20.0, 95.1, 1.0)
    T = np.concatenate([up[::-1], up])
    f = lambda tm, lag=1.6: 1000 * (1 - 0.8 * np.concatenate([analyze.bound_fraction(up[::-1], tm - lag, -120.0), analyze.bound_fraction(up, tm, -120.0)]))
    F = {"A1": f(55.0), "A2": f(55.1), "A3": f(55.2), "A4": f(60.0), "A5": 0 * T, "A6": [""] * 100 + [5.0] * (len(T) - 100)}
    analyze.write(str(tmp_path / "raw.csv"), [{"Temperature": t, **{k: v[i] for k, v in F.items()}} for i, t in enumerate(T)])
    analyze.write(str(tmp_path / "plate.csv"), [{"well": w, "name": "T01", "buffer": "1M"} for w in ("A1", "A2", "A3", "A4", "A5", "A6", "A7")])
    out = str(tmp_path / "melt.csv")
    analyze.main(["curves", str(tmp_path / "raw.csv"), str(tmp_path / "plate.csv"), "-o", out])
    text = capsys.readouterr().out
    assert "A5 T01 (値がすべて 0)" in text and "A6 T01 (空欄が多い)" in text and "A7 T01 (データがない)" in text
    assert "平均 +1.60 C" in text and "平衡になっていません" in text
    assert "A4 T01 1M (+4.9 C)" in text and "これらを除いた標準偏差 0.10 C" in text and out in text
    assert [float(r["Tm"]) for r in analyze.read(out)] == pytest.approx([54.2, 54.3, 54.4, 59.2], abs=0.05)


# ---------------------------------------------------------------------- 融解の Tm による更新
def test_linearize_matches_numerical_derivative():
    """パラメータと相互作用の項のそれぞれについて、解析に使う微分が数値微分と一致する (符号の誤りの再発防止)"""
    book = analyze.oligos()
    IX, _ = load_cov()
    m = default_model()
    rows = [analyze.Row({"name": n, "buffer": b}, book) for n, b in (("T01", "1M"), ("T04", "1M"), ("T03", TAQ))]
    pred, A, slope = analyze.linearize(rows, m, IX, {})
    assert (slope < 0).all() or (slope > 0).all()
    th0 = np.array([m.raw["theta"][k[2:]]["gh".index(k[0])] if k[:2] != "x|" else 0.0 for k in IX])
    keys = list(IX)
    for q in range(len(rows)):
        top = np.argsort(-abs(A[q]))[:4]
        x = [IX["x|" + k] for k in EXTRA if A[q, IX["x|" + k]]]
        for j in list(top) + x[:3]:
            p = []
            for h in (0.02, -0.02):
                th = th0.copy()
                th[j] += h
                p.append(analyze.linearize(rows[q:q + 1], analyze.updated_model(m.raw, IX, th), IX, {k: th[IX["x|" + k]] for k in EXTRA})[0][0])
            assert (p[0] - p[1]) / 0.04 == pytest.approx(A[q, j], rel=0.05, abs=0.03), keys[j]


def test_melt_update_recovers_a_known_shift(tmp_path, capsys):
    """ギャップと、1塩基対はなれたミスマッチの間に +2 kcal/mol の効果がある世界の Tm を与えると、その効果が見つかる"""
    book = analyze.oligos()
    names = [n for n, r in book.items() if int(r["step"]) <= 1 or r["primer"] == "16Sar" and r["step"] == "2" and r["category"].startswith("ギャップとミスマッチ")]
    rows, m = [], default_model()
    for n in names:
        r = analyze.Row({"name": n}, book)
        rows.append({"name": n, "buffer": "1M", "Tm": round(Assay(r.primer, r.site, m, buffer("1M"), melt=True, inter={"gapmm:1": 2.0}).tm() + 0.7, 3), "sd": "0.3"})
    f = tmp_path / "melt.csv"
    analyze.write(str(f), rows + [{"name": "T01", "buffer": "1M", "Tm": "", "sd": ""}])                   # Tm のない行は飛ばす
    IX, C = load_cov()
    R = analyze.load_melt(analyze.read_all([str(f)], ("buffer", "Tm")))
    res = analyze.fit_melt(R, m, IX, C)
    got = {k: res["theta"][IX["x|" + k]] for k in EXTRA}
    assert max(got, key=lambda k: abs(got[k])) == "gapmm:1" and got["gapmm:1"] > 0.8
    analyze.save(str(tmp_path / "new"), m, IX, res)
    p = json.load(open(tmp_path / "new" / "params.json", encoding="utf8"))
    assert p["interaction"]["gapmm:1"][0] == pytest.approx(got["gapmm:1"], abs=1e-3)
    # プログラム本体で使うと、その組み合わせの Tm だけが下がる
    capsys.readouterr()
    tm = lambda t, *a: (main(["tm", SAR, t, "--json", *a]), json.loads(capsys.readouterr().out))[1]["tm"]
    new = ("--params", str(tmp_path / "new"))
    assert tm("CGCCTGTTAACTCAAAAACAT", *new) < tm("CGCCTGTTAACTCAAAAACAT") - 2.0
    assert abs(tm(SAR, *new) - tm(SAR)) < 0.7


def test_melt_errors_are_shared_and_conditions_are_used():
    book = analyze.oligos()
    rows = analyze.load_melt([{"name": n, "buffer": b, "Tm": t, "plate": "1"} for n in ("T01", "T02", "T08") for b, t in (("1M", 60), (TAQ, 50), (TAQ, 54), (TAQ, 51))], mg=3e-3)
    assert len(rows) == 6 and rows[1].obs == 51 and rows[1].cond.mg == 3e-3 and rows[1].cond.primer == CONC and rows[0].cond.na == 1.0
    assert [r.near for r in rows] == [False, False, True, True, False, False]             # T02 は5'端から3塩基目に欠陥がある
    N = analyze.noise(rows, np.full(6, -2.0))
    assert N[0, 1] == N[1, 2] == N[3, 4] == 0.0
    assert N[4, 5] == pytest.approx((analyze.SCATTER * 2.0) ** 2)                          # 文脈によるずれは2つの緩衝液で共通
    assert N[2, 3] == pytest.approx(rows[2].n_def * (analyze.SCATTER * 2.0) ** 2 + analyze.SD_NEAR ** 2)
    assert "登録がありません" in says(analyze.Row, {"name": "T01", "buffer": "nazo"}, book)


# ---------------------------------------------------------------------- qPCR
def gradient(names, G50, cond, proof=False, temps=range(42, 61, 3), plate="1"):
    """雑音のない温度勾配 qPCR の表"""
    book, m, q = analyze.oligos(), default_model(), []
    for n in names:
        r = analyze.Row({"name": n}, book)
        x, x0 = Assay(r.primer, r.site, m, cond, proofreading=proof), Assay(r.primer, r.primer, m, cond)
        q += [{"name": n, "Ta": t, "Cq": round(18 + min(x.loss(float(t), G50), x0.loss(float(t), G50) + 10), 3), "plate": plate} for t in temps]
    return q


def test_g50_option_changes_priming_only(capsys):
    r = []
    for a in ((), ("--g50", "-10.0")):
        main(["tm", SAR, "CGACTGTTTACCAAAAACAT", "--json", *a])
        r.append(json.loads(capsys.readouterr().out))
    assert r[0]["tm"] == r[1]["tm"] and r[1]["ta_max"] < r[0]["ta_max"] - 1.0


def test_qpcr_uses_real_conditions_and_proofreading():
    """別の濃度・校正酵素で測ったデータから、同じ条件を指定すれば元の G50 が戻る"""
    cond = buffer("toyobo_kod_one", 0.5e-6, mg=3e-3)
    q = gradient(("T01", "T04", "T06", "T07"), -7.0, cond, proof=True)
    fit = lambda c, p: analyze.fit_qpcr(q, default_model(), c, boot=0, proof=p)
    r = fit(cond, True)
    assert r["G50"] == pytest.approx(-7.0, abs=0.1) and np.abs(r["pred"] - r["obs"]).max() < 0.5
    assert r["start"] == RULES["priming"]["G50_proofreading"]
    assert abs(fit(buffer("toyobo_kod_one"), True)["G50"] + 7.0) > 0.3        # 条件を指定しないとずれる
    assert np.abs(fit(cond, False)["pred"] - r["obs"]).max() > 1.0            # 校正活性を無視すると、3' 側の欠陥が合わない


def test_qpcr_labels_failed_wells_and_copy_number(tmp_path, capsys):
    """増えなかったウェルの書き方によらず同じ結果になる。完全な鋳型の失敗は除き、鋳型の量のずれは tail の行で補正する"""
    names = ("T01", "T03", "T04", "T05", "T07", "T08")
    copy = dict(zip(names, (0.0, 1.0, -0.8, 0.5, 0.9, -0.6)))
    base = [{**r, "Cq": r["Cq"] + copy[r["name"]]} for r in gradient(names, -8.0, buffer(TAQ, 0.4e-6))]
    late = lambda r: r["name"] != "T01" and r["Cq"] > 27.5
    tail = [{"name": n + "_tail", "Ta": 60, "Cq": 17.0 + c, "plate": "t"} for n, c in copy.items()]
    G = []
    for label in (("",), ("N/A", "NaN", "UNDETERMINED", "no Cq")):
        rows = [{**r, "Cq": label[k % len(label)] if late(r) else r["Cq"]} for k, r in enumerate(base)] + tail
        rows += [{"name": "T01", "Ta": 45, "Cq": label[0], "plate": "1"}, {"name": "T4", "Ta": 45, "Cq": 20, "plate": "1"}, {"name": "NTC", "Ta": 45, "Cq": label[0], "plate": "1"},
                 {"name": "T03", "Ta": "", "Cq": 20, "plate": "1"}]
        r = analyze.fit_qpcr([x for x in rows if x["name"] not in ("T4", "NTC") and x["Ta"]], default_model(), buffer(TAQ, 0.4e-6), boot=0)
        G.append(r["G50"])
        assert [(x["name"], x["Ta"]) for x in r["lost"]] == [("T01", 45)]
    assert G[1] == pytest.approx(G[0], abs=1e-6) and G[0] == pytest.approx(-8.0, abs=0.1)
    assert r["shift"]["T03"] == pytest.approx(1.0) and np.abs(r["pred"] - r["obs"]).max() < 0.5
    # コマンド: 表を2つに分けても同じ。使わなかった行、判定、同じ条件を付けた使い方を表示する
    analyze.write(str(tmp_path / "q1.csv"), [x for x in rows if x["plate"] == "1"])
    analyze.write(str(tmp_path / "q2.csv"), tail)
    analyze.main(["qpcr", str(tmp_path / "q*.csv"), "--buffer", TAQ, "--primer", "0.4"])
    out = capsys.readouterr().out
    assert "使いません: T4\n" in out and "T01 (45 C、q1/1)" in out and "Ta のない 1 行" in out
    assert "判定: 較正後の誤差が目安の 2 サイクル以内です" in out and "大まかな目安" in out
    assert out.rstrip().endswith(f"--buffer {TAQ} --primer 0.4 --g50 {G[0]:.2f}")


def test_no_verdict_from_few_templates(tmp_path, capsys):
    f = str(tmp_path / "q.csv")
    analyze.write(f, gradient(("T01", "T04", "T08"), -8.0, buffer(TAQ)))
    analyze.main(["qpcr", f])
    out = capsys.readouterr().out
    assert "判定しません (5 本以上で判定)" in out and "±" not in out


def test_efficiency_from_dilutions():
    book = analyze.oligos()
    q = [{"name": n, "Ta": t, "Cq": 18 + d / np.log10(1.9) + (5 if t > 55 else 0)} for t in (45, 50, 60) for n, d in (("T01", 0), ("T01_1/10", 1), ("T01_1/100", 2))]
    assert analyze.efficiency(q, book) == pytest.approx(0.9, abs=0.01)
    assert analyze.efficiency(q[:1], book) is None and analyze.efficiency([q[0], q[4]], book) == np.inf        # 希釈なし / 同じ温度の組がない


def test_wrong_dilutions_do_not_shift_the_result(tmp_path, capsys):
    """希釈系列だけに誤りがあっても、測りたい値はずれず、異常終了もしない"""
    base, G = gradient(("T01", "T03", "T04", "T05", "T07", "T08"), -8.0, buffer(TAQ)), []
    # 正しい希釈、いちばん高い温度にだけ希釈がある、入れ違い、薄めすぎ、薄め足りない、薄め忘れ
    for d1, d2, low in ((3.45, 6.9, 0), (3.45, 6.9, 58), (6.9, 3.45, 0), (6.9, 13.8, 0), (2.4, 4.8, 0), (0, 0, 0)):
        dil = [{**r, "name": r["name"] + x, "Cq": r["Cq"] + d} for r in base if r["name"] == "T01" and r["Ta"] > low for x, d in (("_1/10", d1), ("_1/100", d2))]
        G.append(analyze.fit_qpcr(base + dil, default_model(), buffer(TAQ), boot=0)["G50"])
    assert max(G) - min(G) < 0.05 and G[0] == pytest.approx(-8.0, abs=0.2)
    analyze.write(str(tmp_path / "q.csv"), base + dil)
    analyze.main(["qpcr", str(tmp_path / "q.csv"), "--buffer", TAQ])
    assert "増幅効率を求められません" in (out := capsys.readouterr().out) and "95 % とみなして" in out


def test_simulated_pilot_plate_gives_back_g50():
    """予備実験の配置表に模擬の Cq を書き込み (雑音、鋳型の量のばらつき、希釈系列つき)、元の G50 が戻る"""
    book, m = analyze.oligos(), default_model()
    names = [n for n, r in book.items() if r["step"] == "1"]
    q = analyze.simulated_qpcr(analyze.layout(1), dict.fromkeys(names, 0.0), m, {}, np.random.default_rng(3), -9.2, TAQ)
    assert {r["name"] for r in q} >= {n + "_tail" for n in names} and any(r["Cq"] == "Undetermined" for r in q)
    r = analyze.fit_qpcr(q, m, buffer(TAQ), boot=0)
    assert r["G50"] == pytest.approx(-9.2, abs=0.2) and r["eff"] == pytest.approx(0.96, abs=0.04) and len(set(r["names"])) == 7


def test_sample_data_follow_the_reagent_of_the_plates(tmp_path, monkeypatch, capsys):
    """見本のデータは、配置表と同じ試薬で作る。鋳型の一覧と合わない配置表は使わない"""
    book, sample = analyze.oligos(), str(tmp_path / "sample")
    (tmp_path / "plates").mkdir()
    analyze.write(str(tmp_path / "oligos.csv"), [book["T01"], book["T08"]])
    monkeypatch.setattr(analyze, "HERE", str(tmp_path))
    analyze.write(str(tmp_path / "plates" / "step1_melt_1.csv"), [{"well": "A1", "name": "T01", "buffer": "neb_q5", "quencher": "あり"}])
    assert "make_plates.py" in says(analyze.main, ["simulate", sample])
    wells = [{"well": f"{'AB'[q]}{c}", "name": n, "buffer": b, "quencher": "あり", "plate": "1"} for q, n in enumerate(("T01", "T08")) for c, b in ((1, "1M"), (2, "neb_q5"))]
    analyze.write(str(tmp_path / "plates" / "step1_melt_1.csv"), wells)
    analyze.write(str(tmp_path / "plates" / "step1_qpcr_1.csv"), [{"well": f"{w}1", "name": n, "Ta": 50, "plate": "1"} for w, n in (("A", "T01"), ("B", "T08"))])
    analyze.main(["simulate", sample])
    assert "試薬 neb_q5" in capsys.readouterr().out
    analyze.main(["curves", sample + "/curves.csv", str(tmp_path / "plates" / "step1_melt_1.csv"), "-o", str(tmp_path / "tm.csv")])
    got, want = ({(r["name"], r["buffer"]): float(r["Tm"]) for r in analyze.read(f)} for f in (str(tmp_path / "tm.csv"), sample + "/melt.csv"))
    assert len(got) == 4 and all(got[k] == pytest.approx(want[k], abs=1.0) for k in got)


def test_expected_improvement_uses_unmeasured_sites():
    used = {r["site_aligned_same_sense"].replace("-", "") for r in analyze.oligos().values()}
    S = simulate_design.sites(None, "430-950", TAQ)
    assert len(S) == 60 and not used & {s[2] for s in S} and all(s[3] >= 2 for s in S)
    x = simulate_design.predict(Model(default_model().raw), -8.0, S[:2], TAQ)
    y = simulate_design.predict(default_model(), -8.0, S[:2], TAQ, [{"level:gap": 1.0}] * 2)
    assert (y < x - 0.5).all()                          # 結合が弱まれば、Tm も遅れの出る温度も下がる
