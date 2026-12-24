"""コマンドライン。使い方は `python -m primerta -h` と README.md。"""
from __future__ import annotations

import argparse
import codecs
import contextlib
import csv
import errno
import gzip
import io
import itertools
import json
import math
import os
import sys
import time
import zlib
from collections import Counter, deque
from concurrent.futures import BrokenExecutor
from dataclasses import replace

import numpy as np

from .energy import Model, default_model
from .motifs import IUPAC
from .pcr import RULES, Evaluator, Spot, conditions, level, presets
from .scan import HALF, clean, complement, revcomp

LEVEL = {"高い": "high", "中間": "mid", "低い": "low"}


# ---------------------------------------------------------------------- 引数
def condition_args(p):
    g = p.add_argument_group("溶液の条件 (指定しない項目は --buffer の値)")
    g.add_argument("--buffer", default="takara_taq", metavar="ID", help="PCR試薬 (一覧は `buffers`)。既定 takara_taq")
    g.add_argument("--mono", type=float, metavar="mM", help="1価イオン (K+ + Na+ + NH4+ + Tris/2)")
    g.add_argument("--mg", type=float, metavar="mM", help="Mg2+ の総濃度")
    g.add_argument("--dntp", type=float, metavar="mM", help="dNTP の合計 (各 0.2 mM なら 0.8)")
    g.add_argument("--primer", type=float, metavar="uM", help="プライマー1本の濃度")
    g.add_argument("--dmso", type=float, metavar="%", help="DMSO (v/v)")
    g.add_argument("--formamide", type=float, metavar="%", help="ホルムアミド (v/v)")
    g.add_argument("--shift", type=float, metavar="C", help="その他の添加剤による Tm の低下")
    g.add_argument("--ta", type=float, metavar="C", help="評価するアニーリング温度。省略時は完全に合う鋳型での推奨値")
    p.add_argument("--tailed", action="store_true", help="5' 側にアダプターなどの尾部が付くプライマー。配列は、鋳型に合う部分だけを入力する")
    g.add_argument("--params", metavar="DIR", help="自分の実験で更新したパラメータ (experiments/analyze.py melt の出力)")
    g.add_argument("--g50", type=float, metavar="kcal/mol", help="試薬の定数。1サイクルで鋳型の半分が写し取られる結合の dG (experiments/analyze.py qpcr で求める)")


def check(a):
    """単位や符号の間違いを、計算する前に見つける"""
    for k, unit, low, high in (("mono", "mM", 1, 1100), ("mg", "mM", 0.1, 20), ("dntp", "mM", 0.01, 10), ("primer", "uM", 0.01, 5), ("dmso", "%", 0.1, 20),
                               ("formamide", "%", 0.1, 50), ("ta", "C", 20, 85)):
        x = getattr(a, k)
        if x is not None and not x >= 0:
            raise ValueError(f"--{k} は 0 以上の数にしてください")
        if x and not low <= x <= high:
            print(f"注意: --{k} {x:g} は、ふつうの PCR よりかなり{'大きい' if x > high else '小さい'}値です。単位は {unit} です", file=sys.stderr)
    if a.ta is not None and not 0 < a.ta < 100:
        raise ValueError("--ta は 0 から 100 の間で指定してください (単位は C)")
    if a.g50 is not None and not -30 < a.g50 < 0:
        raise ValueError("--g50 は負の値です (例: --g50 -8.5)")
    if a.shift is not None and not abs(a.shift) < 50:
        raise ValueError("--shift は Tm の低下 (C) です")
    if getattr(a, "threads", 1) < 1 or getattr(a, "max_product", 1) < 1:
        raise ValueError("--threads と --max-product は 1 以上にしてください")
    if "threads" in a:
        a.threads = min(a.threads, 61)                      # Windows で使えるプロセスの上限


def make_evaluator(a) -> Evaluator:
    ps = presets()
    if a.buffer not in ps:
        raise ValueError(f"--buffer {a.buffer} は登録がありません。一覧: {', '.join(ps)}")
    k = lambda x, f: None if x is None else x * f
    c = conditions(a.buffer, na=k(a.mono, 1e-3), mg=k(a.mg, 1e-3), dntp=k(a.dntp, 1e-3), primer=k(a.primer, 1e-6), dmso=a.dmso,
                   formamide=a.formamide, extra_shift=a.shift)
    model, unc = default_model(), True
    if a.params:
        model, unc = Model(path=os.path.join(a.params, "params.json")), os.path.join(a.params, "posterior.npz")
    return Evaluator(model, c, a.ta, ps[a.buffer], uncertainty=unc, G50=a.g50, tailed=a.tailed)


def temperature(ev, primers):
    """評価するアニーリング温度"""
    return ev.ta if ev.ta is not None else ev.standard_ta(primers)


# ---------------------------------------------------------------------- 読み書き
def open_text(path):
    """1行ずつ読むために開く。- は標準入力。.gz も読める。UTF-8 か UTF-16"""
    if path == "-" and not hasattr(sys.stdin, "buffer"):
        return sys.stdin
    f = sys.stdin.buffer if path == "-" else (gzip.open if path.endswith(".gz") else open)(path, "rb")
    wide = f.peek(2)[:2] in (b"\xff\xfe", b"\xfe\xff")
    return io.TextIOWrapper(f, encoding="utf-16" if wide else "utf-8-sig", errors="surrogateescape")


def decode(s):
    """open_text で UTF-8 として読めなかった文字を、cp932 (日本語 Windows) として読み直す"""
    b = s.encode("utf-8", "surrogateescape")
    try:
        return b.decode("utf-8")
    except UnicodeDecodeError:
        return b.decode("cp932", errors="replace")


@contextlib.contextmanager
def output(path, source=None):
    """書き出し先。ファイルは、最後まで書けたときだけ置き換える (途中で失敗しても、前の結果は残る)。source は入力のファイル"""
    if path in (None, "-"):
        yield sys.stdout
        return
    if path.lower().endswith((".xlsx", ".xlsm", ".xls")):
        raise ValueError(f"{path}: Excel のブックでは書き出せません。名前を .csv にしてください (Excel でそのまま開けます)")
    if os.path.isdir(path) or not os.path.isdir(os.path.dirname(os.path.abspath(path))):
        raise ValueError(f"{path}: フォルダーです。ファイルの名前を指定してください" if os.path.isdir(path) else f"{path}: 出力先のフォルダーがありません")
    if os.path.exists(path):
        if source and os.path.exists(source) and os.path.samefile(source, path):
            raise ValueError(f"{path}: 入力と同じファイルには書き出せません")
        open(path, "a").close()                             # Excel などで開いたままなら、計算を始める前にここで止まる
    part = path + ".part"
    try:
        with open(part, "w", encoding="utf-8-sig", newline="") as f:
            yield f
    except BaseException:
        with contextlib.suppress(OSError):
            os.remove(part)
        raise
    try:
        os.replace(part, path)
    except PermissionError:
        raise ValueError(f"{path} をほかのソフトが開いているので、置き換えられません。結果は {part} に残してあります") from None


def table(f, path):
    """表の書き出し。ファイルの名前が .csv ならコンマ区切り (Excel でそのまま開ける)、ほかはタブ区切り"""
    return csv.writer(f, delimiter="," if (path or "").lower().endswith(".csv") else "\t", lineterminator="\n")


# ---------------------------------------------------------------------- 表示
def describe(ev):
    p, c = ev.preset, ev.cond
    x = ", ".join(f"{n} {v:g} {u}" + ("?" if k in p.get("assumed", ()) and math.isclose(v, p[k]) else "") for n, k, v, u in (
        ("1価", "mono_mM", c.mono * 1e3, "mM"), ("Mg2+", "mg_mM", c.mg * 1e3, "mM"), ("dNTP 計", "dntp_mM", c.dntp * 1e3, "mM"),
        ("プライマー", "primer_uM", c.primer * 1e6, "uM")))
    if c.dmso:
        x += f", DMSO {c.dmso:g} %"
    if c.formamide:
        x += f", ホルムアミド {c.formamide:g} %"
    return (f"溶液: {p['name']} ({x}; Na+ 換算 {c.na_equivalent * 1e3:.0f} mM)" + ("  ? = メーカーが公開していないため仮定した値" if "?" in x else "")
            + ("\n5' 側に尾部が付くプライマーとして計算します (結合の弱さによる遅れは、最初の写し取りの1回だけ)" if ev.tailed else ""))


def fmt(t, d=1):
    return f"{t:.{d}f} C" if t > 0 else "0 C 未満"


def item(name, text):
    """画面の1行。全角の文字を2桁と数えて、値の位置をそろえる"""
    return f"  {name}{' ' * (40 - len(name.encode('cp932')))}{text}"


def fmt_delay(h):
    if h.delay >= 30:
        return "30 サイクル以上 (実質的に増えない)"
    if h.delay < 0.05:
        return "0.0 サイクル"
    r = 2.0 ** h.log2_less
    d = 10 ** max(0, math.floor(math.log10(r)) - 1)     # 有効数字2桁
    return f"{h.delay:.1f} サイクル ({RULES['cycles']} サイクル後の産物の量は、遅れがない場合の 1/" + (f"{r:.1f})" if r < 10 else f"{round(r / d) * d:,})")


MEANING = {"高い": "高い", "中間": "中間 (鋳型が十分あれば増える。鋳型が少ない試料や、よく合う別の配列が混ざった試料では増えにくい)",
           "低い": "低い (鋳型が少ない試料や、よく合う別の配列が混ざった試料では増えない見込み。鋳型が多ければ、遅れが25サイクルくらいまでは増えることもある)"}


# ---------------------------------------------------------------------- tm
WRONG = {"strand": "反対の向きのほうが、ずっとよく結合します。鋳型の向きを確認してください (--strand)",
         "3to5": "鋳型が 3'->5' の向きに書かれているようです。5'->3' の向きに直してください"}


def orient(p, target, mode):
    """鋳型の向きを決める。-> (プライマーと同じ向きの配列, 説明, 別の向きのほうが 3 kcal/mol 以上よく結合するなら WRONG の鍵。なければ "")"""
    cand = {"same": target, "comp": revcomp(target), "3to5": target[::-1], "3to5comp": complement(target)}
    g = {k: min((c[0] for c in p.scanner.candidates(s, 1)), default=0.0) for k, s in cand.items()}
    if mode == "auto":
        mode = "same" if g["same"] <= g["comp"] else "comp"
    best = min(g, key=g.get)
    return (cand[mode], "プライマーと同じ向き" if mode == "same" else "プライマーが結合する鎖 (5'->3')",
            ("3to5" if best.startswith("3to5") else "strand") if g[best] < g[mode] - 3.0 else "")


def mostly_acgt(s):
    """「NA」「Thunnus」「Thunnus thynnus」なども、混合塩基の文字だけでできているので配列として読めてしまう。A、C、G、T が半分以上あるかで見分ける"""
    return 2 * sum(map(s.count, "ACGT")) >= len(s)


def evaluate(ev, p, target, strand, ta):
    """鋳型1本を計算する。プライマーより 13 塩基以上長ければ、両鎖の中から最もよく結合する場所を探す -> (Hit, 入力の説明, 向きの間違い (WRONG の鍵))"""
    if not target:
        raise ValueError("鋳型の配列がありません")
    if 2 * len(target) < len(p.seq) or len(target) <= len(p.seq) + 12 and not mostly_acgt(target):
        raise ValueError(f"鋳型が短すぎるか、塩基の配列ではないようです ({target})")
    if len(target) > len(p.seq) + 12:
        hits = ev.search(p, target, ta=ta)
        if not hits:
            raise ValueError("結合しそうな場所が見つかりません")
        h = hits[0]
        return h, f"鋳型 {len(target)} 塩基の中の最良の場所 {h.start}-{h.end} ({h.strand}鎖)", ""
    s, how, wrong = orient(p, target, strand)
    return ev.site(p, s, ta=ta), f"{how}として入力", wrong


def too_hot(ev, p, ta):
    """その温度が、完全に合う鋳型でも増幅が遅れ始める温度に近い (1 C 以内) か、超えているなら、その遅れ始める温度。そうでなければ None"""
    t = ev.perfect_ta_max(p)
    return t if ta > t - 1.0 else None


def even(p):
    """遅れ始める温度 (perfect_ta_max) が、どの鋳型についての値か"""
    return "混合塩基のうち最も弱い配列に合う鋳型では" if p.n_var > 1 else "完全に合う鋳型でも"


def hot_note(what, name, p, t, ta):
    who = name + ("の混合塩基のうち、弱い配列" if p.n_var > 1 else "")
    return f"注意: 計算では、{what}は{who}に{'は高すぎます' if ta > t else 'とって上限に近い温度です'}。{even(p)}、{fmt(t)} より高いと増幅が遅れます"


def lowered(ev, primers):
    """標準の決め方の温度が高すぎるので下げたとき、その説明。下げていなければ空の文字列"""
    rule, std, p = ev.rule_ta(primers), ev.standard_ta(primers), min(primers, key=ev.perfect_ta_max)
    name = f"{p.name} は、" if len(primers) > 1 else ""
    return (f"注意: 標準の決め方では {fmt(rule)} ですが、{name}{even(p)} {fmt(ev.perfect_ta_max(p))} より高いと増幅が遅れる計算なので、1 C の余裕をとって {fmt(std)} に下げました"
            if rule > std > 0 else "")


LONG = 35         # これより長いプライマーは、尾部ごと入力したかもしれないので知らせる


def long_note(what):
    return f"注意: {what}。アダプターなどの尾部が入っているなら、鋳型に合う部分だけを入力して --tailed を付けてください。尾部まで鋳型に合うとみなすと、推奨温度が高くなりすぎます"


def has_u(s):
    return "U" in s.translate(HALF).upper()


def rna_note(what):
    return f"注意: {what}に U があります。U は T と読み、DNA どうしの結合として計算しました。RNA の Tm やアニーリング温度としては使えません"


WIDE = 20.0       # 混合塩基の配列による Tm の幅 (C) が、これ以上なら知らせる。実際に使われている縮重プライマーでは、広くても 13 C ほど


def weak_note(ev, p, name="このプライマー"):
    """推奨温度が意味のある値にならないプライマーなら、その説明。そうでなければ空の文字列"""
    (lo, hi), out = p.perfect(), []
    if ev.standard_ta([p]) <= 0:
        out.append("推奨アニーリング温度が 0 C 未満になりました。意味のある値ではありません" + ("" if ev.ta is not None else "。その温度で評価した dG、増幅の遅れ、増幅の見込みも使えません (--ta で、実際に使う温度を指定してください)"))
    if hi - lo >= WIDE:
        out.append(f"混合塩基が多く、配列によって Tm が大きく違います" + (f" ({fmt(lo)} - {fmt(hi)})" if hi > 0 else "") + "。推奨温度は最も弱い配列に合わせた値なので、ほかの多くの配列には低すぎます")
    return f"注意: {name}は、" + "。また、".join(out) if out else ""


def cmd_tm(a):
    if a.json and a.TARGET is None:
        raise ValueError("--json は、鋳型の配列を指定したときに使えます")
    for x in (a.PRIMER, a.TARGET or ""):
        if os.path.isfile(x):
            raise ValueError(f"{x} はファイルの名前です。tm には配列そのものを書きます。FASTA を調べるには scan、表を計算するには batch を使ってください")
    ev = make_evaluator(a)
    p = ev.primer(a.PRIMER)
    lo, hi = p.perfect()
    ta, std = temperature(ev, [p]), ev.standard_ta([p])
    out = [describe(ev), "", f"プライマー 5'-{p.seq}-3' ({len(p.seq)} 塩基)" + (f"、混合塩基 {p.n_var} 種類" if p.n_var > 1 else ""),
           item("完全に合う鋳型での Tm", fmt(lo) + (f" - {fmt(hi)}" if hi - lo > 0.05 else "")),
           item("そのときの推奨アニーリング温度 (Ta_rec)", f"{fmt(std)}   ({ev.preset['vendor_rule']})"),
           item("そのとき遅れ始める温度 (Ta_max)", fmt(ev.perfect_ta_max(p)) + ("   (混合塩基のうち、最も弱い配列の値)" if p.n_var > 1 else ""))]
    note = hot_note(f"{ta:.1f} C ", "このプライマー", p, too_hot(ev, p, ta), ta) if too_hot(ev, p, ta) else lowered(ev, [p])
    warn = [weak_note(ev, p)] if weak_note(ev, p) else []
    u = [n for n, s in (("プライマー", a.PRIMER), ("鋳型", a.TARGET or "")) if has_u(s)]
    if u:
        warn.append(rna_note("と".join(u)))
    if a.json:                                              # JSON には注意の文が入らないので、別に知らせる
        print(*warn, sep="\n", end="\n" if warn else "", file=sys.stderr)
    out += ["  " + x for x in [note] + warn if x]
    if len(p.seq) > LONG:
        out.append("  " + long_note(f"プライマーが {len(p.seq)} 塩基あります"))
    hp, dm = p.self_structures()
    if max(hp, dm) > std - 10:
        out.append(f"  注意: プライマー自身の構造が安定です (ヘアピンの Tm {fmt(hp)}、二量体の Tm {fmt(dm)})。ヘアピンの影響は、ここに出る値に入っています。二量体の影響は入っていません")
    if a.TARGET is not None:
        h, how, wrong = evaluate(ev, p, clean(a.TARGET), a.strand, ta)
        if a.json:
            out = [json.dumps({k: None if isinstance(v, float) and not math.isfinite(v) else v for k, v in h.as_dict().items()}, ensure_ascii=False, indent=1)]
        else:
            out += ["", f"この鋳型 ({how})",
                    item("Tm", f"{h.tm:.1f} ± {h.tm_sd:.1f} C   (完全に合う場合との差 {h.tm - h.tm_perfect:+.1f} ± {h.dtm_sd:.1f} C)" if h.tm > 0 else "0 C 未満"),
                    item("推奨アニーリング温度 (Ta_rec)", fmt(h.ta_rec) + ("   (" + "この値は勧めではなく、この鋳型が増やしにくいという印です。" * (h.ta_max < 45 and h.ta_rec < std - 2)
                                                                               + "低い温度では目的外の産物も増えやすくなります。この計算には入っていません)" if h.ta_rec < 40 else "")),
                    item("結合の弱さで遅れ始める温度 (Ta_max)", fmt(h.ta_max)
                         + (f"   (ほかに、3'側の欠陥による遅れが {h.delay_ext:.1f} サイクルあり、温度を下げても残ります)" if h.delay_ext >= 0.5 else "")), "",
                    f"{ta:.1f} C でアニーリングしたとき",
                    item("結合の dG", f"{h.dG:.1f} kcal/mol   (平衡で鋳型の {100 * h.bound:.3g} % に結合"
                         + ("。付いたプライマーは酵素がすぐに伸ばすので、低くても遅れるとは限りません)" if h.bound < 0.5 and h.delay_bind + h.delay_cycle < 1 else ")") if math.isfinite(h.dG) else "なし (塩基対を作れない)")]
            if h.site_fold >= 0.3:
                out.append(f"    注意: 鋳型の結合部位が自分で折りたたむため、結合が {h.site_fold:.1f} kcal/mol 弱まっています (上の値に含む)")
            out.append(item("増幅の遅れ", fmt_delay(h)))
            if h.delay >= 0.5:
                out.append(f"    内訳: 鋳型への結合の弱さ {h.delay_bind:.1f}、3'側の欠陥による伸長の妨げ {h.delay_ext:.1f}、産物への結合の弱さ {h.delay_cycle:.1f}")
            out += [item("増幅の見込み", MEANING[h.level]), "", "整列 (小文字は対合しない塩基)", h.alignment]
            if h.ambiguous:
                out.append(f"注意: 鋳型の部位に、A、C、G、T 以外の塩基が {h.ambiguous} 個あります。N は合わないとみなし、R や Y は、合いうるなら合うとみなしました")
            if h.missing and not wrong:
                out.append(f"注意: 鋳型の配列が短く、プライマーの端の {h.missing} 塩基には、向かい合う塩基がありません。合わない塩基として計算しました。部位の途中で切れているなら、プライマーの全長に向かい合う範囲を入れてください")
            if h.n_gap > 6:
                out.append(f"注意: ギャップが合わせて {h.n_gap} 塩基あります。6塩基を超えるギャップは計算の対象外なので、この値は使わないでください")
            if wrong:
                out.append("注意: " + WRONG[wrong])
            if h.defects:
                out += ["", "欠陥ごとの損 (正しい塩基対だった場合との差、kcal/mol)"]
                out += [f"  {d.ddG:+6.2f}  3'末端から{d.from3:3d}塩基目  {d.kind}  {d.text}" for d in h.defects]
    with output(a.output) as f:
        f.write("\n".join(out) + "\n")


# ---------------------------------------------------------------------- 並列計算
_EV = None


def _init(a):
    global _EV
    _EV = make_evaluator(a)
    _EV.args, _EV.done = a, {}


def _child(a):
    """計算用のプロセスの用意。親だけが強制終了されても (PowerShell の | Select-Object -First 3 など)、残らないようにする"""
    from multiprocessing import parent_process
    from threading import Thread
    Thread(target=lambda: (parent_process().join(), os._exit(1)), daemon=True).start()
    _init(a)


def run(work, parts, a, ready=False):
    """work(まとまり) -> 結果のリスト を a.threads 個のプロセスで計算し、結果を入力の順に1つずつ返す。先に読むのは少しずつなので、大きな FASTA でも
    メモリーを使いすぎない。ready = このプロセスで計算する用意 (_init) は、もう済んでいる"""
    if a.threads <= 1:
        if not ready:
            _init(a)
        for x in parts:
            yield from work(x)
        return
    from concurrent.futures import ProcessPoolExecutor                         # 読み込みに時間がかかるので、使うときだけ
    with ProcessPoolExecutor(a.threads, initializer=_child, initargs=(a,)) as ex:
        for _ in range(a.threads):                                              # 鋳型を読んだり GPU を使い始めたりする間に、プロセスを用意しておく
            ex.submit(int)
        wait = deque()
        for x in parts:
            wait.append(ex.submit(work, x))
            if len(wait) >= 2 * a.threads:
                yield from wait.popleft().result()
        while wait:
            yield from wait.popleft().result()


# ---------------------------------------------------------------------- batch
OUT = ["Tm", "Tm_sd", "Tm_perfect", "dTm", "dTm_sd", "Ta_rec", "Ta_max", "Ta", "dG_Ta", "bound", "delay_cycles", "delay_3end", "site_fold", "level", "mismatch", "gap",
       "defect_from_3end", "ambiguous", "missing", "aln_primer", "aln_match", "aln_target"]


def columns(h):
    top, mid, bot = h.alignment.split("\n") if "\n" in h.alignment else ("", "", "")
    f = lambda x, d=2: f"{x:.{d}f}" if math.isfinite(x) else "NA"
    t = lambda x, d=1: f(x, d) if x > 0 else "NA"                              # 0 C 未満は意味のある値ではないので NA
    ok = lambda x: x if h.tm > 0 else math.nan
    return [t(h.tm, 2), f(ok(h.tm_sd)), f(h.tm_perfect), f(ok(h.tm - h.tm_perfect)), f(ok(h.dtm_sd)), t(h.ta_rec), t(h.ta_max), f(h.ta, 1),
            f(h.dG), f"{h.bound:.4g}", f(h.delay, 1), f(h.delay_ext, 1), f(h.site_fold), LEVEL[h.level], h.n_mismatch, h.n_gap, h.from3, h.ambiguous, h.missing, top, mid, bot]


NAMES = {"primer": ("primer", "primer_seq", "primer_sequence", "プライマー", "プライマー配列"),
         "target": ("target", "template", "target_seq", "template_seq", "target_sequence", "template_sequence", "aligned_target", "鋳型", "鋳型配列", "標的", "標的配列", "テンプレート")}


def read_pairs(path):
    """-> (見出し, 行のリスト, 各行のファイル中の行番号, プライマーの列, 鋳型の列)。見出しに primer と target があればそれを使う。なければ列の数で判断する。
    primer (名前) と primer_seq (配列) のように両方ある表では、配列の入っている行が多い列を使う"""
    with open_text(path) as f:
        text = decode(f.read())
    if text.startswith("PK\x03\x04"):
        raise ValueError(f"{path}: Excel のブックは読めません。CSV か TSV で保存してから指定してください")
    tab, rows = "\t" if "\t" in text else ",", []
    csv.field_size_limit(2**31 - 1)                      # 長い鋳型も1つの欄に書ける
    for quoting in (csv.QUOTE_MINIMAL, csv.QUOTE_NONE):
        r = csv.reader(io.StringIO(text), delimiter=tab, quoting=quoting)
        rows = [(r.line_num, x) for x in r if any(c.strip() for c in x)]
        n = max((len(x) for _, x in rows), default=0)    # 最後の空欄が落ちている行は、列をそろえる
        joined = [k for k, x in rows if any(s.count(tab) >= n - 1 for c in x if "\n" in c for s in c.split("\n"))]
        if not joined:
            break
        if tab == ",":                                   # 閉じていない引用符のせいで、続く行が1つの欄に入ってしまった。TSV なら、引用符をただの文字として読み直す
            raise ValueError(f"{joined[0]} 行目までの間に、閉じていない引用符 (\") があるようです")
    if not rows:
        raise ValueError("入力が空です")
    lines, rows = [k for k, _ in rows], [x + [""] * (n - len(x)) for _, x in rows]
    low = [x.strip().lower().replace(" ", "_").replace("-", "_") for x in rows[0]]
    seqs = lambda q: sum(len(s) >= 10 and mostly_acgt(s) for s in (clean_or_none(x[q]) or "" for x in rows[1:]))
    col = [max((low.index(x) for x in v if x in low), key=seqs, default=None) for v in NAMES.values()]
    if None not in col:
        return [x or f"x{q}" for q, x in enumerate(rows[0], 1)], rows[1:], lines[1:], *col
    if n >= 10:                                          # 整列結果の表: 2列目がプライマー、10列目が整列済みの鋳型
        head, col = ["query", "primer", "score", "accession", "start", "end", "strand", "identity", "aligned_primer", "aligned_target"] + [f"x{q}" for q in range(11, n + 1)], (1, 9)
    elif n in (2, 3):
        head, col = ["name", "primer", "target"][3 - n:], (n - 2, n - 1)
    if n not in (2, 3) and n < 10 or not all(set(clean_or_none(rows[0][q]) or "?") <= set(IUPAC) for q in col):
        raise ValueError("列が読み取れません。見出しに primer と target を付けるか、見出しなしで「名前 プライマー 鋳型」の3列にしてください。列の区切りは、タブかコンマです (空白では区切れません)")
    return head, rows, lines, *col


def clean_or_none(s):
    try:
        return clean(s)
    except ValueError:
        return None


def batch_one(job):
    """(プライマー, 鋳型) -> (出力する列, 評価した温度, 向きの間違い, 温度が高すぎるか上限に近いときは、増幅が遅れ始める温度, 標準の決め方から下げたときは、下げる前の温度,
    推奨温度が意味のある値にならないときの説明, 鋳型が部位の途中で切れているか)"""
    ev, a, ta = _EV, _EV.args, None
    try:
        p = ev.primer(job[0])
        ta = temperature(ev, [p])
        h, _, wrong = evaluate(ev, p, clean(job[1]), a.strand, ta)
        return columns(h) + [""], ta, wrong, too_hot(ev, p, ta), ev.rule_ta([p]) if ev.ta is None and lowered(ev, [p]) else None, weak_note(ev, p, f"{p.seq} "), h.missing > 0 and not wrong
    except ValueError as e:
        return ["NA"] * len(OUT) + [str(e)], ta, "", None, None, "", False
    finally:
        ev.clear()


def batch_part(part):
    return [batch_one(x) for x in part]


def cmd_batch(a):
    ev = make_evaluator(a)
    head, rows, lines, ip, it = read_pairs(a.INPUT)
    if not rows:
        raise ValueError("データの行がありません")
    own, n = OUT + ["error"], len(head)
    for q in range(n - len(own), max(ip, it), -1):                              # 前の batch の結果を入力にしたとき、古い値の列が残ると取り違える
        if head[q:q + len(own)] == own:
            head, rows = head[:q] + head[q + len(own):], [r[:q] + r[q + len(own):] for r in rows]
    old, same = len(head) < n, [x for x in head if x in own]
    jobs = list(dict.fromkeys((r[ip], r[it]) for r in rows))                    # 同じ組は1回だけ計算する
    a.threads = min(a.threads, 1 + len(jobs) // 100)
    with output(a.output, a.INPUT) as f:
        res = dict(zip(jobs, run(batch_part, [jobs[k:k + 20] for k in range(0, len(jobs), 20)], a)))
        find = lambda x: [n for n, r in zip(lines, rows) if x(res[r[ip], r[it]])]
        bad = find(lambda v: v[0][-1])
        if len(bad) == len(rows):
            raise ValueError(f"計算できた行がありません ({head[ip]} の列をプライマー、{head[it]} の列を鋳型として読みました)。" + "、".join(f"{n} 行目: {res[r[ip], r[it]][0][-1]}" for n, r in list(zip(lines, rows))[:3]))
        w = table(f, a.output)
        w.writerow(head + OUT + ["error"])
        w.writerows(r + res[r[ip], r[it]][0] for r in rows)
    log = sys.stderr if a.output in (None, "-") else sys.stdout
    show = lambda v: ", ".join(v[:20]) + (f" ほか {len(v) - 20} 本" if len(v) > 20 else "")
    at = lambda v: ", ".join(map(str, v[:20])) + " 行目" + (f"、ほか {len(v) - 20} 行" if len(v) > 20 else "")
    temps = [v[1] for v in res.values() if v[1] is not None]
    print(f"{len(rows)} 行を計算しました" + (f" -> {a.output}" if a.output not in (None, "-") else "") + f"\n{describe(ev)}", file=log)
    if temps and a.ta is None:
        print(f"評価した温度 (Ta の列) は、プライマーごとの推奨アニーリング温度です ({min(temps):.1f} - {max(temps):.1f} C)。実際に使う温度があれば --ta で指定してください", file=log)
    low = {k[0]: f"{k[0]} {v[4]:.1f} -> {v[1]:.1f} C" for k, v in res.items() if v[4]}
    if low:
        print("注意: 標準の決め方の温度が、完全に合う鋳型でも増幅が遅れ始める温度の 1 C 下より高いので、そこまで下げたプライマーがあります: " + show(list(low.values())), file=log)
    for over, what in ((True, "高すぎる"), (False, "上限に近い")):
        hot = {k[0]: v[3] for k, v in res.items() if v[3] and (v[1] > v[3]) == over}
        if hot:
            print(f"注意: 計算では、評価した温度が{what}プライマーがあります。完全に合う鋳型でも、次の温度より高いと増幅が遅れます (混合塩基があれば、最も弱い配列の値): "
                  + show([f"{k} {fmt(t)}" for k, t in hot.items()]), file=log)
    long = [n for n, r in zip(lines, rows) if len(clean_or_none(r[ip]) or "") > LONG]
    if long:
        print(long_note(f"{LONG} 塩基より長いプライマーがあります ({at(long)})"), file=log)
    rna = [n for n, r in zip(lines, rows) if any(has_u(r[q]) and clean_or_none(r[q]) for q in (ip, it))]
    if rna:
        print(rna_note(f"{at(rna)}のプライマーか鋳型"), file=log)
    weak = {k[0]: v[5] for k, v in res.items() if v[5]}
    for s in list(weak.values())[:20]:
        print(s, file=log)
    if len(weak) > 20:
        print(f"  同じ注意が、ほか {len(weak) - 20} 本のプライマーにもあります", file=log)
    if old:
        print("注意: 入力の表にあった、前の計算結果の列は除きました", file=log)
    if same:
        print(f"注意: 入力の表に、結果と同じ名前の列があります ({', '.join(same)})。左が入力の値、右が計算した値です", file=log)
    for k, s in WRONG.items():
        wrong = find(lambda v: v[2] == k)
        if wrong:
            print(f"注意: {at(wrong)}: {s}" + ("。--strand auto なら自動で決めます" if k == "strand" else ""), file=log)
    cut = find(lambda v: v[6])
    if cut:
        print(f"注意: {at(cut)}: 鋳型の配列が短く、プライマーの端に、向かい合う塩基がありません (部位の途中で切れているなど)。足りない塩基は、合わない塩基として計算しました。足りない数は missing の列にあります", file=log)
    if bad:
        print(f"注意: 計算できなかった行があります (理由は error の列): {at(bad)}", file=log)


# ---------------------------------------------------------------------- scan
def blocks(f):
    """open_text で開いた f の文字を、かたまりで順に返す (1行ずつ受け取るよりずっと速い)。パイプや端末では、届いた分から返す"""
    if not hasattr(f, "buffer"):
        yield f.read()
        return
    text, b = io.IncrementalNewlineDecoder(codecs.getincrementaldecoder(f.encoding)(f.errors), True), b"-"
    while b:
        b = f.buffer.read1(8192)
        yield text.decode(b, not b)


def read_fasta(path, seen):
    """-> (名前, 配列) を1本ずつ。整列済みの配列は '-' と '.' を除く。DNA に見えないものは、配列を None にする。seen に、気づいたことを数える"""
    def done():
        head, _, s = "".join(text).partition("\n")
        name = decode((head.split() or ["?"])[0])
        s = t = s.replace("\n", "").upper()
        n = len(s) - len(s.encode("ascii", "replace").translate(None, bases))   # 塩基の文字の数
        if n < len(s):
            s = "".join(s.split())
            t = s.replace("-", "").replace(".", "")
        rna = "U" in t
        if rna:
            t = t.replace("U", "T")
        seen["gap"] += len(t) < len(s)
        ok = n >= 0.9 * len(t)
        if not ok and not seen["dna"]:
            raise ValueError(f"{path}: 最初の配列 {name} が、DNA の配列ではないようです")
        seen["dna"] += ok
        seen["rna"] += ok and rna
        return name, t if ok else None

    bases, text, line = "".join(IUPAC).encode(), None, ["\n"]
    with open_text(path) as f:
        for part in itertools.chain(blocks(f), ["\n"]):
            part, end, left = part.rpartition("\n")
            if not end:                                                         # 行の途中。続きが届くまで待つ
                line.append(left)
                continue
            head, *rest = ("".join(line) + part).split("\n>")
            line = ["\n" + left]
            if text is not None:
                text.append(head)
            elif head.strip():
                raise ValueError(f"{path}: FASTA ではないようです (最初の行が > で始まっていません)")
            for x in rest:
                if text is not None:
                    yield done()
                text = [x]
    if text is None:
        raise ValueError(f"{path}: 配列が1本もありません")
    yield done()


TEMPS = list(range(40, 73, 3))
EACH = 45_000                   # 鋳型1本ごとの、部位を詳しく計算する手間を、候補を探す長さ (塩基) に直したもの
TOP, MARGIN = 60, 10.0          # 候補として調べる場所: 1本の鎖につき TOP か所まで、最もよい場所から MARGIN kcal/mol 以内 (概算)
SEND = 1.6e7                    # GPU に1回に渡す鋳型の長さの合計 (塩基)


def product_length(f, r, L):
    """F と R が作る産物の長さ。向かい合っていなければ 0。f と r は (- 鎖か, 開始, 終了) で、配列でもよい。環状の鋳型 (長さ L) なら、始点をまたぐ産物も
    数える。直線なら L = 0"""
    (m, a, b), (m2, a2, b2) = f, r
    x, x2 = np.where(m, a2, a), np.where(m, b2, b)                              # + 鎖のプライマーの範囲
    y, y2 = np.where(m, a, a2), np.where(m, b, b2)                              # - 鎖のプライマーの範囲
    n = 0
    for lap in (L, 0):
        n = np.where((m != m2) & (x <= y + lap) & (x2 <= y2 + lap), y2 + lap - x + 1, n)
    return n


def whole(seq, a):
    """部位を探す配列。環状なら、始点をまたぐ部位のために、先頭を後ろに足す"""
    return seq + seq[:min(len(seq), 100)] if a.circular else seq


def places(found, n, L, ring):
    """長さ n のプライマーの候補の場所 (Scanner.many の結果) を1つの表にする -> (dG の概算, - 鎖か, 開始, 終了, その鎖の中で 5' 端が向かい合う位置)。
    開始と終了は + 鎖の座標 (1 から)。環状のとき、先頭の10塩基から始まる部位は、余分な塩基があると端で切れるので、後ろに足したほうで数える"""
    g, k, i = (np.concatenate(x) for x in zip(*found))
    minus, off = np.arange(len(g)) >= len(found[0][0]), k - i
    start = np.where(minus, L - off - n + 1, off + 1)
    use = (start > 10) & (start <= ring + 10) if ring else np.ones(len(g), bool)
    return [x[use] for x in (g.astype(float), minus, start, start + n - 1, off)]


def spot(text, table, q):
    g, minus, start, end, off = (x[q].item() for x in table)
    return Spot(g, "-" if minus else "+", start, end, text, off)


def best_pair(ev, a, ps, text, tables, ring):
    """向かい合う F と R の組のうち、評価する温度での遅れが最も小さいもの -> ([F, R], 産物の長さ) か (None, None)。
    差が 0.5 サイクル以内なら弱い方の Tm が高いもの、それも 1 C 以内の差なら産物の短いものを選ぶ"""
    f, r = tables
    n = product_length([x[:, None] for x in f[1:4]], r[1:4], ring)
    i, j = np.nonzero((n > 0) & (n <= a.max_product))
    g = np.maximum(f[0][i], r[0][j])
    if len(g) > 6:                                                              # 順位は小数2桁に丸めた値で決めるので、その分の余裕をとってしぼる
        q = g <= np.partition(g, 5)[5] + 0.011
        i, j, g = i[q], j[q], g[q]
    c = sorted(((round(z, 2), min(f[0][x], r[0][y]), n[x, y], x, y) for z, x, y in zip(g.tolist(), i.tolist(), j.tolist())), key=lambda v: v[:3])
    c = [(spot(text, f, x), spot(text, r, y)) for z, _, _, x, y in c[:6] if z < c[0][0] + 5.0]     # 概算でよい順に6組まで。概算の誤差より大きく劣る組は、計算しなくてよい
    if not c:
        return None, None
    w, low, rest, tm, out = [[ev.window(p, x) for p, x in zip(ps, v)] for v in c], [0.0] * len(c), list(range(len(c))), {}, {}
    if len(c) > 1 and not ev.inter:                                             # 遅れの下限の小さい組から計算する
        d = yield [("dG", q, x, a.scan_ta) for v in w for q, x in enumerate(v)]
        low = [least_delay(ev, x, a.scan_ta) for x in zip(d[::2], d[1::2])]
        rest.sort(key=low.__getitem__)
    while rest:
        good = [x for x in out.values() if x[1] > 0 and x[2]]
        best = min((x[0] for x in good), default=math.inf)
        rest = [k for k in rest if low[k] <= best + 0.5 + 1e-6]                 # 選ばれる見込みのない組は、計算しない
        if len(rest) > (not good) and not ev.inter and low[rest[0]] >= min(best, low[rest[-1]]):            # 残りは遅れでは選べないので、Tm で選ぶ
            v = [k for k in rest if k not in tm]
            t = yield [("tm", q, x, None) for k in v for q, x in enumerate(w[k])]
            tm.update(zip(v, map(min, t[::2], t[1::2])))
            T = good[0][1] - 1.0 - 1e-6 if low[rest[0]] >= best else 0.0         # good は1つだけ (見つかったら、残りはまとめて計算する)
            rest = sorted((k for k in rest if tm[k] >= T and tm[k] > 0), key=lambda k: -tm[k])
        part = rest if good else rest[:1]
        rest = rest[len(part):]
        h = yield [("site", q, x, None) for k in part for q, x in enumerate(w[k])]
        for k, *h in zip(part, h[::2], h[1::2]):
            h = [ev.place(*x) for x in zip(ps, c[k], h)]
            out[k] = ev.pair_delay(h), min(z.tm for z in h), span(h, ring), h
    out = {k: out[k] for k in sorted(out) if out[k][1] > 0 and out[k][2]}
    best = min((x[0] for x in out.values()), default=0.0)
    if any(abs(x[0] - best - 0.5) < 1e-6 for x in out.values()):                # 差がちょうど 0.5 の組は (3' 側の欠陥の損どうしの差で起こる)、丸め誤差で選ばれ方が変わるので、まとめずに計算し直して比べる
        out = {k: (ev.pair_delay([ev.plain(p, y, h, a.scan_ta) for p, y, h in zip(ps, w[k], x[3])]), *x[1:]) for k, x in out.items()}
    out = [x for x in out.values() if x[0] <= min(y[0] for y in out.values()) + 0.5]
    out = [x for x in out if x[1] >= max(y[1] for y in out) - 1.0]
    return min(out, key=lambda x: x[2])[:1:-1] if out else (None, None)


def span(hits, ring):
    """計算した部位の組が作る産物の長さ。向かい合っていなければ 0"""
    return int(product_length(*((h.strand == "-", h.start, h.end) for h in hits), ring))


def least_delay(ev, d, ta):
    """二重鎖だけの dG (Evaluator.least_dG) のリスト d から分かる、プライマー対の遅れ (Evaluator.pair_delay) の下限"""
    return min(sum(ev.least_loss(x, ta) for x in d), RULES["loss_cap"])


def best_site(ev, q, p, text, table):
    """概算でよい順に6か所までの中で、Tm が最も高い部位 -> (場所, 切り出した配列, Tm)。なければ None"""
    x = [spot(text, table, z) for z in np.argsort(table[0], kind="stable")[:6]]
    if not x:
        return None
    w, rest = [ev.window(p, z) for z in x], range(1, len(x))
    tm = yield [("tm", q, w[0], None)]
    if math.isfinite(tm[0]) and not ev.inter:                                   # 二重鎖だけの (折りたたみを差し引く前の) 結合でも、その温度で鋳型の半分に届かない部位は、Tm がもっと低い
        T = tm[0] - 0.01                                                        # Tm を求めるときの誤差より広い余裕
        d = yield [("dG", q, w[z], T) for z in rest]
        rest = [z for z, v in zip(rest, d) if v <= ev.half_dG(T)]
    tm = {0: tm[0], **dict(zip(rest, (yield [("tm", q, w[z], None) for z in rest])))}
    rank = dict(zip(tm, ev.ranks(p, [w[z] for z in tm], tm.values())))
    k = max(rank, key=rank.get)
    return x[k], w[k], tm[k]


def scan_one(ev, a, ps, name, seq, found):
    """鋳型1本を調べる -> (出力する行, TEMPS の各温度での増幅の見込み)。found はプライマーごとの候補の場所 (Scanner.many の結果)。
    途中で、計算してほしいこと (種類, プライマーの番号, 部位, 温度) のリストを yield し、答えのリストを受け取る (scan_part がまとめて計算する)"""
    if seq is None:
        return [name] + ["NA"] * 6 + ["not_dna"] + ["NA"] * (3 + len(OUT)) * len(ps), None
    L, text = len(seq), whole(seq, a)
    ring = L if a.circular else 0
    tables = [places(x, len(p.seq), len(text), ring) for x, p in zip(found, ps)]
    use, product = (yield from best_pair(ev, a, ps, text, tables, ring)) if a.reverse else (None, None)
    note = ""
    if use is None or level(ev.pair_delay(use)) == "低い":                      # 1本ずつなら、もっとよく結合する場所があるか
        x = []
        for q, p in enumerate(ps):
            x.append((yield from best_site(ev, q, p, text, tables[q])))
        ok = all(z and z[2] > 0 for z in x)
        if use and ok and not ev.inter:                                         # 遅れの下限でも「低い」なら、詳しく計算するまでもない
            d = yield [("dG", q, z[1], a.scan_ta) for q, z in enumerate(x)]
            ok = level(least_delay(ev, d, a.scan_ta) - 1e-6) != "低い"
        if ok or not use:
            h = iter((yield [("site", q, z[1], None) for q, z in enumerate(x) if z]))
            x = [z and ev.place(p, z[0], next(h)) for p, z in zip(ps, x)]
            if not a.reverse or not ok:
                use, note = x, "" if ok else "no_site"
            elif use is None or level(ev.pair_delay(x)) != "低い":
                use, n = x, span(x, ring)
                note = "not_facing" if not n else f"too_long:{n}" if n > a.max_product else ""
                product = None if note else n
    row = [name, L, product or "NA"]
    if note:
        row, levels = row + ["NA", "NA", "NA", "low", note], ["低い"] * len(TEMPS)
    else:
        dl, levels = ev.pair_delay(use), [level(ev.pair_delay(use, t)) for t in TEMPS]
        cut = "+".join(p.name for p, h in zip(ps, use) if h.missing)
        row += [f"{x:.1f}" if x > 0 else "NA" for x in (min(h.ta_rec for h in use), min(h.ta_max for h in use))] + [f"{dl:.1f}", LEVEL[level(dl)], cut and f"partial_site:{cut}"]
    for h in use:
        row += [(h.start - 1) % L + 1, (h.end - 1) % L + 1, h.strand] + columns(h) if h else ["NA"] * (3 + len(OUT))
    return row, levels


def answer(ev, ps, ta, asks):
    """scan_one が頼んだ計算を、まとめて行う -> {頼んだこと: 答え}。同じ配列の部位は1回だけ。部位の計算結果は、あとの鋳型のためにも覚えておく"""
    kinds, out = {}, {}
    for x in asks:
        kinds.setdefault(x[:2], {})[x] = None
    for (kind, q), v in kinds.items():
        if kind == "site":
            new = [x for x in v if x not in ev.done]
            for x, h in zip(new, ev.sites(ps[q], [x[2] for x in new], ta, TEMPS)):
                first, own = ({t: f(t) for t in (ta, *TEMPS)}.__getitem__ for f in (h.first, h.own))        # 二重鎖ごと覚えておくと、メモリーを使いすぎる
                ev.done[x] = replace(h, first=first, own=own)
            out.update((x, ev.done[x]) for x in v)
        elif kind == "tm" and not math.isfinite(ta):                            # 推奨温度が求まらないほど弱いプライマー (NNNNNN など)。どこにも結合しないとする
            out.update(dict.fromkeys(v, -math.inf))
        elif kind == "tm":
            out.update((x, ev.done[y].tm) for x in v for y in [("site", *x[1:])] if y in ev.done)
            new = [x for x in v if x not in out]
            out.update(zip(new, ev.tms(ps[q], [x[2] for x in new]).tolist() if new else ()))
        else:
            out.update(zip(v, ev.least_dG(ps[q], [x[2] for x in v], [x[3] for x in v]).tolist()))
    return out


def primers(ev, a):
    return [ev.primer(a.forward, "F")] + ([ev.primer(a.reverse, "R")] if a.reverse else [])


def scan_part(part):
    """[(名前, 配列, プライマーごとの候補の場所か None)] -> 鋳型ごとの (出力する行, TEMPS の各温度での増幅の見込み) のリスト。
    1か所ずつ計算するより、たくさんの鋳型の部位をまとめて計算するほうがずっと速いので、scan_one を並行して進める"""
    ev, a = _EV, _EV.args
    ps, out = primers(ev, a), [None] * len(part)
    names, seqs, found = zip(*part)
    if found[0] is None:
        found = list(zip(*(p.scanner.many([whole(s or "", a) for s in seqs], TOP, MARGIN) for p in ps)))
    todo = [(k, scan_one(ev, a, ps, *x), None) for k, x in enumerate(zip(names, seqs, found))]
    while todo:
        asks = []
        for k, g, x in todo:
            try:
                asks.append((k, g, g.send(x)))
            except StopIteration as e:
                out[k] = e.value
        known = answer(ev, ps, a.scan_ta, (x for _, _, v in asks for x in v))
        todo = [(k, g, [known[x] for x in v]) for k, g, v in asks]
    ev.clear()
    if len(ev.done) > 5_000:                                                    # 1つ 5 KB ほど
        ev.done.clear()
    return out


def weight(ev, p):
    """プライマー p の部位1つを計算するのに使う時間とメモリーの目安。適当な配列との二重鎖の大きさ (100 KB 単位) で量る。
    ふつうのプライマーで 0.4、混合塩基の多いものや、とても長いもので 1〜10 ほど"""
    return ev.binding(p, ("GATTACAGCTCGTGGACTTCAACCGATGC" * 4)[:len(p.seq) + 12], "A", "C").pool.E.nbytes / 1e5


def effort(part):
    """[(名前, 配列, ...)] を計算する手間 (塩基)"""
    return sum(len(x[1] or "") + EACH for x in part)


def bundles(jobs, threads, most):
    """(名前, 配列) を、まとめて計算する分ずつに分ける。はじめは小さく、読み進むほど大きくする (少なければ全部のプロセスに仕事が行き渡り、多ければ、
    まとめて計算する効果が大きくなるように)。most = 1つの手間の上限 (大きいほどメモリーを使う)"""
    part, n, total = [], 0, 0
    for name, seq in jobs:
        part.append((name, seq, None))
        n += effort(part[-1:])
        if n >= min(most, max(1e6, total / (4 * threads))):
            yield part
            part, n, total = [], 0, total + n
    if part:
        yield part


def trial(head, a):
    """少しの鋳型 (まとまりのリスト head) を1プロセスで計算し始め、1つ目にかかった時間から、残りにかかる時間を見積もる。合う場所のない鋳型では何倍も
    かかるので、長くなりそうなら、残りを分け直して並列に計算する -> (1つ目の結果, 残りのまとまり, プロセスの数)"""
    _init(a)
    t, jobs = time.perf_counter(), [x[:2] for part in head[1:] for x in part]
    done = scan_part(head[0])
    left = (time.perf_counter() - t - 0.1) / effort(head[0]) * effort(jobs)     # 0.1 秒は、はじめの1回だけかかる分
    if left < 1.2:                                                              # プロセスを用意する時間より短い
        return done, head[1:], 1
    n = min(a.threads, len(jobs))
    return done, bundles(jobs, n, effort(jobs) / n), n


def on_gpu(parts, ps, a, used):
    """候補の場所を GPU で探して、鋳型に付ける。GPU が使えなければ、何も付けずに渡す (それぞれのプロセスが CPU で探す。結果は同じ)。
    used に、GPU の名前ごとの、鋳型の本数を入れる"""
    from .gpu import Gpu, GpuError
    parts, gpu, group = iter(parts), None, []
    try:
        gpu = Gpu()
        while True:
            group, n = [], 0
            for x in parts:                                                     # たくさんまとめて渡すほど速い
                group.append(x)
                n += sum(len(seq or "") + 300 for _, seq, _ in x)               # 300 は、短い鋳型ばかりのときに、本数が多くなりすぎないように足す分
                if n >= SEND:
                    break
            if not group:
                return
            found = zip(*gpu.many([p.scanner for p in ps], [whole(seq or "", a) for x in group for _, seq, _ in x], TOP, MARGIN))
            group = [[(name, seq, f) for (name, seq, _), f in zip(x, found)] for x in group]
            used[gpu.name] += sum(map(len, group))
            while group:
                yield group.pop(0)
    except GpuError as e:
        print(f"注意: {e}。{'残りは ' if gpu else ''}CPU で計算します (結果は、--gpu を付けないときと同じです)", file=sys.stderr)
    gpu = None                                                                  # GPU のメモリーを空ける
    yield from group
    yield from parts


NOTE = {"no_site": "結合する場所が見つからない", "too_long": "産物が --max-product より長い", "not_facing": "F と R が向かい合っていない", "not_dna": "DNA の配列ではない"}


def cmd_scan(a):
    ev = make_evaluator(a)
    ps = primers(ev, a)
    a.scan_ta = temperature(ev, ps)
    u = [p.name for p, s in zip(ps, (a.forward, a.reverse)) if has_u(s)]
    a.forward, a.reverse = ps[0].seq, ps[1].seq if a.reverse else None
    seen, why, lv, grid, names = Counter(), Counter(), Counter(), Counter(), Counter()
    jobs = read_fasta(a.TEMPLATES, seen)
    jobs = itertools.chain([next(jobs)], jobs)                                  # 読めないファイルなら、何も書き出さないうちに止まる
    with output(a.output, a.TEMPLATES) as f:
        w = table(f, a.output)
        w.writerow(["template", "length", "product", "Ta_rec_pair", "Ta_max_pair", "delay_pair", "level_pair", "note"]
                   + [f"{x}_{c}" for x in ("F", "R")[:len(ps)] for c in ["start", "end", "strand"] + OUT])
        load, k, used = sum(weight(ev, p) + 0.1 for p in ps), max(16, a.threads), Counter()
        parts = bundles(jobs, a.threads, min(7e6, 3e6 / load))
        head = list(itertools.islice(parts, k))
        few = len(head) < k and sum(map(effort, head)) * load < 6e6              # 少しなら、プロセスや GPU を用意する間に計算し終わる
        done, parts, a.threads = trial(head, a) if few and a.threads > 1 else ([], itertools.chain(head, parts), 1 if few else min(a.threads, len(head)))
        head = None                                                             # 計算の終わった鋳型を、持ったままにしない
        for row, levels in itertools.chain(done, run(scan_part, on_gpu(parts, ps, a, used) if a.gpu and not few else parts, a, bool(done))):
            w.writerow(row)
            names[row[0]] += 1
            why[row[7].split(":")[0]] += 1
            if levels:
                lv[row[6]] += 1
                grid.update(zip(TEMPS, levels))
    n, log = sum(lv.values()), sys.stderr if a.output in (None, "-") else sys.stdout
    print(describe(ev), file=log)
    print("完全に合う鋳型での Tm: " + ", ".join(f"{p.name} {fmt(p.perfect()[0])}" for p in ps) + f"。評価したアニーリング温度 {a.scan_ta:.1f} C"
          + ("" if a.ta is not None else " (この試薬での推奨温度。実際に使う温度があれば --ta で指定してください。試薬どうしは、同じ温度で比べてください)"), file=log)
    if a.ta is None and lowered(ev, ps):
        print(lowered(ev, ps), file=log)
    if u:
        print(rna_note("プライマー " + " と ".join(u) + " "), file=log)
    for p in ps:
        if weak_note(ev, p):
            print(weak_note(ev, p, f"{p.name} "), file=log)
        if len(p.seq) > LONG:
            print(long_note(f"{p.name} は {len(p.seq)} 塩基あります"), file=log)
        if too_hot(ev, p, a.scan_ta):
            print(hot_note("この温度", f" {p.name} ", p, too_hot(ev, p, a.scan_ta), a.scan_ta), file=log)
    if a.gpu:
        gpu, m = next(iter(used.items()), ("", 0))
        print("鋳型が少ないので、GPU は使いませんでした (CPU のほうが早く終わります)" if few else "GPU は使えませんでした" if not m else
              f"候補の場所は GPU で探しました: {gpu}" if m == sum(names.values()) else f"候補の場所は、はじめの {m} 本だけ GPU で探しました (残りは CPU): {gpu}", file=log)
    print(f"{n} 本の鋳型: 増幅の見込み 高い {lv['high']} / 中間 {lv['mid']} / 低い {lv['low']}", file=log)
    if any(why[k] for k in NOTE):
        print("  組が見つからなかったもの (note の列): " + "、".join(f"{s} {why[k]}" for k, s in NOTE.items() if why[k]), file=log)
    if why["partial_site"]:
        print(f"  注意: 結合部位が配列の端で切れているもの (note の列の partial_site) が {why['partial_site']} 本あります。足りない塩基を合わない塩基として数えるので、増えにくく出ます。上の本数と下の内訳にも入っています。多いときは、除いた FASTA で計算し直してください", file=log)
    if why["not_facing"] > n / 2:
        print("  注意: F か R が、逆相補の配列で入力されていないか確認してください。どちらも、注文するときと同じ 5'->3' の向きで書きます", file=log)
    if why["not_facing"] and not a.circular:
        print("  環状のゲノムなら --circular を付けてください", file=log)
    same = [f"{k} {v} 本" for k, v in names.items() if v > 1]
    if same:
        print(f"  注意: 同じ名前の配列があります (template の列は、見出しの最初の空白までです): {', '.join(same[:10])}" + (f" ほか {len(same) - 10} 種類" if len(same) > 10 else ""), file=log)
    if seen["rna"]:
        print(f"  {seen['rna']} 本の鋳型に U がありました。T と読み、DNA (cDNA など) の鋳型として計算しました", file=log)
    if seen["gap"]:
        print(f"  {seen['gap']} 本は整列済みの配列でした。'-' と '.' を除いて計算しました (位置も、除いた後の番号です)", file=log)
    lim = RULES["levels"]
    print(f"\nアニーリング温度を変えたときの内訳 (%。高い = 遅れ {lim['high']:g} サイクル以内、中間 = {lim['low']:g} サイクル以内)", file=log)
    print("  温度 (C)   " + "".join(f"{t:5d}" for t in TEMPS), file=log)
    for name in LEVEL:
        print(f"  {name}       " + "".join(f"{100 * grid[t, name] / n:5.0f}" for t in TEMPS), file=log)


# ---------------------------------------------------------------------- buffers
def cmd_buffers(a):
    print("ID                      1価mM     Mg   dNTP  プライマーuM  校正活性  試薬名 / 推奨温度の決め方")
    for k, p in presets().items():
        v = "".join(f"{p[x]:{n}g}{'?' if x in p['assumed'] else ' '}" for x, n in (("mono_mM", 5), ("mg_mM", 6), ("dntp_mM", 6)))
        print(f"{k:22s} {v} {p['primer_uM']:8g}       {'あり' if p['proofreading'] else 'なし'}     {p['name']}\n{'':61s}{p['vendor_rule']}")
    print("? = メーカーが公開していないため仮定した値 (1価イオンは 50 mM)")


class Parser(argparse.ArgumentParser):
    def __init__(self, **kw):
        super().__init__(add_help=False, **kw)
        self._positionals.title, self._optionals.title = "入力", "オプション"
        self.add_argument("-h", "--help", action="help", help="この説明を表示する")

    def error(self, message):
        self.exit(2, f"エラー: 引数を読み取れません ({message})\n数は単位を付けずに書きます。先頭が '-' の配列は、'-' を除いてください。使い方: {self.prog} -h\n")


def main(argv=None):
    for s in (sys.stdout, sys.stderr):
        if hasattr(s, "reconfigure"):                    # Windows では、画面やパイプの文字コードを変えると PowerShell で文字化けする
            s.reconfigure(errors="replace", **({} if os.name == "nt" else {"encoding": "utf-8"}))
    ap = Parser(prog="python -m primerta", description="ミスマッチとギャップを含むプライマーの Tm とアニーリング温度を予測する")
    sub = ap.add_subparsers(dest="cmd", required=True)
    cpu = max(1, min(8, (os.cpu_count() or 2) // 2))
    strand = "鋳型の書き方。same = プライマーと同じ向き、comp = プライマーが結合する鎖を 5'->3' で書いたもの、auto = よく結合する方。長い鋳型では、いつも両鎖を調べる"
    p = sub.add_parser("tm", help="1組のプライマーと鋳型を計算する")
    p.add_argument("PRIMER", help="プライマー。注文するときと同じ 5'->3' の向きで書く")
    p.add_argument("TARGET", nargs="?", help="鋳型の配列。'-' は無視する。長い配列なら中から探す。省略すると完全に合う場合だけ計算する")
    p.add_argument("--strand", choices=["auto", "same", "comp"], default="auto", help=strand)
    p.add_argument("--json", action="store_true", help="結果を JSON で出す (鋳型を指定したとき)")
    p.add_argument("-o", "--output", help="出力 (テキスト)。省略すると画面")
    condition_args(p)
    p.set_defaults(f=cmd_tm)
    p = sub.add_parser("batch", help="プライマーと鋳型の表 (TSV/CSV) をまとめて計算する")
    p.add_argument("INPUT", help="TSV か CSV。見出しに primer と target がある表、「名前 プライマー 鋳型」の3列、または10列の整列結果 (tmtest.tsv の形)。- は標準入力")
    p.add_argument("-o", "--output", help="出力。名前が .csv ならコンマ区切り、ほかはタブ区切り。省略すると標準出力 (タブ区切り)")
    p.add_argument("--strand", choices=["auto", "same", "comp"], default="same", help=strand + "。既定 same")
    p.add_argument("--threads", type=int, default=cpu, help=f"使うプロセスの数 (既定 {cpu}。行が少なければ、自動で減らす)")
    condition_args(p)
    p.set_defaults(f=cmd_batch)
    p = sub.add_parser("scan", help="FASTA の各配列から結合部位を探し、プライマー対の温度を求める")
    p.add_argument("TEMPLATES", help="鋳型の FASTA (.gz も可)。- は標準入力")
    p.add_argument("-f", "--forward", required=True, metavar="SEQ", help="フォワードプライマー。注文するときと同じ 5'->3' の向きで書く")
    p.add_argument("-r", "--reverse", metavar="SEQ", help="リバースプライマー。これも注文するときと同じ 5'->3' の向き (逆相補にしない)。省略すると -f だけを調べる (リバースプライマー1本だけを調べるときも、-f に入れる)")
    p.add_argument("-o", "--output", help="出力。名前が .csv ならコンマ区切り、ほかはタブ区切り。省略すると標準出力 (タブ区切り)")
    p.add_argument("--max-product", type=int, default=5000, help="産物の長さの上限 (既定 5000)")
    p.add_argument("--circular", action="store_true", help="鋳型を環状とみなす (ミトコンドリアや細菌の完全ゲノム)。配列の始点をまたぐ産物も探す")
    p.add_argument("--threads", type=int, default=cpu, help=f"使うプロセスの数 (既定 {cpu}。鋳型が少なければ、自動で減らす)")
    p.add_argument("--gpu", action="store_true", help="結合しそうな場所を探す計算に GPU を使う (OpenCL)。結果は同じ。ミトコンドリアゲノムなら、数千本以上で2〜4割短くなる")
    condition_args(p)
    p.set_defaults(f=cmd_scan)
    p = sub.add_parser("buffers", help="登録してある PCR 試薬の一覧")
    p.set_defaults(f=cmd_buffers)
    a = ap.parse_args(argv)
    try:
        if "buffer" in a:
            check(a)
        a.f(a)
        sys.stdout.flush()
    except KeyboardInterrupt:
        sys.exit("中断しました")
    except (BrokenExecutor, MemoryError):
        sys.exit("エラー: 計算中のプロセスが止まりました。メモリーが足りないのかもしれません。--threads を減らしてください")
    except (EOFError, zlib.error, gzip.BadGzipFile):
        sys.exit(f"エラー: {getattr(a, 'INPUT', None) or a.TEMPLATES}: gzip として読めません。ダウンロードが途中で切れているか、gzip ではないファイルです")
    except (ValueError, csv.Error) as e:
        sys.exit(f"エラー: {e}")
    except OSError as e:
        if isinstance(e, BrokenPipeError) or os.name == "nt" and e.errno == errno.EINVAL and not e.filename:
            os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())     # 出力先 (head など) が先に閉じた。残りは捨てる
            return
        why = "見つかりません" if isinstance(e, FileNotFoundError) else "開けません。ほかのソフトで開いていないか確認してください" if isinstance(e, PermissionError) else str(e)
        sys.exit(f"エラー: {e.filename or ''}: {why}")
