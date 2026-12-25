"""WASM 版が読む表 (src/tables.bin) を、Python 版のモデルとデータから作る。

エネルギーの項の値、PCR の規則、推定誤差はすべてここで書き出すので、primerta/data/ を更新したら build.py を実行し直すだけでよい。
Rust の側に値を書いてあるのは、塩の補正式 (src/cond.rs) と、ヘアピンのループの補正 (src/duplex.rs) だけ。並べる順番は src/tables.rs の Tables::load と同じにする。
"""
from __future__ import annotations

import itertools
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from primerta import features as ft   # noqa: E402
from primerta.energy import HBAR, INIT, LETTERS, default_model, wc_gh   # noqa: E402
from primerta.features import loop_features   # noqa: E402
from primerta.hybrid import hairpin_loop   # noqa: E402
from primerta.motifs import BASES, COMP, canonical, is_wc, loop_key   # noqa: E402
from primerta.pcr import RULES, Uncertainty   # noqa: E402
from primerta.scan import MAX_A, MAX_B   # noqa: E402

MAGIC = 0x50524D31                                                      # "PRM1"
INTERACTIONS = [f"end:{k}" for k in range(1, 7)] + [f"gapmm:{k}" for k in (1, 2, 3, 4, 6, 8)] + [f"mmmm:{k}" for k in range(1, 5)]     # src/pcr.rs の番号


class Writer:
    def __init__(self):
        self.out = [np.array([MAGIC], "<u4").tobytes()]

    def put(self, x, dtype):
        """個数 (u4) と中身"""
        x = np.asarray(x, dtype).ravel()
        self.out.append(np.array([x.size], "<u4").tobytes() + x.tobytes())


def loop_table(model, w):
    """塩基の番号 (LETTERS の順) で引く、特徴量の番号の表。-1 = その特徴量はない (値は 0)"""
    names = list(model.g)
    ix, unc = {n: k for k, n in enumerate(names)}, Uncertainty()
    w.put([[model.g[n], model.h[n]] for n in names], "<f8")
    w.put([[unc.ix.get(f"{q}|{n}", -1) for q in "gh"] for n in names], "<i2")

    def table(size, name):
        """name(塩基, ...) = 特徴量の名前か None"""
        w.put([ix.get(name(*x), -1) for x in itertools.product(LETTERS, repeat=size)], "<i2")

    pair = lambda b: b in COMP                                          # 下の鎖の塩基 b が、対を作れるか
    w.put([wc_gh(canonical(f"{COMP[a]}{COMP[b]}/{a}{b}")) if pair(a) and pair(b) else (0.0, 0.0) for a, b in itertools.product(LETTERS, repeat=2)], "<f8")
    table(2, lambda a, b: "st:" + canonical(f"{COMP[a]}{COMP[b]}/{a}{b}") if pair(a) and pair(b) else None)
    table(3, lambda a, u, v: ("wm?" if is_wc(u, v) else "wm:" + canonical(f"{COMP[a]}{u}/{a}{v}")) if pair(a) else None)
    table(4, lambda u, v, x, y: None if is_wc(u, v) or is_wc(x, y) else "mm:" + canonical(f"{u}{x}/{v}{y}"))
    table(4, lambda a, u, v, b: None if not pair(a) or not pair(b) or is_wc(u, v) else "c1:" + canonical(f"{COMP[a]}{u}{COMP[b]}/{a}{v}{b}"))
    table(6, lambda a, u, v, x, y, b: None if not pair(a) or not pair(b) or is_wc(u, v) or is_wc(x, y) else "c2:" + canonical(f"{COMP[a]}{u}{x}{COMP[b]}/{a}{v}{y}{b}"))
    w.put([ix[n] for n in ("k1", "k2", "k3", "mm0", "as", "b1", "b1a", "b2", "bn")], "<i2")
    for n in ("b1X:", "b1L:", "b1R:", "b2L:", "b2R:"):
        table(1, lambda x, n=n: n + x)
    table(3, lambda x, l, y: "b1c:" + x + l + y)
    table(2, lambda x, y: "b2S:" + x + y)
    table(4, lambda a, b, c, d: "b2c:" + a + b + c + d)

    # 大きさだけで決まる項 (55 C の dG)
    fixed = lambda kind, key: loop_features(kind, key, wc_gh)[1][0]
    w.put([fixed(f"sym{n}", f"C{'A' * n}C/G{'A' * n}G") if n else 0.0 for n in range(81)], "<f8")        # 端の不対合の中で合っている塩基を補うと、10 塩基より長くなることがある
    w.put([fixed(f"asym{a}x{b}", f"C{'A' * a}C/G{'A' * b}G") if 0 < a < b else 0.0 for a in range(11) for b in range(11)], "<f8")
    w.put([fixed(f"bulge{n}", f"C{'A' * n}C/G{'-' * n}G") if n else 0.0 for n in range(11)], "<f8")
    w.put([model.salt_c.get(k, 0.0) for k in ("sym", "bulge", "asym")], "<f8")
    w.put([INIT[0], INIT[1] / 1000.0, HBAR, ft.TREF], "<f8")
    w.put(model.ends, "<f8")                                            # [左端・右端, 対の下の塩基, 上の鎖の隣, 下の鎖の隣] -> (dH, dS)
    w.put([hairpin_loop(n) for n in range(128)], "<f8")
    return unc


def scan_table(model, w):
    """scan.Scanner が、ループの損の平均を見積もるために乱数で選ぶ 24 個ずつのループ (種は 0 で、いつも同じ) -> (dH, dS, 塩補正の2つ)"""
    rng, out = np.random.default_rng(0), []
    for a, b in itertools.product(range(MAX_A + 1), range(MAX_B + 1)):
        if a == b == 0:
            continue
        for _ in range(24):
            x, y = (BASES[k] for k in rng.integers(0, 4, 2))
            l1, l2 = ("".join(BASES[k] for k in rng.integers(0, 4, n)) for n in (a, b))
            out.append(model.loop(x, l1, y, COMP[x], l2, COMP[y]))
    w.put(out, "<f8")


def rule_table(w):
    r, ext = RULES, RULES["extension"]
    w.put([r["taq_offset_C"], r["loss_cap"], r["priming"]["h"], r["priming"]["G50"], r["priming"]["G50_proofreading"], r["ta_margin_C"], r["end_closing_dG"], r["cycles"],
           r["show_dG"]] + [r["tm_sd"][k] for k in ("lab", "mismatch", "mismatch_run", "gap")], "<f8")
    w.put([ext["terminal"].get(p + b, 0.0) for p in BASES for b in BASES], "<f8")
    w.put([ext["internal"][str(n)][k] for n in range(2, 8) for k in ("wobble", "GG", "CC", "pur", "pyr")], "<f8")
    w.put([ext[k][str(n)] for k in ("template_extra", "primer_extra") for n in range(1, 8)], "<f8")
    w.put([r["interaction_sd"].get(k, 0.0) for k in INTERACTIONS], "<f8")
    known = {*INTERACTIONS, "level:gap", "level:mm"}
    if set(r["interaction_sd"]) - known:
        raise SystemExit(f"pcr_rules.json に、WASM 版が知らない相互作用があります: {sorted(set(r['interaction_sd']) - known)}")


def posterior_table(unc, w):
    """推定誤差の標本 [特徴量, 標本]。特徴量ごとの最大値で割って 16 ビットにする (値の誤差は 1/65,000)"""
    d = unc.delta.T
    top = np.abs(d).max(1)
    top[top == 0] = 1.0
    w.put([d.shape[1]], "<u4")
    w.put(top / 32767, "<f4")
    w.put(np.rint(d / top[:, None] * 32767), "<i2")


def build(path=os.path.join(HERE, "src", "tables.bin")):
    model, w = default_model(), Writer()
    if model.raw.get("interaction"):
        raise SystemExit("params.json に、実験で求めた相互作用の項があります。WASM 版は対応していません")
    unc = loop_table(model, w)
    scan_table(model, w)
    rule_table(w)
    posterior_table(unc, w)
    data = b"".join(w.out)
    with open(path, "wb") as f:
        f.write(data)
    return len(data)


if __name__ == "__main__":
    # 名前の付け方が loop_features と同じかを、念のためここでも確かめる
    assert loop_features(*loop_key("C", "A", "G", "G", "A", "C"))[0][0][0].startswith("wm:")
    print(f"src/tables.bin: {build():,} バイト")
