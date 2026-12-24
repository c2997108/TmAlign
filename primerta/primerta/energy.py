"""エネルギーモデル: モチーフ -> (dH, dS)。

パラメータは data/params.json に入っている。基準は 1 M NaCl、55 C。dG(T) = dH - T*dS、dCp = 0。
"""
from __future__ import annotations

import itertools
import json
import os
from functools import cached_property, lru_cache

import numpy as np

from .features import TREF, loop_features
from .motifs import COMP, canonical, is_wc, loop_key

DATA = os.path.join(os.path.dirname(__file__), "data")

# SantaLucia & Hicks 2004 の Watson-Crick スタック (dH kcal/mol, dS cal/mol/K)、1 M NaCl
WC_STACK = {
    "AA/TT": (-7.6, -21.3), "AT/TA": (-7.2, -20.4), "TA/AT": (-7.2, -21.3), "CA/GT": (-8.5, -22.7),
    "GT/CA": (-8.4, -22.4), "CT/GA": (-7.8, -21.0), "GA/CT": (-8.2, -22.2), "CG/GC": (-10.6, -27.2),
    "GC/CG": (-9.8, -24.4), "GG/CC": (-8.0, -19.9),
}
WC_STACK = {canonical(k): v for k, v in WC_STACK.items()}
INIT = (0.2, -5.7)            # 二重鎖1本につき1回
TERMINAL_AT = (2.2, 6.9)      # 末端の A-T 対1つにつき
HBAR = -8.33                  # 1段あたりの平均 dH。ループの塩補正に使う (リン酸の数に比例)
LETTERS = "ACGNT"             # 塩基の番号。向きを比べるので、文字の大小と同じ順にする
SWAP = np.array([4, 2, 1, 3, 0])                        # 番号 -> 対になる塩基の番号
LOOPS = 31250 * 91            # ループの番号 (hybrid.Duplex._number) の総数


def wc_gh(key):
    """Watson-Crick スタックの (g55, h)。"""
    h, s = WC_STACK[key]
    return h - TREF * s / 1000.0, h


class Model:
    """パラメータ一式。theta は {特徴量名: (55 C の dG, dH)} で、値は 1 M NaCl 換算 (kcal/mol)。"""

    def __init__(self, params=None, path=None):
        if params is None:
            with open(path or os.path.join(DATA, "params.json"), encoding="utf8") as f:
                params = json.load(f)
        self.raw = params
        self.g = {k: v[0] for k, v in params["theta"].items()}
        self.h = {k: v[1] for k, v in params["theta"].items()}
        self.salt_c = params.get("salt_coeff", {})      # ループの種類ごとの追加の塩依存 (kcal/mol per ln[Na+])
        self.init = (INIT[0], INIT[1] / 1000.0)
        self.end_tables = _end_tables(params)
        self.wc = wc_gh
        self._loop_cache = {}
        self._row, self._known, self._n = np.zeros(LOOPS, np.int32), np.zeros((1024, 4)), 1     # loops() の表。番号 -> _known の行 (0 = まだ計算していない)
        for t in (self.g, self.h):                      # 相手の塩基が分からない (N) ミスマッチは、ありうる塩基の平均を使う
            groups = {}
            for k, v in t.items():
                if k.startswith("wm:"):
                    for spots in ((3,), (4,), (6,), (7,), (3, 6), (4, 7)):
                        groups.setdefault("wm:" + canonical("".join("N" if q in spots else c for q, c in enumerate(k))[3:]), []).append(v)
            t.update({k: sum(v) / len(v) for k, v in groups.items()})

    # ------------------------------------------------------------------ ループ
    def loop_gh(self, kind, key):
        """(55 C の dG, dH)、1 M NaCl。"""
        f, (g, h) = loop_features(kind, key, wc_gh)
        for name, cg, ch in f:
            g += cg * self.g.get(name, 0.0)
            h += ch * self.h.get(name, 0.0)
        return g, h

    def loop(self, top5, l1, top3, bot5, l2, bot3):
        """-> (dH, dS [kcal/mol/K], 塩補正に使う実効 dH, ln[Na+] あたりの追加 dG)"""
        k = (top5, l1, top3, bot5, l2, bot3)
        r = self._loop_cache.get(k)
        if r is None:
            r = self._loop_cache[k] = self._loop(*k)
        return r

    def _loop(self, top5, l1, top3, bot5, l2, bot3):
        kind, key = loop_key(top5, l1, top3, bot5, l2, bot3)
        g, h = self.loop_gh(kind, key)
        if kind == "stack":
            return h, (h - g) / TREF, h, 0.0
        steps = 0.5 * (len(l1) + len(l2)) + 1.0
        fam = "sym" if kind.startswith("sym") else ("bulge" if kind.startswith("bulge") else "asym")
        return h, (h - g) / TREF, HBAR * steps, self.salt_c.get(fam, 0.0)

    def loops(self, number, args):
        """たくさんのループの loop() をまとめて引く -> 配列 [ループ, 4]。number = ループの番号の配列、args(e) = e 番目のループの loop() の引数。
        初めて出てきた番号だけを計算して、表にためる"""
        row = self._row[number]
        if np.count_nonzero(row) < len(row):
            e = np.flatnonzero(row == 0)
            new, first = np.unique(number[e], return_index=True)
            end = self._n + len(new)
            while end > len(self._known):
                self._known = np.concatenate((self._known, np.zeros_like(self._known)))
            steps, rest, salt = self._wide
            wide = salt[new // 31250, 0] != 0.0
            for q in np.flatnonzero(~wide).tolist():
                self._known[self._n + q] = self._loop(*args(e[first[q]]))
            # 1x1・2x2・3x3 より大きい内部ループは、まとめて計算する。最後の1ビットまで合うように、loop_gh() と同じ順に足す
            v = new[wide]
            size, turn = v // 31250, v // 15625 % 2
            left, u, x, w, y, right = (v // 5 ** k % 5 for k in range(5, -1, -1))
            d = (SWAP[left] - right) * 5 + u - y                    # 上の鎖と、逆から読んだ下の鎖の、はじめの2文字の大小
            a, b, turn = steps[0, left, u, x], steps[1, right, w, y], ((d > 0) | (d == 0) & (turn > 0))[:, None]
            g, h = (rest[size, 0] + np.where(turn, b, a) + np.where(turn, a, b) + rest[size, 1] + rest[size, 2]).T
            self._known[self._n:end][wide] = np.stack((h, (h - g) / TREF, *salt[size].T), 1)
            self._row[new] = np.arange(self._n, end)
            self._n = end
            row = self._row[number]
        return self._known.take(row, 0)

    @cached_property
    def _wide(self):
        """1x1・2x2・3x3 より大きい内部ループの、足し合わせる項の表。エネルギーは、長さの項、両端の段 (対と、その隣のミスマッチ)、種類の項の和になる
        -> (段 [左端 0・右端 1, 対の bot, 隣の上の鎖, 隣の下の鎖], 大きさの番号ごとの [長さの項, 種類の項1, 種類の項2]、どちらも (55 C の dG, dH)、大きさの番号ごとの塩補正の2つ)"""
        val = lambda f: [(g * self.g.get(k, 0.0), h * self.h.get(k, 0.0)) for k, g, h in f]
        steps, rest, salt = np.zeros((2, 5, 5, 5, 2)), np.zeros((91, 3, 2)), np.zeros((91, 2))
        for (a, x), (b, u), (c, v) in itertools.product(enumerate(LETTERS), repeat=3):
            if x in COMP:
                steps[:, a, b, c] = val(loop_features("asym2x3", f"{COMP[x]}{u}{u}{COMP[x]}/{x}{v}A{v}{x}")[0][:2])
        for a, b in itertools.product(range(1, 10), repeat=2):
            if a + b <= 10 and (a != b or a > 3):
                kind = "sym" if a == b else "asym"
                f, long = loop_features(kind + (f"{a}" if a == b else f"{min(a, b)}x{max(a, b)}"), f"C{'A' * a}C/G{'A' * b}G")
                n = 25 + (a + b) * (a + b + 1) // 2 + a
                rest[n], salt[n] = [long, *val(f[2:]), (0.0, 0.0)][:3], (HBAR * (0.5 * (a + b) + 1.0), self.salt_c.get(kind, 0.0))
        return steps, rest, salt

    # ------------------------------------------------------------------ 末端
    @cached_property
    def ends(self):
        """end() の表 [左端 0・右端 1, bot, 上の鎖の隣の塩基, 下の鎖の隣の塩基] -> (dH, dS)。塩基は番号 (5 = ほかの文字、6 = なし)"""
        x = [*LETTERS, "?", ""]
        return np.array([[[[self.end(a, COMP.get(b, b), b, c, side) for c in x] for a in x] for b in x[:6]] for side in ("left", "right")])

    def end(self, unpaired_top, top, bot, unpaired_bot, side, tables=True):
        """末端の対 (top, bot) の外側の寄与: 末端 A-T、ダングリングエンド、末端ミスマッチ。

        side="left": 上の鎖の 5' 側。unpaired_top は対の左の上鎖、unpaired_bot は対の左の下鎖 (3'側)。
        """
        h, s = (TERMINAL_AT if top in "AT" else (0.0, 0.0))
        if tables and (unpaired_top or unpaired_bot):
            a = b = ""
            if side == "left":
                a = unpaired_top[-1:]           # 上鎖の 5' 側に突き出た塩基
                b = unpaired_bot[-1:]           # 下鎖の 3' 側に突き出た塩基
                key5, key3 = ("5", a, top, bot), ("3", b, bot, top)
                tm = (bot, b, top, a)           # 3'側が下鎖: 5'-top?.. を 3' 突出側から読む
            else:
                a = unpaired_top[:1]            # 上鎖の 3' 側
                b = unpaired_bot[:1]            # 下鎖の 5' 側
                key5, key3 = ("5", b, bot, top), ("3", a, top, bot)
                tm = (top, a, bot, b)
            e = None
            if a and b:
                e = self.end_tables["tmm"].get(tm)
            elif a or b:
                k = key5 if (a and side == "left") or (b and side == "right") else key3
                e = self.end_tables["dangle"].get(k)
            if e is not None:
                h += e[0]
                s += e[1]
        return h, s / 1000.0


def _end_tables(params):
    """文献の末端ミスマッチ・ダングリングエンドの表を引きやすい形にする。

    文献の表記 'ab/cd': 5'-ab-3' / 3'-cd-5'。a-c が対で b,d が外側、または b-d が対で a,c が外側。
    '.' は塩基なし。引くときの 'N' は「塩基はあるが種類が分からない」。
    """
    t = {"tmm": {}, "dangle": {}}
    for k, (h, s) in params.get("terminal_mismatch", {}).items():
        top, bot = k.split("/")
        a, b, c, d = top[0], top[1], bot[0], bot[1]
        if is_wc(a, c) and not is_wc(b, d):
            t["tmm"][(a, b, c, d)] = (h, s)              # 対 a-c、3'側に b (上鎖)、5'側に d (下鎖)
        elif is_wc(b, d) and not is_wc(a, c):
            t["tmm"][(d, c, b, a)] = (h, s)              # 180度回す: 5'-dc-3'/3'-ba-5'
    for k, (h, s) in params.get("dangling_end", {}).items():
        top, bot = k.split("/")
        a, b, c, d = top[0], top[1], bot[0], bot[1]
        if d == ".":
            t["dangle"][("3", b, a, c)] = (h, s)         # 上鎖 3' 突出 b、対 a-c
        elif c == ".":
            t["dangle"][("5", a, b, d)] = (h, s)         # 上鎖 5' 突出 a、対 b-d
        elif b == ".":
            t["dangle"][("5", d, c, a)] = (h, s)         # 下鎖 5' 突出 d、対 c-a (下鎖から見て)
        elif a == ".":
            t["dangle"][("3", c, d, b)] = (h, s)         # 下鎖 3' 突出 c、対 d-b
    # 隣の塩基が分からないとき (N) は、ありうる塩基の平均を使う
    for name, spots in (("tmm", (1, 3)), ("dangle", (1,))):
        for q in spots:
            groups = {}
            for k, v in t[name].items():
                groups.setdefault(k[:q] + ("N",) + k[q + 1:], []).append(v)
            t[name].update({k: (sum(x[0] for x in v) / len(v), sum(x[1] for x in v) / len(v)) for k, v in groups.items()})
    return t


@lru_cache(maxsize=1)
def default_model() -> Model:
    return Model()
