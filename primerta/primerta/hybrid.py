"""2本の鎖の会合を統計力学で計算する。

プライマー P (5'->3') と相手鎖 B (3'->5' の向きに読んだもの) の間で作れるすべての構造
(ミスマッチ、バルジ、内部ループ、末端のほつれ、ずれた対合) を動的計画法で数え上げる。

  K(T) = exp(-dG_init/RT) * sum_{構造} exp(-dG_構造/RT)     (1/M)

「1つの構造だけ」を仮定しないので、ミスマッチの外側がほつれた状態や、ギャップの位置が
複数ありうる配列も、そのまま正しく重み付けされる。
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from functools import cached_property, lru_cache

import numpy as np

from .energy import LETTERS, SWAP
from .features import TREF, loop_features
from .motifs import COMP, IUPAC, decompose, loop_key

R = 1.987204e-3  # kcal/mol/K
T0 = 273.15

# 二重鎖をまとめて組み立てるときは、塩基を番号 (LETTERS の順、5 = ほかの文字、6 = 塩基なし) で表す
CODE = np.full(256, 5, np.int64)                                  # 文字 -> 番号
CODE[[0, *map(ord, LETTERS)]] = 6, 0, 1, 2, 3, 4
PAIR = np.append(SWAP, [5, 6])                                    # 番号 -> 対になる塩基の番号
BIT = np.array([1, 2, 4, 16, 8, 32, 0])                           # 番号 -> 塩基の集合 (A, C, G, T = 1, 2, 4, 8)
WANT = np.array([8, 4, 2, 0, 1, 0, 0])                            # 番号 -> 対になる塩基の集合
SETS = np.zeros(256, np.int64)                                    # 混合塩基の文字 -> 含まれる塩基の集合
SETS[[ord(c) for c in IUPAC]] = [sum(BIT[CODE[ord(x)]] for x in s) for s in IUPAC.values()]
SIZE = np.array([bin(x).count("1") for x in range(16)])           # 集合 -> 塩基の数
SHARE = np.array([R * math.log(1.0 / max(1, x)) for x in SIZE.tolist()])                    # 集合 -> その中の1種類の割合 (エントロピーの形)
DIGIT = np.array([0, 0] + [8 ** x for x in range(9, -1, -1)], np.int64)
GAP = np.zeros(11, np.int64)


def _bytes(seq):
    """文字の番号の配列。最後に 0 を1つ付けるので、-1 番目と len(seq) 番目が「塩基なし」になる"""
    return np.frombuffer((seq + "\0").encode("latin-1", "replace"), np.uint8)


@lru_cache(None)
def _steps(max_loop, max_bulge):
    """手前の対との間に残る、対合しない塩基の数 (プライマー側 l1, 相手側 l2) のすべて。手前の対の番号の順。
    -> (l1, l2, _spellings() の種類, Duplex._number() の大きさの項, [右端の塩基が対になれる, なれない] ときに手前の対に要る印)"""
    v = [(a, b) for a in range(max_loop, -1, -1) for b in range(max(max_loop, max_bulge), -1, -1)
         if (b <= max_bulge if a == 0 else a + b <= max_loop and (b or a <= max_bulge))]
    l1, l2 = np.array(v, np.int64).reshape(-1, 2).T
    size = np.where((l1 == 3) & (l2 == 3), 0, 31250 * (25 + (l1 + l2) * (l1 + l2 + 1) // 2 + l1))
    both = (l1 > 0) & (l2 > 0)
    return l1, l2, np.minimum(l1, 2) + 2 * both, size, np.array([1 - both, 1 + both], np.uint8)


@lru_cache(None)
def _spellings():
    """プライマー側の対合しない塩基に入りうる並びの表。3塩基以上なら両端だけを書き分ける (中の塩基は、ほとんど効かない)。
    引く番号 = 種類 (0 = 塩基なし、1 = 1塩基、2 = 2塩基以上、3 と 4 = 1 と 2 で相手側にも対合しない塩基がある) x 6400
             + (左端の集合 x 5 + その向かいの塩基) x 80 + 右端の集合 x 5 + その向かいの塩基
    -> (並びの数, 並びの始まる位置, 並び = 左端 x 25 + 右端, 割合 (エントロピーの形))"""
    kind, x, u, y, v, a, b = np.ogrid[:5, :16, :5, :16, :5, :4, :4]
    base = np.array([0, 1, 2, 4])
    ok = (x >> a & y >> b & 1 != 0) & ((kind < 3) | (base[a] != PAIR[u]) & (base[b] != PAIR[v])) & ((kind % 2 == 0) | (a == b))
    at = np.flatnonzero(np.where(kind == 0, a + b == 0, ok))
    q, (a, b) = at // 16, base[np.array(divmod(at % 16, 4))]
    count, kind, x, y = np.bincount(q, minlength=32000), q // 6400, SIZE[q // 400 % 16], SIZE[q // 5 % 16]
    ent = np.array([0.0] + [R * math.log(1.0 / x) for x in range(1, 17)])[np.where(kind == 0, 1, np.where(kind % 2, x, x * y))]
    return count, np.cumsum(count) - count, a * 25 + b, ent


def together(steps, answer):
    """手順 (generator) のリストを、足並みをそろえて進める -> それぞれの return の値のリスト。

    全部の手順が yield で尋ねたことを集め、answer(手順の番号のリスト, 尋ねたことのリスト) でまとめて計算して、答えを返す。
    """
    out, todo = [None] * len(steps), dict.fromkeys(range(len(steps)))
    while todo:
        asks = {}
        for k, x in todo.items():
            try:
                asks[k] = steps[k].send(x)
            except StopIteration as e:
                out[k] = e.value
        todo = dict(zip(asks, answer(list(asks), list(asks.values())))) if asks else {}
    return out


def falling(f, t, lo=-60.0, hi=130.0, tol=1e-3):
    """減少する関数 f(t) = 0 の解を求める手順。割線法で進み、うまく進めないときは区間を二分する。t は最初に調べる値。解が lo より下なら -inf。
    f(t) も手順で、要ることを yield で尋ねて、値を return する"""
    old, step, low = None, None, lo
    for _ in range(100):
        x = yield from f(t)
        lo, hi = (t, hi) if x > 0 else (lo, t)
        if old is None:
            step = t + math.copysign(1.0, x)
        else:
            slope = (x - old[1]) / (t - old[0]) if math.isfinite(x - old[1]) else 0.0
            step = t - x / slope if slope < -1e-9 else None
        old = t, x
        if step is None or not lo < step < hi:
            step = 0.5 * (lo + hi)
        if abs(step - t) < tol or hi - lo < tol:
            return step if step > lo + tol or lo > low or (yield from f(lo)) > 0 else -math.inf
        t = step
    return t


def falling_root(f, t, **kw):
    """falling() を、すぐに計算できる関数 f について進める"""
    def g(t):
        return (yield t)
    return together([falling(g, t, **kw)], lambda _, t: [f(*t)])[0]


def bound(k, k3, conc_eff):
    """会合定数の対数 (全部の構造と、3' 末端が対合したもの) から、プライマー過剰のときの (結合した鋳型の割合, 3'末端まで対合した割合)"""
    x, y = (math.exp(min(600.0, v + math.log(conc_eff))) for v in (k, k3))
    return x / (1 + x), y / (1 + x)


@dataclass
class Structure:
    """1つの二重鎖構造。"""
    pairs: list                                     # [(プライマー側の番号, 相手側の番号), ...]
    dG: float                                       # 計算した温度・条件での dG (会合の項を含む)
    primer: str                                     # プライマーの配列。混合塩基は、この構造で使っている塩基に置き換えてある
    path: tuple                                     # (最初の対の番号, ループの番号のリスト, 最後の対の番号)
    bottom: str
    model: object

    @property
    def loops(self):
        """[(種類, 詳細, i, k, i2, k2, 1 M・55 C の dG), ...]。使うことが少ないので、そのつど作る"""
        return [(*x, self.model.loop_gh(*x[:2])[0]) for x in decompose(self.primer, self.bottom, self.pairs)]


class Duplex:
    """プライマー P (5'->3') と相手鎖 B (3'->5')。

    pairs を与えると、その塩基対のリスト (とそこからの両端のほつれ) だけを数える。nodes を与えると、その塩基対だけを使う。
    mixed=True なら P に混合塩基 (R, Y, N など) を書ける。混ざっている配列それぞれの会合定数の平均、つまりプライマー全体の
    濃度に対する会合定数を求める。塩基 b が入っている割合を p とすると、b を使う構造の重みを p 倍すればよい。
    B の N は「塩基はあるが種類が分からない」。塩基対は作らず、ループの中ではミスマッチの平均として扱う。
    """

    def __init__(self, primer, bottom3to5, model, cond, pairs=None, max_loop=10, max_bulge=6, ends=True, nodes=None, mixed=False):
        self.P, self.B, self.model, self.cond, self.mixed = primer, bottom3to5, model, cond, mixed
        P, B, n, m = primer, bottom3to5, len(primer), len(bottom3to5)
        self.first = "".join(IUPAC[c][0] for c in P) if mixed else P                # 混合塩基は、含まれる塩基の1つ目にしたもの
        p, b = _bytes(P), _bytes(B)
        can, p, b = SETS[p] if mixed else BIT[CODE[p]], CODE[p], CODE[b]            # can = P の各位置に入りうる塩基
        want = WANT[b]
        if pairs is not None:
            nodes = sorted(pairs)
        if nodes is None:
            q = np.flatnonzero((can[:n, None] & want[:m]) != 0)
            i = q // max(m, 1)
            k = q - i * m
        else:
            i, k = np.array(nodes, np.int64).reshape(-1, 2).T
        self.nodes, self.row = list(zip(i.tolist(), k.tolist())), i
        i0, i1, k0, k1 = i - 1, i + 1, k - 1, k + 1                                 # 対の両隣。鎖の端なら「塩基なし」になる
        if pairs is None:
            # 対に番号を付けて、余白をつけた (i, k) の表に書く。手前の対は、_steps() の分だけ戻った所にある
            l1, l2, kind, size, need = _steps(max_loop, max_bulge)
            pad = 1 + max(0, max_loop, max_bulge)
            w = m + pad
            at = (i + pad) * w + k + pad
            flag, number = np.zeros((n + pad) * w, np.uint8), np.zeros((n + pad) * w, np.int64)
            # ループの端に Watson-Crick 対になれる塩基が開いたまま残る状態は数えない。塩基対の
            # 一瞬の開閉は、最近接パラメータの基準 (対合した状態) にもともと含まれている
            flag[at], number[at] = 1 + 2 * (can[i1] & ~want[k1] != 0), np.arange(len(at))
            near = at[:, None] - ((l1 + 1) * w + l2 + 1)
            e = np.flatnonzero((flag[near] & need.take((can[i0] & ~want[k0] != 0) * 1, 0)) != 0)
            src, dst = number[near.ravel()[e]], e // len(l1)
            e -= dst * len(l1)
            kind, size = kind[e], size[e]
        else:
            src = np.arange(len(i) - 1)
            dst = src + 1
            kind = size = np.clip(i[dst] - i[src] - 1, 0, 2)                        # size は使わない
        if mixed:
            count, start, alt, ent = _spellings()
            c = np.where(b == 5, 3, b)
            q = kind * 6400 + ((can[i1] * 5 + c[k1]) * 80)[src] + (can[i0] * 5 + c[k0])[dst]
            c = count[q]
            e = np.repeat(np.arange(len(q)), c)
            q = np.arange(len(e)) + (start[q] - np.cumsum(c) + c)[e]
            self.alt, ent = alt[q], ent[q]                                          # ループごとの、対合しない塩基の書き分けと、その割合
            src, dst, size = src[e], dst[e], size[e]
        self.src, self.dst = src, dst
        if pairs is None and pad <= 11 and not set(self.first + B) - set(LETTERS):
            self.E = E = model.loops(self._number(i, k, CODE[_bytes(self.first)] if mixed else p, b, size), self._loop)
        else:
            self.E = E = np.array([model.loop(*self._loop(e)) for e in range(len(src))], float).reshape(-1, 4)
        t, q, bot = model.ends, np.where(p == 5, 3, p) if mixed else p, b[k]
        self.HL, self.SL = (t[0][bot, q[i0], b[k0]] if ends else t[0][bot, 6, 6]).T
        self.HR, self.SR = (t[1][bot, q[i1], b[k1]] if ends else t[1][bot, 6, 6]).T
        if mixed:
            share = SHARE[can[i]]
            E[:, 1] = E[:, 1] + ent + share[dst]
            self.SL += share
        self.H = E[:, 0] + E[:, 3] * cond.ln_na
        self._salt(P)
        self.Hi = model.init[0]
        self.Si = model.init[1] + cond.end_shift
        if mixed and self.nodes:                                  # 塩補正は GC 含量によるので、最もよく合う配列に合わせる
            self._salt(self.best(50.0).primer)

    def _number(self, i, k, p, b, size):
        """model.loops() の表を引くための、ループの番号。番号が同じなら、loop() の値は最後の1ビットまで同じになる。

        31250 x 大きさ + 15625 x 向き + 両端の塩基 (5進の6桁: 左の対の B、その内側の P と B、右の対の内側の P と B、右の対の B)。
        エネルギーは両端の塩基と大きさだけで決まる。3x3 だけは真ん中の塩基でも変わるので、大きさの代わりにその塩基を入れる。
        向きは、loop_key() の正規形で180度回るかどうか。足し算の順番が変わって、最後の1ビットが違うことがあるので区別する
        """
        src, dst, bot, k0 = self.src, self.dst, b[k], b[k - 1]
        alt = self.alt if self.mixed else (p[i + 1] * 25)[src] + p[i - 1][dst]
        out = (bot * 3125 + b[k + 1] * 125)[src] + (k0 * 5 + bot)[dst] + alt * 25 + size
        e = np.flatnonzero(size == 0)
        s = src[e]
        out[e] += 31250 * (p[i[s] + 2] * 5 + b[k[s] + 2])
        # 上の鎖と、逆から読んだ下の鎖の、文字の大小で向きが決まる。はじめの2文字で決まらないときだけ、残りを8進の数にして比べる
        e = np.flatnonzero((bot * 5 + k0)[dst] - (PAIR[bot] * 5)[src] == alt // 25)
        s, d = src[e], dst[e]
        l1, l2 = i[d] - i[s] - 1, k[d] - k[s] - 1
        c = np.concatenate((p[:-1] + 1, GAP, b[-2::-1] + 1, GAP))
        c = np.add.accumulate(np.ndarray((len(c) - 11, 10), np.int64, c, 16, (8, 8)) * DIGIT[2:], axis=1)       # [x, l-1] = 塩基 x+2 から l 文字
        x, y = c[i[s], l1 - 1], c[len(p) + 8 + len(b) - k[d], l2 - 1]
        if self.mixed:
            x = x + (alt[e] % 25 - p[i[d] - 1]) * DIGIT[l1] + (PAIR[bot[d]] - p[i[d]]) * DIGIT[l1 + 1]
        out[e] += (x > y) * 15625
        return out

    def _loop(self, e):
        """e 番目のループを、loop_key() や model.loop() の引数の形にしたもの"""
        (i, k), (i2, k2), B = self.nodes[self.src[e]], self.nodes[self.dst[e]], self.B
        l1 = self.first[i + 1:i2]
        if self.mixed and l1:
            a, b = (LETTERS[x] for x in divmod(int(self.alt[e]), 25))
            l1 = a + l1[1:-1] + b if len(l1) > 1 else a
        return COMP.get(B[k], B[k]), l1, COMP.get(B[k2], B[k2]), B[k], B[k + 1:k2], B[k2]

    def _salt(self, seq):
        self.shift = self.cond.shift(seq)
        self.S = self.E[:, 1] + self.E[:, 2] * self.shift
        self._low, self._prob, self._show = {}, (None, None), None          # 覚えておく途中の結果

    @cached_property
    def stackH(self):
        """dG の h に対する微分に使う"""
        return np.where(self.E[:, 2] == self.E[:, 0], self.shift, 0.0)

    @cached_property
    def blocks(self):
        """同じ i2 の対はまとめて計算できる -> [(対の番号の範囲 q0:q1, そこへ来るループの範囲 a:b, その中で行き先が変わる所), ...]"""
        cut, top = (np.flatnonzero(np.concatenate(([True], x[1:] != x[:-1]))[:len(x)]) for x in (self.row, self.dst))
        q = [*cut.tolist(), len(self.row)]
        a = np.searchsorted(self.dst, q)
        t = np.searchsorted(top, a)
        top = top - np.repeat(a[:-1], t[1:] - t[:-1])
        a, t = a.tolist(), t.tolist()
        return [(q[x], q[x + 1], a[x], a[x + 1], top[t[x]:t[x + 1]]) for x in range(len(cut))]

    # ------------------------------------------------------------------ 分配関数
    def _T(self, T_C):
        return T_C + T0 + self.cond.tm_shift            # 変性剤は「温度が上がったのと同じ」とみなす

    def _forward(self, T):
        rt = R * T
        with np.errstate(over="ignore"):                          # 長い配列を低温で計算すると無限大になる (結合割合 100 % として扱われる)
            w = np.exp(-(self.H - T * self.S) / rt)
            z = np.exp(-(self.HL - T * self.SL) / rt)
        for q0, q1, a, b, _ in self.blocks:
            if b > a:
                z[q0:q1] += np.bincount(self.dst[a:b] - q0, z[self.src[a:b]] * w[a:b], minlength=q1 - q0)
        return z, w

    def _backward(self, w, end):
        b = end.copy()
        for _, _, a, e, _ in reversed(self.blocks):
            if e > a:
                np.add.at(b, self.src[a:e], b[self.dst[a:e]] * w[a:e])
        return b

    def _right(self, T, three_prime=0):
        e = np.exp(-(self.HR - T * self.SR) / (R * T))
        return e * (self.row == len(self.P) - 1) if three_prime else e

    def lnK(self, T_C, three_prime=False):
        """会合定数の対数 (1/M)。three_prime=True ならプライマー3'末端の塩基が対合した構造だけ。"""
        T = self._T(T_C)
        if not self.nodes:
            return -math.inf
        tot = float((self._forward(T)[0] * self._right(T, three_prime)).sum())
        return math.log(tot) - (self.Hi - T * self.Si) / (R * T) if tot > 0 else -math.inf

    def dG(self, T_C):
        """全構造をまとめた会合の自由エネルギー (kcal/mol, 1 M 標準状態)。"""
        return -R * self._T(T_C) * self.lnK(T_C)

    def edge_probabilities(self, T_C):
        """-> (各ループができている確率, 左端になる確率, 右端になる確率, 各塩基対ができている確率)"""
        return self._probabilities(T_C)[:4]

    def _probabilities(self, T_C):
        """-> (edge_probabilities() の4つ, 全構造の平均 dH, 結合の dG)。最後に計算した温度のものを覚えておく"""
        if self._prob[0] != T_C:
            T = self._T(T_C)
            f, w = self._forward(T)
            e = self._right(T)
            b = self._backward(w, e)
            Z = float((f * e).sum())
            pe, pl, pr = f[self.src] * w * b[self.dst] / Z, np.exp(-(self.HL - T * self.SL) / (R * T)) * b / Z, f * e / Z
            self._prob = T_C, (pe, pl, pr, f * b / Z, float(pe @ self.H + pl @ self.HL + pr @ self.HR + self.Hi),
                               -R * T * ((math.log(Z) if Z else -math.inf) - (self.Hi - T * self.Si) / (R * T)))
        return self._prob[1]

    def enthalpy(self, T_C):
        """その温度での全構造の平均 dH (van't Hoff、kcal/mol)"""
        return self._probabilities(T_C)[4]

    # ------------------------------------------------------------------ Tm
    def tm(self, conc_eff, three_prime=False):
        """K(T) * conc_eff = 1 となる温度 (C)。結合しないときは -inf。

        プライマー大過剰なら conc_eff = [プライマー] - [鋳型]/2、2本が等量なら 合計/4。
        """
        lc = math.log(conc_eff)
        return falling_root(lambda t: self.lnK(t, three_prime) + lc, 55.0, lo=-95.0, tol=1e-4) if self.nodes else -math.inf

    def bound(self, T_C, conc_eff):
        """プライマー過剰のとき (結合した鋳型の割合, 3'末端まで対合した割合)"""
        return bound(self.lnK(T_C), self.lnK(T_C, True), conc_eff)

    # ------------------------------------------------------------------ 最安定構造
    def _viterbi(self, T, first=None):
        """-> (その対だけの構造の dG, その対を右端とする最も安定な構造の dG, 各ループの dG)。右端と会合の項は含まない。同じ温度で何度も使うので、覚えておく。

        first を与えると、プライマーのその番号の塩基から始まる構造だけを数える。
        """
        if (T, first) not in self._low:
            g, start = self.H - T * self.S, self.HL - T * self.SL
            if first is not None:
                start = np.where(self.row == first, start, np.inf)
            c = start.copy()
            for _, _, a, b, top in self.blocks:
                if b > a:
                    to = self.dst[a:b][top]
                    c[to] = np.minimum(c[to], np.minimum.reduceat(c[self.src[a:b]] + g[a:b], top))
            if len(self._low) > 3:
                self._low.pop(next(iter(self._low)))
            self._low[T, first] = start, c, g
        return self._low[T, first]

    def best(self, T_C, first=None, last=None):
        """最も安定な構造。first / last を与えると、プライマーのその番号の塩基が、最初 / 最後の対になるものの中で選ぶ。なければ None。"""
        if not self.nodes:
            return None
        T = self._T(T_C)
        start, c, g = self._viterbi(T, first)
        tot = c + self.HR - T * self.SR
        if last is not None:
            tot = np.where(self.row == last, tot, np.inf)
        q = int(tot.argmin())
        if not math.isfinite(tot[q]):
            return None
        # 各対へ来る最もよいループ。同じ dG のものが並ぶときは、番号の小さいものを使う (辞書には後から入れたものが残る)
        e = np.flatnonzero(c[self.src] + g == np.where(c < start, c, np.nan)[self.dst])[::-1]
        return self._trace(q, dict(zip(self.dst[e].tolist(), zip(self.src[e].tolist(), e.tolist()))), float(tot[q] + self.Hi - T * self.Si))

    def _near(self, T, within, stop=0):
        """最安定構造より within (kcal/mol) 以上不安定な構造にしか出てこない対とループを除く。stop 番より手前の対へ来るループは調べない。どれも番号の小さい順
        -> ({左端になれる対: その対だけの構造の dG}, [(手前の対, 次の対, dG, ループの番号), ...], [(右端になれる対, 右端の項の H, T*S), ...])"""
        (start, c, g), a, lim = self._viterbi(T), int(np.searchsorted(self.dst, stop)), within + 1e-6
        src, dst, g, SR = self.src[a:], self.dst[a:], g[a:], T * self.SR
        tot = c + self.HR - SR
        tot -= tot.min()
        x = c[src] + g - c[dst]                                   # そのループを通ると、手前までで最もよい構造より、どれだけ不安定になるか
        e = np.flatnonzero(x < lim)
        at = np.searchsorted(dst[e], np.arange(stop, len(c) + 1)).tolist()                  # 対 q へ来るループは e[at[q - stop]:at[q - stop + 1]]
        far, loops, first = tot.tolist(), [], []                                            # far = その対を通る最も安定な構造と、最安定構造の差
        x, p, g, e, start, c = map(memoryview, (x[e], src[e], g[e], e + a, start, c))       # 見るのは一部だけなので、リストに直さずに読む
        for q in range(len(far) - 1, stop - 1, -1):
            f = far[q]
            if f < lim:
                for j in range(at[q - stop + 1] - 1, at[q - stop] - 1, -1):
                    y = x[j] + f
                    if y < lim:
                        loops.append((p[j], q, g[j], e[j]))
                        if y < far[p[j]]:
                            far[p[j]] = y
                if start[q] - c[q] + f < lim:
                    first.append((q, start[q]))
        end = np.flatnonzero(tot < lim)
        return dict(reversed(first)), loops[::-1], list(zip(end.tolist(), self.HR[end].tolist(), SR[end].tolist()))

    def tidy(self, T_C, within):
        """最安定構造からのエネルギーの差が within (kcal/mol) より小さい構造のうち、欠陥の塩基数 (ミスマッチ + ギャップ + 末端の不対合) が最も少ないもの。
        同じ数なら、ギャップの塩基数の少ないもの、それも同じなら安定なもの。調べるのは、最初の対と最後の対の位置の組ごとに、最も安定な構造。位置は、
        最安定構造のものと、プライマーの端から3塩基以内と、向かい合う塩基がある範囲の端から2塩基以内 (鋳型が部位の途中で切れているとき)"""
        T, nd, n, odd = self._T(T_C), self.nodes, len(self.P), []
        start, loops, ends = self._near(T, within)
        for p, q, _, _ in loops:                                  # ループの中の、欠陥の塩基数 x 1000 + ギャップの塩基数
            a, b = nd[q][0] - nd[p][0], nd[q][1] - nd[p][1]
            odd.append(0 if a == b == 1 else 1000 * max(a, b) - 1000 + abs(a - b))

        def search(first):
            """プライマーの first 番の塩基から始まる構造 -> {最後の対の位置: (欠陥の数, 右端と会合の項を除く dG, 最後の対)}, たどるための辞書"""
            c, back, top = {q: x for q, x in start.items() if first is None or nd[q][0] == first}, {}, {}
            bad = {q: 1000 * nd[q][0] for q in c}
            for (p, q, g, e), o in zip(loops, odd):               # 同じエネルギーなら、番号の小さいループを残す
                if p in c:
                    x = c[p] + g
                    if q not in c or x < c[q]:
                        c[q], back[q], bad[q] = x, (p, e), bad[p] + o
            for q, h, s in ends:
                if q in c:
                    x, i = c[q] + h - s, nd[q][0]
                    if i not in top or x < top[i][1]:
                        top[i] = bad[q] + 1000 * (n - 1 - i), x, q
            if top:
                top[None] = min(top.values(), key=lambda v: v[1:])
            return top, back

        top, back = search(None)
        o, low, q = top[None]
        best = o, low + self.Hi - T * self.Si, q, back
        least = {q: 1000 * (n - 1 - nd[q][0]) for q, _, _ in ends}                      # その対から右端までの、欠陥の数の下限
        for (p, q, _, _), o in zip(reversed(loops), reversed(odd)):
            least[p] = min(least.get(p, math.inf), least[q] + o)
        if min(1000 * nd[q][0] + least[q] for q in start) < best[0]:                    # 最安定構造より欠陥の少ない構造がありうるときだけ、全部の組を調べる
            (i0, k0), (i1, k1), seen = self._trace(best[2], back, 0.0).pairs[0], nd[best[2]], set()
            lo, hi = max(0, i0 - k0), min(n - 1, i1 + len(self.B) - 1 - k1)
            for first in dict.fromkeys((None, 0, 1, 2, lo, lo + 1)):
                top, back = search(first)
                for last in dict.fromkeys((None, n - 1, n - 2, n - 3, hi, hi - 1)):
                    o, x, q = top.get(last, (0, math.inf, 0))
                    if x < low + within and (q, round(x, 9)) not in seen:
                        seen.add((q, round(x, 9)))
                        G = x + self.Hi - T * self.Si
                        if (o, G) < best[:2]:
                            best = o, G, q, back
        return self._trace(best[2], best[3], best[1])

    def _trace(self, q, back, G):
        """back = {対: (手前の対, ループの番号)} をたどって、対 q で終わる構造を作る"""
        path, edges = [q], []
        while q in back:
            q, e = back[q]
            path.append(q)
            edges.append(e)
        pairs, edges = [self.nodes[p] for p in reversed(path)], edges[::-1]
        return Structure(pairs, G, self._spell(pairs, edges) if self.mixed else self.P, (q, edges, path[0]), self.B, self.model)

    def at(self, s, T_C):
        """構造 s の、温度 T_C での dG"""
        T, (a, e, b) = self._T(T_C), s.path
        return float(self.HL[a] + self.H[e].sum() + self.HR[b] + self.Hi - T * (self.SL[a] + self.S[e].sum() + self.SR[b] + self.Si))

    def _spell(self, pairs, edges):
        """混合塩基を、構造 pairs で使っている塩基に置き換えたプライマーの配列"""
        s, (i0, k0), (i1, k1) = list(self.P), pairs[0], pairs[-1]
        for q in range(len(s)):                                   # 両端の対合していない部分: 向かいの塩基に合うものがあれば選ぶ
            k = k0 + q - i0 if q < i0 else k1 + q - i1
            x = COMP.get(self.B[k]) if 0 <= k < len(self.B) else None
            s[q] = x if x and x in IUPAC[s[q]] else IUPAC[s[q]][0]
        for e, (i, _) in zip(edges, pairs):
            l1 = self._loop(e)[1]
            s[i + 1:i + 1 + len(l1)] = l1
        for i, k in pairs:
            s[i] = COMP[self.B[k]]
        return "".join(s)

    # ------------------------------------------------------------------ パラメータに対する微分
    def tm_gradient(self, T_C):
        """Tm の、各パラメータに対する微分 {(特徴量名, 'g' または 'h'): C per kcal/mol}"""
        slope, t, loops, pe, u = self.sensitivity(T_C)
        out = {}
        for (a, b), p, v in zip(loops, pe.tolist(), u.tolist()):
            for name, cg, ch in loop_features(*loop_key(a[0], a[1:-1], a[-1], b[0], b[1:-1], b[-1]), self.model.wc)[0]:
                out[name, "g"] = out.get((name, "g"), 0.0) - p * cg * t / slope
                out[name, "h"] = out.get((name, "h"), 0.0) - p * ch * v / slope
        return out

    def sensitivity(self, T_C):
        """Tm = T_C の、パラメータに対する微分を計算する材料。1つの特徴量が、55 C の dG に係数 cg、dH に係数 ch で入っているループでは、Tm の微分は
        -pe * cg * t / slope と -pe * ch * u / slope。-> (slope, t, できている確率が 1e-5 より大きいループ [(P の区間, B の区間), ...], pe, u)"""
        T, (pe, _, _, _, H, G) = self._T(T_C), self._probabilities(T_C)
        slope, t, P, B, nd = (G - H) / T - G / T, T / TREF, self.P, self.B, self.nodes          # slope = d(G - RT ln c)/dT。Tm では G = RT ln c
        e = np.flatnonzero(pe > 1e-5)
        loops = [(P[i:i2 + 1], B[k:k2 + 1]) for (i, k), (i2, k2) in ((nd[p], nd[q]) for p, q in zip(self.src[e].tolist(), self.dst[e].tolist()))]
        return slope, t, loops, pe[e], 1 - t - T * self.stackH[e]


def draw(primer, bottom3to5, pairs, flank=2):
    """整列図 (3行)。| は対合、x はミスマッチ、空白はギャップまたは不対。小文字は対合していない塩基。鋳型のはみ出しは flank 塩基まで描く。"""
    if not pairs:
        return "(結合なし)"
    i0, k0 = pairs[0]
    cut = max(0, k0 - i0 - flank)
    lead = max(i0, k0 - cut)
    top = primer[:i0].lower().rjust(lead)
    bot = bottom3to5[cut:k0].lower().rjust(lead)
    mid = " " * lead
    i, k = i0 - 1, k0 - 1
    for i2, k2 in pairs:
        if i2 - i > 1 or k2 - k > 1:
            a, b = primer[i + 1:i2], bottom3to5[k + 1:k2]
            w = max(len(a), len(b))
            top += a.ljust(w, "-").lower()
            bot += b.ljust(w, "-").lower()
            mid += ("x" * min(len(a), len(b))).ljust(w)
        top += primer[i2]
        bot += bottom3to5[k2]
        mid += "|"
        i, k = i2, k2
    ta = primer[i + 1:]
    tb = bottom3to5[k + 1:k + 1 + len(ta) + flank]
    w = max(len(ta), len(tb))
    return f"5'-{top + ta.lower().ljust(w)}-3'\n   {mid}\n3'-{bot + tb.lower().ljust(w)}-5'"


HAIRPIN_LOOP = {3: 3.5, 4: 3.5, 5: 3.3, 6: 4.0, 7: 4.2, 8: 4.3, 9: 4.5, 10: 4.6, 12: 5.0, 14: 5.1, 16: 5.3, 18: 5.5, 20: 5.7, 25: 6.1, 30: 6.3}


def hairpin_loop(n):
    """ヘアピンループの長さの項 (kcal/mol, 37 C・1 M NaCl、SantaLucia & Hicks 2004)"""
    if n > 30:
        return 6.3 + 2.44 * R * 310.15 * math.log(n / 30.0)
    ks = sorted(HAIRPIN_LOOP)
    return float(np.interp(n, ks, [HAIRPIN_LOOP[k] for k in ks]))


def hairpin_fix(n, closing, first, last):
    """ヘアピンループの補正 (kcal/mol, 37 C)。上の一般則に足す。n = ループの塩基数、closing = ループを閉じる対の 5' 側の塩基、
    first, last = ループの両端の塩基。どれも配列で、塩基は番号。

    紫外融解の実測 (Ke 2025 の公開データ、約70配列) と、自分で折りたたむ 19-mer を含む二重鎖 (Oliveira 2020) に合わせた値。
    一般則は GAAA のような特別に安定なループには合うが、ふつうの4塩基以上のループは安定に見積もりすぎる。
    """
    a, c, g = map(LETTERS.index, "ACG")
    return np.where(n == 3, np.where(closing == c, -0.7, 0.2), np.where(n == 4, np.where((first == g) & (last == a), -0.3, 1.0), 0.6))


@lru_cache(None)
def _hairpin_loops(n):
    return np.array([hairpin_loop(x) for x in range(n)])


class Hairpin(Duplex):
    """1本の鎖 (5'->3') が自分で折りたたむ構造 (枝分かれのないもの) の分配関数。

    lnK(T) は「開いた状態」に対する折りたたみの平衡定数の対数。
    """

    def __init__(self, seq, model, cond, max_loop=8, max_bulge=4):
        n, p = len(seq), CODE[_bytes(seq)[:-1]]
        x = np.arange(n)
        nodes = np.argwhere((BIT[p][:, None] & WANT[p[::-1]] != 0) & (x[:, None] + x < n - 4))      # ループは3塩基以上
        super().__init__(seq, seq[::-1], model, cond, max_loop=max_loop, max_bulge=max_bulge, nodes=nodes)
        i, k = nodes.T
        j = n - 1 - k
        size = j - i - 1
        h, s = model.ends[1][p[j], 6, 6].T                      # 末端 A-T の項。3塩基ループはこれだけ、4塩基以上はこれの代わりに閉じ対の内側の末端ミスマッチ
        self.HR[:] = np.where(size == 3, h, self.HR - h)
        self.SR[:] = np.where(size == 3, s, self.SR - s) - (_hairpin_loops(n)[size] + hairpin_fix(size, p[i], p[i + 1], p[j - 1])) / 310.15
        self.Hi = self.Si = 0.0

    def penalty(self, T_C):
        """折りたたみのぶん、相手との会合が弱まる量 RT ln(1 + K) (kcal/mol)。

        K は最安定の折りたたみ構造だけで計算する。1〜2塩基対だけの弱い構造を全部足すと、
        「ほどけた状態」にもともと含まれる揺らぎを二重に数えてしまい、実測と合わなくなる。
        """
        rt = R * self._T(T_C)
        return rt * float(np.logaddexp(0.0, -self._lowest(T_C) / rt)) if self.nodes else 0.0

    def _lowest(self, T_C):
        """最安定の折りたたみ構造の dG (kcal/mol)"""
        T = self._T(T_C)
        return float((self._viterbi(T)[1] + self.HR - T * self.SR).min())

    def tm(self):
        """最安定の折りたたみ構造がほどける温度 (C)"""
        return falling_root(lambda t: -self._lowest(t), 40.0, lo=-80.0) if self.nodes else -math.inf
