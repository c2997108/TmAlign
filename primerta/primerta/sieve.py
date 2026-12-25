"""見込みのない部位をふるい落とすための、二重鎖の結合の強さの計算。

鋳型から見つけた候補のほとんどは、最もよく結合する部位ではない。それを確かめるだけなら、部位ごとに Duplex を作らなくても、たくさんの部位の
分配関数をまとめて計算すればよい。求めるのは、折りたたみを差し引く前の、二重鎖だけの dG の下限 (本当の結合は、これより強くならない)。
"""
from __future__ import annotations

import math

import numpy as np

from .energy import LETTERS, TREF
from .hybrid import CODE, PAIR, SETS, SIZE, T0, WANT, R
from .motifs import COMP, IUPAC

MAX_LOOP, MAX_BULGE = 10, 6                                             # Duplex の既定と同じ
Z = MAX_LOOP + 1
FACE = PAIR[CODE]                                                       # 部位の文字 -> 向かい合う鎖の塩基の番号 (hybrid.CODE と同じ番号)
N, OTHER = LETTERS.index("N"), 5

# 手前の対の位置は、プライマー側で間に入る塩基の数 v1 ごとに、11 ビットの並び (上の桁から順に、鋳型側で間に入る塩基の数 v2 = 0-10) で表す
COUNT = np.array([bin(x).count("1") for x in range(1 << Z)])
START = np.cumsum(COUNT) - COUNT
LIST = np.array([Z - 1 - q for x in range(1 << Z) for q in range(Z) if x >> q & 1])
_bits = lambda v: sum(1 << Z - 1 - x for x in v)
OUTER = np.array([_bits(range(MAX_BULGE + 1) if a == 0 else range(a <= MAX_BULGE)) for a in range(Z)], np.uint64)       # v1 ごとの、v2 の範囲。片側だけに塩基が入るもの
INNER = np.array([_bits(range(1, Z - a) if a else ()) for a in range(Z)], np.uint64)                                    # 両側に入るもの
KIND = np.array([(a + b) * (a + b + 1) // 2 + a if a + b <= MAX_LOOP else 0 for a in range(Z) for b in range(Z)])       # (v1, v2) の番号 0-65
THREE = KIND[3 * Z + 3]                                                 # 3x3 だけは、鋳型側の真ん中の塩基も効くので、その塩基ごとに 66-70 とする
KINDS = 71


class Sieve:
    """1本のプライマーについての表と計算。混合塩基がなければ、値は Duplex.dG と同じ。混合塩基があるときは、塩補正を最も強くなる GC 含量で計算し、ループの
    エネルギーも温度の一次式で下から押さえるので、それより低い (強い) 値になる。"""
    LOW, HIGH = 20.0, 80.0                                              # 混合塩基があるときに計算できる温度の範囲 (C)

    def __init__(self, primer, model, cond):
        P, n = primer, len(primer)
        self.P, self.model, self.cond, self.mixed = P, model, cond, any(c not in COMP for c in P)
        self.can = SETS[[ord(c) for c in P]]                            # 入りうる塩基の集合
        self.shift = min(cond._terms(sum(f(b in "GC" for b in IUPAC[c]) for c in P) / n)[0] for f in (all, any))
        self.loops = np.full((n * KINDS * 25 * (25 if self.mixed else 1), 2), np.nan)          # ループの (dH, dS/R)。初めて出てきたときに計算する
        near = [6, *(int(CODE[ord(c)]) if c in COMP else N for c in P), 6]
        self.ends = [np.concatenate([model.ends[side][:5, k] for k in near[2 * side:][:n]]).reshape(-1, 2) / [1.0, R] for side in (0, 1)]       # [プライマーの位置, 対の塩基, 隣の塩基]
        self.ends[0][:, 1] -= np.repeat(np.log(SIZE[self.can]), 5 * 7)

    def dG(self, sites, T_C):
        """sites = プライマーと同じ向きの配列 (両隣の塩基も付けたもの)、T_C = 部位ごとの温度 -> 配列。計算できない部位では -inf"""
        T_C, out = np.asarray(T_C, float), np.full(len(sites), -math.inf)
        use = [q for q, s in enumerate(sites) if len(s) <= 62]          # 1か所を 64 ビットに収める
        for a in range(0, len(use), 32):                                # 一度に多すぎると、キャッシュからあふれて遅くなる
            q = use[a:a + 32]
            out[q] = self._dG([sites[x] for x in q], T_C[q])
        return out

    def _dG(self, sites, T_C):
        n, W = len(self.can), len(sites)
        row = 64 * W                                                    # 位置の番号 = 部位の番号 x 64 + 部位の中の位置 (1 から)。両端は「塩基なし」
        b = FACE[np.frombuffer("".join("\0" + s.ljust(63, "\0") for s in sites).encode("ascii", "replace"), np.uint8)]
        odd = np.bincount(np.flatnonzero(b == OTHER) >> 6, minlength=W) > 0      # 鋳型の R や Y などは、扱えない
        b[b == OTHER] = N
        want, can = WANT[b], np.append(self.can, 0)
        pair = (can[:n, None] & want) != 0
        free = pair.copy()                                              # 次の塩基どうしが必ず対になるなら、そこからは内部ループを始めない (Duplex と同じ規則)
        free[:, :-1] &= (can[1:, None] & ~want[1:]) != 0
        g = np.zeros((2, (n + Z) * W), np.uint64)
        g[0, Z * W:], g[1, Z * W:] = (np.packbits(x, bitorder="little").view(np.uint64) for x in (pair, free))
        node = np.flatnonzero(pair)
        i = np.repeat(np.arange(n), pair.sum(1))
        at = node - i * row
        w = at >> 6
        # 対ごとに、手前の対になれるもの -> v1 ごとの 11 ビットの並び
        q, s = (i * W + w)[:, None] + W * np.arange(Z - 1, -1, -1), (64 - (at & 63)).astype(np.uint64)[:, None]
        x, y = (((v.take(q) << s) >> np.uint64(64 - Z)) & m for v, m in zip(g, (OUTER, INNER)))
        y[(can[i - 1] & ~want[at - 1]) == 0] = 0                        # 1つ手前の塩基どうしが必ず対になるなら、そこで内部ループは終わらない
        x = (x | y).view(np.int64).ravel()
        e = np.flatnonzero(x)
        x = x[e]
        to = e // Z                                                     # 行き先の対
        v1, c = e - to * Z, COUNT.take(x)
        first = np.cumsum(c) - c
        r = np.repeat(np.arange(len(e)), c)
        v2 = LIST.take(np.arange(len(r)) + (START.take(x) - first).take(r))
        # ループの種類の番号
        pos = at.take(to).take(r) - v2                                  # 手前の対の、次の位置
        kind = KIND.take((v1 * Z).take(r) + v2)
        k = np.flatnonzero(kind == THREE)
        kind[k] = 66 + b[pos[k] + 1]
        key = i * KINDS * 25 + b[at - 1]
        if self.mixed:
            key = (key * 25 + b[at] * 5).take(to).take(r) + b.take(pos - 1) + 25 * (b.take(pos) * 5 + 25 * kind)
        else:
            key = key.take(to).take(r) + b.take(pos) * 5 + 25 * kind
        E = self.loops.take(key, 0)
        new = np.flatnonzero(np.isnan(E[:, 0]))
        if len(new):
            new = new[np.unique(key[new], return_index=True)[1]]
            q = to[r[new]]
            self.loops[key[new]] = self._loops(i[q], v1[r[new]], v2[new], b, pos[new])
            E = self.loops.take(key, 0)
        # 分配関数。z[位置] = その対で終わる構造の重みの和
        T = T_C + T0 + self.cond.tm_shift
        rt = 1.0 / (R * T)
        at7, rn = (i * 5 + b[at]) * 7, rt[w]
        l, h = self.ends[0].take(at7 + b[at - 1], 0), self.ends[1].take(at7 + b[at + 1], 0)
        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            f = np.exp(E[:, 1] - E[:, 0] * rn.take(to).take(r))
            z = np.zeros(n * row)
            z[node] = np.exp(l[:, 1] - l[:, 0] * rn)
            src = (node.take(to) - (v1 + 1) * row).take(r) - v2 - 1
            new = np.flatnonzero(np.diff(to, prepend=-1))               # 行き先が変わる所
            top, begin = node[to[new]], first[new]
            cut = np.searchsorted(top, np.arange(n + 1) * row).tolist()
            begin = np.append(begin, len(r))
            for x, y in zip(cut, cut[1:]):
                if y > x:
                    a, e = begin[x], begin[y]
                    z[top[x:y]] += np.add.reduceat(z.take(src[a:e]) * f[a:e], begin[x:y] - a)
            K = np.bincount(w, z[node] * np.exp(h[:, 1] - h[:, 0] * rn), W)
            out = self.model.init[0] - T * (self.model.init[1] + self.cond.end_shift) - R * T * np.log(K)
        return np.where(odd | np.isnan(out) | (self.mixed & ((T_C < self.LOW) | (T_C > self.HIGH))), -math.inf, out)

    def _loops(self, i2, v1, v2, b, k):
        """ループの (dH, dS/R)。プライマーの i2 番目の対と、その v1 塩基手前の対の間。b[k:k + v2] = 向かい合う鎖の、対合しない塩基。
        プライマー側の対合しない塩基に混合塩基があれば、Duplex と同じように両端だけを書き分け (u, w)、1つにまとめる"""
        base, z = np.array([LETTERS.index(c) for c in "ACGT"]), np.arange(16)
        u, w = base[z // 4], base[z % 4]
        one, two, x, y = self.can[i2 - v1], self.can[i2 - 1], b[k - 1], b[k + v2]
        first, last, m1, m2 = b[k][:, None], b[k + v2 - 1][:, None], v1[:, None], v2[:, None]
        ok = np.where(m1 == 0, z == 0, (one[:, None] >> z // 4 & two[:, None] >> z % 4 & 1 > 0) & ((m1 > 1) | (u == w)))
        ok &= (m1 == 0) | (m2 == 0) | (PAIR[u] != first) & (PAIR[w] != last)                     # 端が対になれるのに開いているものは、数えない
        steps, rest, salt = self.model._wide                            # 1x1・2x2・3x3 より大きい内部ループは、まとめて計算する
        size = 25 + KIND[v1 * Z + v2]
        wide = (salt[size, 0] != 0.0) & (v1 > 0) & (v2 > 0)
        G, H = np.moveaxis(steps[0][x[:, None], u, first] + steps[1][y[:, None], w, last] + rest[size].sum(1)[:, None], 2, 0)
        E = np.stack((H + salt[size, 1, None] * self.cond.ln_na, ((H - G) / TREF + salt[size, 0, None] * self.shift) / R), 2)
        for q, z in np.argwhere(ok & ~wide[:, None]).tolist():
            n, l1 = int(v1[q]), ""
            if n:
                l1 = [IUPAC[c][0] for c in self.P[i2[q] - n:i2[q]]]
                l1[0], l1[-1] = LETTERS[u[z]], LETTERS[w[z]]
            p, r = LETTERS[x[q]], LETTERS[y[q]]
            h, s, hs, na = self.model.loop(COMP[p], "".join(l1), COMP[r], p, "".join(LETTERS[c] for c in b[k[q]:k[q] + v2[q]]), r)
            E[q, z] = h + na * self.cond.ln_na, (s + hs * self.shift) / R
        E[..., 1] -= np.log(SIZE[self.can[i2]] * np.where(v1 > 0, SIZE[one], 1) * np.where(v1 > 1, SIZE[two], 1))[:, None]
        # 書き分けたものをまとめた自由エネルギーは、温度について上に凸。2つの温度での値を結ぶ直線は、その間で、本当の値より高くならない
        T = np.array([self.LOW, self.HIGH]) + T0 + self.cond.tm_shift
        n = ok.sum(1)
        g = -R * T * np.log((np.exp(E[..., 1, None] - E[..., :1] / (R * T)) * ok[..., None]).sum(1) + (n == 0)[:, None])
        slope = (g[:, 0] - g[:, 1]) / (T[1] - T[0])
        line = np.stack((g[:, 0] + T[0] * slope, slope / R), 1)
        return np.where(n[:, None] == 1, (E * ok[..., None]).sum(1), np.where(n[:, None] > 0, line, [1e6, 0.0]))
