"""たくさんの二重鎖を1つの配列につないで、それぞれ別の温度で、まとめて計算する。

1つずつの計算 (hybrid.py) は、行ごとに numpy を呼ぶ手間がほとんどなので、64 個つなぐと1個あたりの時間が約8分の1になる。
"""
from __future__ import annotations

import copy

import numpy as np

from .hybrid import R

CHUNK = 16384                   # 一度に指数を計算するループの数。CPU のキャッシュに収まる量


class Pile:
    """同じ溶液条件の Duplex (か Hairpin) を並べたもの。q は二重鎖の番号の列 (小さい順、重複なし)、T_C はそれぞれの温度の列。
    どの値も、1つずつ計算したものと同じ"""

    def __init__(self, ds):
        cat = lambda k: np.concatenate([getattr(d, k) for d in ds])
        n = np.array([len(d.row) for d in ds])
        self.ds, self.part, self.row, self.of = ds, None, cat("row"), np.repeat(np.arange(len(ds)), n)      # 塩基対ごとの、行と、二重鎖の番号
        self.ends = [cat("HL"), cat("SL") / R, cat("HR"), cat("SR") / R]
        self.come = np.concatenate([np.bincount(d.dst, minlength=len(d.row)) for d in ds])                  # 各塩基対へ来るループの数
        to, top = self._order()
        # ループを行の順に並べる。同じ塩基対へ来るループの順番は変えないので、足し算の順番も1つずつのときと同じ
        o = np.arange(top[-1]) + np.repeat((np.cumsum(self.come) - self.come)[to] - top[:-1], self.come[to])
        src = np.concatenate([d.src + a for d, a in zip(ds, (np.cumsum(n) - n).tolist())])
        self.loops = [cat("H")[o], cat("S")[o] / R, src[o]]
        self._plan(to, top)

    def _order(self):
        """-> (ループの行き先になる塩基対を、行の順に並べたもの, それぞれへ来るループの始まる位置)"""
        to = np.argsort(self.row.astype(np.uint16), kind="stable")
        to = to[self.come[to] > 0]
        return to, np.append(0, np.cumsum(self.come[to]))

    def _plan(self, to, top):
        """計算の手順 plan: CHUNK ごとの [ループの範囲 a, b, その中の行ごとの (範囲, 手前の対, 行き先が変わる所, 行き先)]"""
        n = np.bincount(self.of, minlength=len(self.ds))
        self.some = np.nonzero(n)[0]                                # 塩基対のある二重鎖と、その最初の対
        self.first = (np.cumsum(n) - n)[self.some]
        cut = np.append(np.nonzero(np.diff(self.row[to], prepend=-1))[0], len(to)).tolist()
        self.plan = []
        for i, j in zip(cut, cut[1:]):
            a, b = int(top[i]), int(top[j])
            if not self.plan or b - self.plan[-1][0] > CHUNK:
                self.plan.append([a, b, []])
            x = self.plan[-1]
            x[1] = b
            x[2].append((slice(a - x[0], b - x[0]), self.loops[2][a:b], top[i:j] - a, to[i:j]))

    def _take(self, q):
        """q 番目だけを残したもの"""
        new, on = copy.copy(self), np.zeros(len(self.ds), bool)
        on[q] = True
        v = on[self.of]
        e = np.nonzero(v[self.loops[2]])[0]
        h, s, src = (x[e] for x in self.loops)
        new.ds, new.part, new.of, new.loops = [self.ds[k] for k in q], None, (np.cumsum(on) - 1)[self.of[v]], [h, s, (np.cumsum(v) - 1)[src]]
        new.row, new.come, new.ends = self.row[v], self.come[v], [x[v] for x in self.ends]
        new._plan(*new._order())
        return new

    def closed(self):
        """プライマーの 3' 末端の塩基が対合した構造だけを数えるもの"""
        new, (hl, sl, hr, sr) = copy.copy(self), self.ends
        new.part, new.ends = None, [hl, sl, hr, np.where(self.row == len(self.ds[0].P) - 1, sr, -np.inf)]
        return new

    def _total(self, q, T_C, add):
        """全部の構造についての、exp(-dG/RT) の和 (add = np.add) か、-dG/RT の最大 (add = np.maximum)。会合の項は含まない"""
        n = len(self.ds)
        if 3 * len(q) <= n and n > 4:                               # 残りが減ったら、そこだけを並べ直して続ける
            if self.part is None or not self.part[0][q].all():
                on = np.zeros(n, bool)
                on[q] = True
                self.part = on, np.cumsum(on) - 1, self._take(q)
            return self.part[2]._total(self.part[1][q], T_C, add)
        x = np.ones(n)
        x[q] = 1.0 / (R * self.ds[0]._T(T_C))
        x, (hl, sl, hr, sr), (h, s, src) = x[self.of], self.ends, self.loops
        mul, exp = (np.multiply, np.exp) if add is np.add else (np.add, np.positive)
        z = exp(sl - hl * x)                                        # 各塩基対を右端とする構造についての値
        for a, b, rows in self.plan:
            w = exp(s[a:b] - h[a:b] * x[src[a:b]])
            for k, p, top, to in rows:
                z[to] = add(z[to], add.reduceat(mul(z[p], w[k]), top))
        out = np.full(n, 0.0 if add is np.add else -np.inf)
        out[self.some] = add.reduceat(mul(z, exp(sr - hr * x)), self.first)
        return out[q]

    def lnK(self, q, T_C):
        """Duplex.lnK"""
        d, T = self.ds[0], self.ds[0]._T(T_C)
        with np.errstate(over="ignore", divide="ignore"):
            return np.log(self._total(q, T_C, np.add)) - (d.Hi - T * d.Si) / (R * T)

    def dG(self, q, T_C):
        """Duplex.dG"""
        return -R * self.ds[0]._T(T_C) * self.lnK(q, T_C)

    def penalty(self, q, T_C):
        """Hairpin.penalty"""
        return R * self.ds[0]._T(T_C) * np.logaddexp(0.0, self._total(q, T_C, np.maximum))
