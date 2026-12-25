"""鋳型の中から、プライマーが結合しうる場所を高速に探す。

ミスマッチとギャップの損を「大きさだけで決まる平均値」に簡略化した動的計画法を、鋳型の全位置について
一括で計算する。ここで見つけた候補だけを hybrid.Duplex で正確に計算する。
"""
from __future__ import annotations

from bisect import bisect
from collections import deque

import numpy as np

from .motifs import BASES, COMP, IUPAC

BIT = {b: 1 << i for i, b in enumerate(BASES)}
MASK = {c: sum(BIT[b] for b in s) for c, s in IUPAC.items()}
_LUT = np.zeros(256, np.uint8)
for _c, _m in MASK.items():
    _LUT[ord(_c)] = _LUT[ord(_c.lower())] = 0 if _c == "N" else _m      # 鋳型の N は「合わない」とみなす
_REV = bytes(int(f"{x:04b}"[::-1], 2) for x in range(16)) + bytes(240)    # 相補の塩基の印は、4 bit の並びを逆にしたもの
_COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")

HALF = {c + 0xFEE0: c for c in range(0x21, 0x7F)}                       # 全角の英字と記号 -> 半角
MAX_A, MAX_B = 3, 3                                                     # 1か所のループで飛ばしてよい塩基の数
ROWS, PAD, BIG = MAX_A + 3, MAX_B + 1, np.float32(1e6)
SPAN = 40_000                                                           # 1回に計算する長さ。CPU のキャッシュに収まり、ミトコンドリアの両鎖が1回で済む


def encode(seq: str) -> np.ndarray:
    return np.frombuffer(seq.encode("ascii", "replace").translate(_LUT), np.uint8)


def clean(seq: str) -> str:
    """空白とギャップ記号を除き、大文字の DNA にする。全角の文字は半角として読む"""
    s = "".join(seq.translate(HALF).split()).replace("-", "").replace(".", "").upper().replace("U", "T")
    bad = sorted(set(s) - set(IUPAC))
    if bad:
        raise ValueError(f"使えない文字があります: {''.join(bad)} " + ("(イノシンは未対応です。N に替えると計算できますが、Tm は高めに出ます。README の「使う前に知っておくこと」を見てください)"
                                                                 if bad == ["I"] else "(修飾塩基は未対応)"))
    return s


def complement(seq: str) -> str:
    """相補の塩基 (並び順はそのまま)。混合塩基も扱う"""
    return seq.upper().replace("U", "T").translate(_COMP)


def revcomp(seq: str) -> str:
    return complement(seq)[::-1]


class Scanner:
    """1本のプライマー (IUPAC の混合塩基も可) の結合部位を探す。"""

    def __init__(self, primer: str, model, cond, T_C: float = 50.0):
        self.primer = primer
        T = T_C + 273.15
        d = cond.shift("ACGT")
        g = lambda e: e[0] - T * (e[1] + e[2] * d) + e[3] * cond.ln_na          # 段の自由エネルギー
        n = len(primer)
        self.stack = np.array([min(g(model.loop(x, "", y, COMP[x], "", COMP[y])) for x in IUPAC[primer[i]] for y in IUPAC[primer[i + 1]])
                               for i in range(n - 1)], np.float32)
        rng = np.random.default_rng(0)
        self.loop = {}
        for a in range(MAX_A + 1):
            for b in range(MAX_B + 1):
                if a == b == 0:
                    continue
                v = []
                for _ in range(24):
                    x, y = (BASES[k] for k in rng.integers(0, 4, 2))
                    l1 = "".join(BASES[k] for k in rng.integers(0, 4, a))
                    l2 = "".join(BASES[k] for k in rng.integers(0, 4, b))
                    v.append(g(model.loop(x, l1, y, COMP[x], l2, COMP[y])))
                self.loop[a, b] = float(np.quantile(v, 0.25))                   # 候補を取りこぼさないよう、やや甘く見積もる
        self.near = np.float32(self.loop[1, 1])                                 # 1塩基どうしのループ (ミスマッチ1つ) だけは、よく使うので別に扱う
        far = [(a, b, x) for (a, b), x in self.loop.items() if (a, b) != (1, 1)]
        self.a, self.b, self.cost = (np.array(x, d) for x, d in zip(zip(*far), (int, int, np.float32)))
        gain = np.append(np.minimum(self.stack, min(0.0, *self.loop.values())).astype(float), 0)[::-1].cumsum()[::-1]
        self.rest = np.append(gain, [np.inf] * (MAX_A + 1))[np.arange(1, n + 1)[:, None] + self.a]      # [行, ループ]: ループの先で、まだ下がりうる分

    def profile(self, code, t, work):
        """-> (鋳型の各位置を右端とする最良の構造の dG の概算, そのときのプライマー側の右端)。鋳型はプライマーと同じ向き。
        t より悪い所は、途中の計算を省くので正しくない。0 にして返す。work は使い回す作業用の配列"""
        n, L, W = len(self.primer), len(code), len(code) + 2 * PAD
        flat, tmp, hit = work[0][:ROWS * W], work[1][:L], work[2][:L]
        F = flat.reshape(ROWS, W)                                               # F[i % ROWS][k+PAD]: 対 (i, k) で終わる構造の最小 dG
        F[:] = 0
        F[:, :PAD] = BIG
        now, up1, up2, clear = ([x[p:q] for x in F] for p, q in ((PAD, -PAD), (PAD - 1, -PAD - 1), (PAD - 2, -PAD - 2), (PAD, W)))
        bad = {c: ((code & MASK[c]) == 0).astype(np.float32) * BIG for c in set(self.primer)}
        to = (np.arange(ROWS)[:, None] + 1 + self.a) % ROWS * W + PAD + 1 + self.b
        cut = np.maximum((np.minimum(0, t + 0.05 - self.rest) - self.cost).max(1), t).astype(np.float32)
        hits = []
        for i, c in enumerate(self.primer):
            f, r = now[i % ROWS], (i - 2) % ROWS
            if i:
                np.minimum(f, np.add(up1[(i - 1) % ROWS], self.stack[i - 1], out=tmp), out=f)
            if i > 1:
                np.minimum(f, np.add(up2[r], self.near, out=tmp), out=f)
            clear[r].fill(0)                                                    # もう使わないので、4つ先の行にする
            np.add(f, bad[c], out=f)
            k = np.less_equal(f, cut[i], out=hit).nonzero()[0]
            v = f[k]
            q = v <= t
            hits.append((v[q], k[q]))
            if len(k) * 16 < L + 5000:                                          # ふつうは1%ほどしかないので、そこからだけ、離れたループで続く先に入れておく
                np.minimum.at(flat, (to[i % ROWS, :, None] + k).ravel(), (self.cost[:, None] + v).ravel())
            else:
                for p, x in zip(to[i % ROWS].tolist(), self.cost):
                    np.minimum(flat[p:p + L], np.add(f, x, out=tmp), out=flat[p:p + L])
        i, (v, k) = np.repeat(np.arange(n), [len(v) for v, _ in hits]), map(np.concatenate, zip(*hits))
        best, arg = np.zeros(L, np.float32), np.zeros(L, np.int16)
        np.minimum.at(best, k, v)
        q = np.flatnonzero(v == best[k])[::-1]                                  # 同じ値の行がいくつもあれば、最初の行
        arg[k[q]] = i[q]
        return best, arg

    def pick(self, codes, top, margin, t, work):
        """search の結果。ただし、dG の概算が t より悪い場所は、ないものとする"""
        n = len(self.primer)
        gap = bytes(n + PAD)                                                    # 鎖の間は、ループで飛び越せず、近すぎる候補を除く範囲も届かない長さをあける
        code = np.frombuffer(gap.join([b"", *codes, b""]), np.uint8)
        start = np.cumsum([len(gap)] + [len(c) + len(gap) for c in codes[:-1]])
        best, arg = np.empty(len(code), np.float32), np.empty(len(code), np.int16)
        for s in range(0, len(code), SPAN):
            p = max(0, s - PAD * n)                                             # 右端の対から左へ、これより先の塩基は結果に影響しない
            for x, y in zip((best, arg), self.profile(code[p:s + SPAN], t, work)):
                x[s:s + SPAN] = y[s - p:]
        lim = np.minimum(-1.0, np.minimum.reduceat(best, start).astype(float) + margin).astype(np.float32)
        k = np.flatnonzero(best < 0)
        j = np.searchsorted(start, k, "right") - 1                              # 何番目の鎖か
        q = best[k] <= lim[j]
        k, j, bit = k[q], j[q], len(code).bit_length()
        edge = np.searchsorted(j, np.arange(len(codes) + 1)).tolist()
        # 鎖ごとに、良い順、同じなら左から並べる。負の float32 は、整数として読むと大小が逆になる
        k = np.sort(((j << 31) - best[k].view(np.int32) << bit) + k) & (1 << bit) - 1
        free, used, out, num = bytearray(b"\1") * len(code), bytes(n + 5), [], [0]
        for p, q in zip(edge, edge[1:]):
            for x in (y for a in range(p, q, 4096) for y in k[a:min(q, a + 4096)].tolist()):     # ふつうは初めの数百か所で足りる
                if free[x]:
                    out.append(x)
                    if len(out) == num[-1] + top:
                        break
                    y = x - arg.item(x) - 2                                     # プライマーの 5' 端がくる位置の、2つ手前
                    free[y:y + n + 5] = used
            num.append(len(out))
        k = np.array(out, np.int64)
        x = best[k], k - np.repeat(start, np.diff(num)), arg[k].astype(np.int64)
        return [tuple(y[p:q] for y in x) for p, q in zip(num, num[1:])]

    def search(self, codes, top, margin):
        """鎖 (プライマーと同じ向きに並べた、塩基の印) ごとの (dG の概算, 右端の対の鋳型側の位置, プライマー側の位置) の配列。
        良い順に top 個まで。近すぎる候補は1つにまとめる"""
        def need(v):                                                            # この鎖の結果を出すのに、dG がどこまでの場所を知る必要があったか
            return float(v[-1]) if len(v) == top else min(-1.0, float(v[0]) + margin) if len(v) else -1.0

        n, codes, out, last = len(self.primer), [c if len(c) > 3 else b"" for c in codes], [], deque(maxlen=8)
        end = np.cumsum([0] + [len(c) + n + PAD for c in codes]).tolist()
        L = min(SPAN, end[-1] + n + PAD) + PAD * n + 2 * PAD
        work = np.empty(ROWS * L, np.float32), np.empty(L, np.float32), np.empty(L, bool)
        while len(out) < len(codes):
            p = len(out)
            part = codes[p:max(p + 1, bisect(end, end[p] + SPAN - n - PAD) - 1)]
            if not last and len(part[0]) > SPAN:
                last.append(need(self.pick([part[0][:SPAN]], top, margin, -1.0, work)[0][0]))
            # dG がどこまでの場所を調べれば足りるかを、直前の鋳型から予想すると、計算の多くを省ける。外れた鎖は、全部調べ直す
            t = float(np.float32(min(-1.0, max(last, default=-1.0) + 0.3)))
            found = self.pick(part, top, margin, t, work)
            redo = [j for j, x in enumerate(found) if need(x[0]) > t]
            if redo:
                for j, x in zip(redo, self.pick([part[j] for j in redo], top, margin, -1.0, work)):
                    found[j] = x
            last.append(max(need(x[0]) for x in found))
            out += found
        return out

    def candidates(self, template: str, top: int = 3, margin: float = 4.0):
        """-> [(dG の概算, 右端の対の鋳型側の位置, プライマー側の位置)] を良い順に。近すぎる候補は1つにまとめる。"""
        return list(zip(*(x.tolist() for x in self.search([encode(template)], top, margin)[0])))

    def many(self, texts, top=60, margin=10.0):
        """たくさんの鋳型の両鎖を調べる -> 鋳型ごとの (+ 鎖, - 鎖)。それぞれ (dG の概算, 右端の対の鋳型側の位置, プライマー側の位置) の配列で、
        candidates() と同じもの、同じ順。- 鎖の位置は revcomp(鋳型) の中の番号"""
        plus = [encode(t.upper()).tobytes() for t in texts]
        found = self.search([x for c in plus for x in (c, c[::-1].translate(_REV))], top, margin)
        return list(zip(found[::2], found[1::2]))
