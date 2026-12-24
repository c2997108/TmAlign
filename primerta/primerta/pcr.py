"""PCR のプライマーと鋳型の組を評価する: Tm、欠陥ごとの損、結合割合、アニーリング温度の目安。"""
from __future__ import annotations

import itertools
import json
import math
import os
from bisect import bisect_left
from dataclasses import dataclass, field, replace
from functools import cached_property, lru_cache

import numpy as np

from .conditions import Conditions
from .energy import DATA, wc_gh
from .features import loop_features
from .hybrid import T0, Duplex, Hairpin, R, bound, draw, falling, falling_root, together
from .motifs import BASES, COMP, IUPAC, loop_key
from .pile import Pile
from .scan import Scanner, clean, complement, revcomp
from .sieve import Sieve


def load_json(name):
    with open(os.path.join(DATA, name), encoding="utf8") as f:
        return json.load(f)


def presets():
    return load_json("buffers.json")["presets"]


RULES = load_json("pcr_rules.json")


def conditions(buffer="takara_taq", **kw) -> Conditions:
    """試薬名から溶液条件を作る。kw で上書きできる (単位は M と %。None は無視)。"""
    p = presets()[buffer]
    d = dict(na=p["mono_mM"] / 1e3, mg=p["mg_mM"] / 1e3, dntp=p["dntp_mM"] / 1e3, primer=p["primer_uM"] / 1e6)
    d.update({k: v for k, v in kw.items() if v is not None})
    return Conditions(**d)


class Uncertainty:
    """パラメータの推定誤差が Tm をどれだけぶらすかを計算する。"""

    def __init__(self, path=None):
        z = np.load(path or os.path.join(DATA, "posterior.npz"))
        self.ix = {str(n): i for i, n in enumerate(z["names"])}
        self.delta = z["delta"].astype(float)
        self._seen = {}                                 # {ループ: shifts() の値}

    def shifts(self, a, b):
        """プライマーの区間 a と鋳型の区間 b が作るループの、55 C の dG と dH の推定誤差の標本 -> (2, 標本) の配列。同じループが何度も出てくるので、覚えておく"""
        if (a, b) not in self._seen:
            v = np.zeros((2, len(self.delta)))
            for name, *c in loop_features(*loop_key(a[0], a[1:-1], a[-1], b[0], b[1:-1], b[-1]), wc_gh)[0]:
                for q in range(2):
                    i = self.ix.get(f"{'gh'[q]}|{name}")
                    if i is not None:
                        v[q] += c[q] * self.delta[:, i]
            if len(self._seen) >= 10_000:
                self._seen.clear()
            self._seen[a, b] = v
        return self._seen[a, b]

    def sd(self, d, T_C):
        """二重鎖 d の Tm (= T_C) の標準誤差 (C)"""
        slope, t, loops, pe, u = d.sensitivity(T_C)
        if not loops:
            return 0.0
        v = np.stack((pe * t, pe * u), 1).ravel() / slope @ np.concatenate([self.shifts(*x) for x in loops])
        return float(v.std())


class Primer:
    """1本のプライマー。混合塩基 (R, Y, N など) を含むときは、混ざっている配列の全体を1本のプライマーとして扱う。"""

    def __init__(self, seq, model, cond, name=""):
        self.seq, self.model, self.cond, self.name = clean(seq), model, cond, name or "primer"
        if not 6 <= len(self.seq) <= 80:
            raise ValueError(f"{self.name}: プライマーの長さは 6〜80 塩基にしてください ({len(self.seq)} 塩基)" + ("。アダプターなどの尾部は除いてください" if len(self.seq) > 80 else ""))
        self.n_var = math.prod(len(IUPAC[c]) for c in self.seq)
        self._fold, self._product, self._scanner, self._sieve, self._ends, self._perfect = {}, {}, None, None, None, None

    @property
    def scanner(self):
        if self._scanner is None:
            self._scanner = Scanner(self.seq, self.model, self.cond)
        return self._scanner

    @property
    def sieve(self):
        if self._sieve is None:
            self._sieve = Sieve(self.seq, self.model, self.cond)
        return self._sieve

    def fold(self, seq):
        if seq not in self._fold:
            self._fold[seq] = Hairpin(seq, self.model, self.cond)
        return self._fold[seq]

    def product(self, variant):
        """混合塩基のうち variant が増やした産物 (variant と完全に合う) への結合"""
        if variant not in self._product:
            self._product[variant] = Binding(self, "N" + complement(variant) + "N")
        return self._product[variant]

    def extremes(self):
        """混ざっている配列のうち、完全に合う鋳型への結合が (最も弱いもの, 最も強いもの)。

        64 種類までは、自分で折りたたむ分も含めて全部を比べる。それより多いときは、二重鎖の強さだけで選ぶ。
        """
        if self._ends is None:
            T, sh, na = 50.0 + T0, self.cond.shift(self.seq), self.cond.ln_na

            def step(x, y):
                h, z, hs, k = self.model.loop(x, "", y, COMP[x], "", COMP[y])
                return h - T * (z + hs * sh) + k * na

            if self.n_var <= 64:
                g = {}
                for s in map("".join, itertools.product(*(IUPAC[c] for c in self.seq))):
                    g[s] = sum(map(step, s, s[1:])) + sum(self.fold(x).penalty(50.0) for x in (s, revcomp(s)))
                self._ends = max(g, key=g.get), min(g, key=g.get)
            else:
                out = []
                for sign in (-1.0, 1.0):                                # 段の和が最大・最小になる並びを、5' 側から1塩基ずつ決める
                    best = {b: (0.0, b) for b in IUPAC[self.seq[0]]}
                    for c in self.seq[1:]:
                        best = {y: min((g + sign * step(x, y), s + y) for x, (g, s) in best.items()) for y in IUPAC[c]}
                    out.append(min(best.values())[1])
                self._ends = tuple(out)
        return self._ends

    def perfect(self):
        """完全に合う鋳型に対する Tm の (最低, 最高)。混合塩基があるときは幅が出る。"""
        if self._perfect is None:
            t = {self.product(v).plain_tm() for v in set(self.extremes())}
            self._perfect = min(t), max(t)
        return self._perfect

    def self_structures(self):
        """-> (ヘアピンの Tm, 同じプライマーどうしの二量体の Tm)。混合塩基は最初の候補で代表する。"""
        s = "".join(IUPAC[c][0] for c in self.seq)
        # 半分が二量体になる濃度は 1/K。Duplex は2本の役割を入れ替えた構造を別々に数えるので、K は本当の2倍になっている
        return self.fold(s).tm(), Duplex(s, s[::-1], self.model, self.cond).tm(self.cond.primer / 2.0)


def settle(seq, options, build, side):
    """種類が1つに決まっていない塩基を、最もよく結合するように決める -> 二重鎖。

    seq = 最初の推測、options = {位置: ありうる塩基}、build = 配列から Duplex を作る関数、side = seq がプライマーなら 0、鋳型なら 1。
    ギャップの向こう側では推測が1塩基ずれていることがあるので、1か所ずつほかの塩基も試し、よりよく結合するほうを選ぶ。変わらなくなるまで
    くり返す。
    """
    made = lru_cache(None)(build)                       # 2周目には、同じ配列がまた出てくる
    lnK = lru_cache(None)(lambda s: made(s).lnK(50.0))

    def paired(s, q):
        """配列 s の整列で、塩基 q が合っていれば 1.0"""
        d = made(s)
        x = display(d) if d.nodes else None
        return 1.0 if x and any(y[side] == q for y in simplest(x.primer, d.B, x.pairs)) else 0.0

    def better(new, old, q):
        """塩基 q だけが違う2つの比較: 会合定数の対数に、整列で q が合っていれば 1 を足したもの (端では、合わない塩基のほうがわずかに安定と
        計算されることがあるため)。整列は、結果を変えうるときだけ調べる"""
        x, y = lnK(new), lnK(old)
        if x > y + 1.0 + 1e-9 or x + 1.0 <= y + 1e-9:
            return x > y
        y += paired(old, q)
        return x > y + 1e-9 or x + 1.0 > y + 1e-9 and x + paired(new, q) > y + 1e-9

    for _ in range(3):
        old = seq
        for q, o in options.items():
            for c in o:
                new = seq[:q] + c + seq[q + 1:]
                if new != seq and better(new, seq, q):
                    seq = new
        if seq == old:
            break
    return made(seq)


class Binding:
    """プライマーが鋳型の1か所に付くときの自由エネルギー。プライマーと、鋳型の向かい合う部分が、それぞれ自分で折りたたむ分も含む。

    bottom は鋳型 (3'->5')。R や Y などは、最もよく結合する塩基とみなす (合いうるなら合うとみなす)。N は塩基対を作らない。
    pool は混合塩基のプライマーの全体、d はその中で最もよく合う1種類 (整列や欠陥の表示に使う) との二重鎖。混合塩基がなければ同じもの。
    inter は、実験で求めた相互作用の項 {名前: 55 C の dG}。
    """

    def __init__(self, p: Primer, bottom, inter=None):
        self.p, self.inter, self._tm, self._copies = p, inter, None, {}
        self.loss = {}                                                  # Evaluator.losses() が使う
        build = lambda b: Duplex(p.seq, b, p.model, p.cond, mixed=p.n_var > 1)
        codes = {k: IUPAC[c] for k, c in enumerate(bottom) if c not in "ACGTN"}
        self.pool = settle(self._guess(bottom, codes), codes, build, 1) if codes else build(bottom)

    # d、folds、x は、要るときに作る (部位をふるい落とすときは、pool しか使わない)
    @cached_property
    def d(self):
        p, bottom = self.p, self.pool.B
        if p.n_var == 1 or not self.pool.nodes:
            return self.pool
        s = self.pool.best(50.0)                                        # 最安定構造で対合している混合塩基は、もう決まっている
        rest = set(range(len(p.seq))) - {i for i, _ in s.pairs}
        return settle(s.primer, {i: IUPAC[p.seq[i]] for i in sorted(rest) if len(IUPAC[p.seq[i]]) > 1}, lambda s: Duplex(s, bottom, p.model, p.cond), 0)

    @cached_property
    def folds(self):
        """(プライマーの折りたたみ, 鋳型の結合部位の折りたたみ)。塩基対を作れなければ ()"""
        s = self.d.best(50.0)
        if s is None:
            return ()
        (i0, k0), (i1, k1) = s.pairs[0], s.pairs[-1]
        return self.p.fold(self.d.P), self.p.fold(self.pool.B[max(0, k0 - i0):k1 + len(self.p.seq) - i1][::-1])

    @cached_property
    def x(self):
        return Coupling(self.d, self.inter) if self.inter and self.folds else None

    def _guess(self, bottom, codes):
        """鋳型の R や Y などの最初の推測: 概算で最もよく合う位置で、向かい合うプライマーの塩基に合いうるなら、合う塩基"""
        P, out = self.p.seq, list(bottom)
        off = next((k - i for _, k, i in self.p.scanner.candidates(complement(bottom), top=1)), 0)
        for k, o in codes.items():
            out[k] = next((x for x in o if 0 <= k - off < len(P) and COMP[x] in IUPAC[P[k - off]]), o[0])
        return "".join(out)

    def total(self, parts, T_C):
        """プライマー全体の濃度に対する、結合の自由エネルギー (kcal/mol)。parts = [二重鎖の dG, プライマーと鋳型が、折りたたみのために結合しにくくなる量]"""
        return parts[0] + sum(parts[1:]) + (self.x(T_C) if self.x else 0.0)

    def dG(self, T_C):
        return self.total([self.pool.dG(T_C)] + [h.penalty(T_C) for h in self.folds], T_C)

    def tm(self):
        """鋳型の半分にプライマーが付く温度 (C)。付かなければ -inf"""
        return Bindings([self]).run([self.find_tm()])[0] if self.folds else -math.inf

    def plain_tm(self):
        """tm() を、ほかの部位とまとめずに計算した値。まとめた計算とは、丸め誤差の分だけ違うことがある"""
        c = self.p.cond.conc_eff
        t = self.pool.tm(c)
        return falling_root(lambda t: math.log(c) - self.dG(t) / (R * self.pool._T(t)), max(t, -50.0)) if math.isfinite(t) else t

    def find_tm(self):
        """tm() の手順 (Bindings.run で進める)"""
        lc = math.log(self.p.cond.conc_eff)
        if self._tm is None and not any(h.nodes for h in self.folds):
            self._tm = self.plain_tm()                                  # 折りたたみがないと、2度目の割線法は解から始まり、丸め誤差の符号しだいで進み方と最後の値が変わる
        if self._tm is None:
            def pool(t):
                return lc - (yield t, 1)[0] / (R * self.pool._T(t))

            def total(t):
                return lc - self.total((yield t, 3), t) / (R * self.pool._T(t))

            t = yield from falling(pool, 55.0, lo=-95.0, tol=1e-4)
            self._tm = (yield from falling(total, max(t, -50.0))) if math.isfinite(t) else t
        return self._tm

    def parts(self, q, T_C):
        """この Binding の、いろいろな温度での値。使い方は Bindings.parts と同じ (q は何番でも同じ)。写しを並べた Bindings を覚えておいて使う"""
        n = next(2 ** k for k in range(2, 99) if 2 ** k >= len(q))
        if n not in self._copies:
            self._copies[n] = Bindings([self] * n)
        return self._copies[n].parts(np.arange(len(q)), T_C)


class Bindings:
    """塩基対を作れる Binding のリストを、まとめて計算する"""

    def __init__(self, bs):
        self.bs = bs

    @cached_property
    def piles(self):
        return Pile([b.pool for b in self.bs]), Pile([b.folds[k] for k in (0, 1) for b in self.bs])

    def parts(self, q, T_C, folds=True):
        """q 番目 (番号の列) の Binding の、それぞれの温度での [二重鎖の dG, プライマーの折りたたみ, 鋳型の折りたたみ] -> (番号, 3) の配列。
        folds=False なら、二重鎖の dG だけ"""
        pool, fold = self.piles
        out = pool.dG(q, T_C)[:, None]
        return np.hstack([out, fold.penalty(np.append(q, q + len(self.bs)), np.append(T_C, T_C)).reshape(2, -1).T]) if folds else out

    def run(self, steps, own=None):
        """Binding ごとの手順 steps を、足並みをそろえて進める。手順は (温度, 要る値の数) を yield して、その温度での値を受け取る。
        値は、数が 1 なら二重鎖の dG、3 なら parts の3つ、4 なら産物の dG も。own = それぞれの産物の Bindings (全部に共通なら、その Binding)"""
        def answer(q, asks):
            q, (t, n) = np.array(q), np.array(asks).T
            out, k = self.parts(q, t, n.max() > 1).tolist(), np.nonzero(n > 3)[0]
            for i, v in zip(k.tolist(), own.parts(q[k], t[k]).sum(1).tolist() if len(k) else ()):
                out[i].append(v)
            return out
        return together(steps, answer)


@dataclass
class Defect:
    """最安定構造の中の欠陥1か所"""
    kind: str           # 例: ミスマッチ、ギャップ、末端の不対合
    from3: int          # プライマーの 3' 末端から数えた位置 (1 = 末端の塩基。複数塩基なら 3' 側の端)
    text: str           # 例: 5'-GAC-3'/3'-CCG-5'
    ddG: float          # 正しい対だった場合との差 (kcal/mol、評価した温度・溶液)
    mismatch: int = 0   # この1か所で向かい合うミスマッチの数 (末端の不対合では数えない)


@dataclass
class Hit:
    """プライマー1本と結合部位1か所の計算結果。温度は C、エネルギーは kcal/mol。"""
    primer: str
    variant: str
    site: str                           # プライマーと同じ向きに書いた鋳型
    tm: float                           # 鋳型の半分にプライマーが結合する温度
    tm_sd: float                        # tm の標準誤差。実験室や試薬の違いによるずれ (約 2.5 C) を含む
    dtm_sd: float                       # 完全に合う場合との差の標準誤差。上のずれは打ち消し合うので含まない
    tm_perfect: float                   # 完全に合う鋳型での tm。混合塩基があるときは variant と合う鋳型
    ta: float                           # 評価したアニーリング温度
    dG: float                           # ta での結合の自由エネルギー (プライマーと鋳型の結合部位の折りたたみを含む)
    bound: float                        # ta で鋳型に結合している割合 (平衡)
    bound3: float                       # 3' 末端まで対合している割合 (平衡)
    delay_bind: float                   # 増幅の遅れ (サイクル数) のうち、鋳型への結合が産物への結合より弱いことによる分 (最初の写し取りだけ)
    delay_ext: float                    # 同じく、3' 側の欠陥が伸長を妨げる分 (最初の写し取りだけ)
    delay_cycle: float                  # 同じく、産物 (プライマーと完全に合う) への結合の弱さによる分 (毎サイクル)。温度が高すぎるときだけ効く
    ta_max: float                       # 結合の弱さによる遅れ (delay_bind + delay_cycle) が1サイクルになる温度
    ta_rec: float                       # この鋳型を増やすときに勧める温度
    n_mismatch: int
    n_gap: int                          # ギャップの塩基数
    from3: int                          # 3' 末端から最初の欠陥までの位置 (0 = 欠陥なし)
    defects: list = field(default_factory=list)
    alignment: str = ""
    span: tuple = (0, 0)                # プライマーの両端が向かい合う位置 (site の中の番号、0 から)
    start: int = 0                      # 鋳型上の位置 (1 から数える。+ 鎖の座標)
    end: int = 0
    strand: str = ""
    ambiguous: int = 0
    site_fold: float = 0.0              # 鋳型の結合部位が自分で折りたたむことで、ta での結合が弱まる量 (kcal/mol、dG に含まれている)
    missing: int = 0                    # 鋳型が部位の途中で切れていて、向かい合う塩基がないプライマーの塩基の数 (合わない塩基として数えている)
    first: object = field(default=None, repr=False)     # 温度 -> 最初の写し取りの遅れ (関数)
    own: object = field(default=None, repr=False)       # 温度 -> 産物を1回写し取るときの損 (関数)

    def as_dict(self):
        d = {k: v for k, v in self.__dict__.items() if k not in ("first", "own")}
        return {**d, "defects": [x.__dict__ for x in self.defects], "delay": self.delay, "level": self.level}

    @property
    def delay(self):
        """増幅の遅れ (サイクル数)。完全に合う鋳型を、十分に低い温度で増やす場合と比べたもの"""
        return min(self.delay_bind + self.delay_ext + self.delay_cycle, RULES["loss_cap"])

    @property
    def log2_less(self):
        """同じ比較を、cycles サイクル後の産物の量で表したもの。2 のこの値乗ぶんの1になる"""
        n = RULES["cycles"]
        return min(self.delay_bind + self.delay_ext, RULES["loss_cap"]) + n * self.delay_cycle / (n + self.delay_cycle)

    @property
    def level(self):
        return level(self.delay)


@lru_cache(None)
def mismatch_loss(pos, p, b):
    """3' 末端から pos 塩基目で、プライマーの塩基 p に、合わない塩基 b が向かい合うときの伸長の損。b が N (不明) なら、合わない3種類の平均"""
    if b == "N":
        return sum(mismatch_loss(pos, p, x) for x in BASES if x != COMP[p]) / 3.0
    if pos == 1:
        return RULES["extension"]["terminal"][p + b]
    m = p + b
    return RULES["extension"]["internal"][str(pos)]["wobble" if m in ("AC", "CA", "GT", "TG") else m if m in ("CC", "GG") else "pur" if p in "AG" and b in "AG" else "pyr"]


def _open_loss(P, B, i, k, i2, k2, first):
    """塩基対 (i, k) と、その 3' 側の次の対 (i2, k2) の間の欠陥が、伸長を妨げる度合い (サイクル数)。

    3' 末端までを見るときは i2 = len(P), k2 = len(B)。5' 末端から見るときは i = -1, k = k2 - i2 - 1。first は数え始める位置
    (3' 末端の塩基 = 1)。末端がほつれているだけで、向かいの塩基には合っている部分は、損に数えない。
    """
    ext, n, loss = RULES["extension"], len(P), 0.0
    for q in range(max(i + 1, n - 7), min(i2, n - first + 1)):
        j = k + q - i
        if not 0 <= j < k2:                                             # 向かい合う塩基がない (プライマーの塩基が余っている)
            loss += ext["primer_extra"][str(n - q)]
        elif COMP[P[q]] != B[j]:
            loss += mismatch_loss(n - q, P[q], B[j])
    if i2 == i + 1 < n and k2 - k > 1 and first <= n - i <= 7:          # 鋳型の塩基が余っている (その 3' 側に n-i-1 塩基対)
        loss += ext["template_extra"][str(n - i)]
    return loss


def extension_loss(P, B, pairs, proofreading=False):
    """構造 pairs のとき、プライマー 3' 側の7塩基にある欠陥が、ポリメラーゼの伸長を妨げる度合い (log2 = 失うサイクル数)。

    P は 5'->3'、B は 3'->5'。表の値は data/pcr_rules.json (出典は data/README.md)。校正活性 (3'->5' エキソ) のある酵素は、
    3' 末端から4塩基までの合わない塩基を削って直すので、その分は損にならない。
    """
    if not pairs:
        return RULES["loss_cap"]
    n, (i0, k0), first = len(P), pairs[0], 5 if proofreading else 1
    x = [(-1, k0 - i0 - 1)] + pairs + [(n, len(B))]
    x = [(a, b) for a, b in zip(x, x[1:]) if b[0] >= n - 6 and (b[0] - a[0] > 1 or b[1] - a[1] > 1)]        # 7塩基より手前のループと、隣り合う対は、損にならない
    return min(sum(_open_loss(P, B, *a, *b, first) for a, b in x), RULES["loss_cap"])


@lru_cache(10_000)
def _tail_loss(p, b, first):
    """プライマーの 3' 末端までの対合していない部分 p に、鋳型の b が向かい合うときの _open_loss。同じ並びが何度も出てくるので、覚えておく"""
    return _open_loss(p, b, -1, -1, len(p), len(b), first)


def reachable_loss(d, s, T_C, proofreading=False):
    """二重鎖 d の伸長の損 (サイクル数)。s は d の最安定構造。

    作れるすべての構造の中で、損が最も小さくなるものを使う。s から end_closing_dG 以内で作れる構造は、そのまま使えるとみなし、
    それより不安定なものは、できにくい分を損に足す。
    """
    P, B, n, first, nd, cap = d.P, d.B, len(d.P), 5 if proofreading else 1, d.nodes, RULES["loss_cap"]
    worst = extension_loss(P, B, s.pairs, proofreading)
    if worst == 0.0:
        return 0.0
    T, near, z = d._T(T_C), int(np.searchsorted(d.row, n - 6)), display(d)              # near より手前の対までは、損になる欠陥がない
    (_, c, _), rt, close = d._viterbi(T), R * T * math.log(2.0), RULES["end_closing_dG"]
    free = float((c + (d.HR - T * d.SR)).min()) + close
    # s と z の値より損の大きい構造は、調べなくてよい (1e-4 は丸めの分)
    worst = min(worst, extension_loss(P, B, z.pairs, proofreading) + max(0.0, d.at(z, T_C) - s.dG - close) / rt) + 1e-4
    start, loops, ends = d._near(T, close + worst * rt, near)
    st = {q: {round(_open_loss(P, B, -1, nd[q][1] - nd[q][0] - 1, *nd[q], first), 6): x} for q, x in start.items()}      # 各塩基対までの {損: そうなる構造の中で最も低い dG}
    for p, q, g, _ in loops:
        (i, k), (i2, k2) = nd[p], nd[q]
        x, to = _open_loss(P, B, i, k, i2, k2, first) if i2 - i > 1 or k2 - k > 1 else 0.0, st.setdefault(q, {})
        if x < worst:
            for y, v in (st.get(p, {}) if p >= near else {0.0: float(c[p])}).items():
                y = round(y + x, 6)
                if y < worst and v + g < to.get(y, math.inf):
                    to[y] = v + g
    best = cap
    for q, h, e in ends:
        (i, k), e = nd[q], h - e
        a = max(i + 1, n - 7)
        t = _tail_loss(P[a:], B[k + a - i:k + n - i], first)
        if t < worst:
            for y, v in (st.get(q, {}) if q >= near else {0.0: float(c[q])}).items():
                best = min(best, min(y + t, cap) + max(0.0, v + e - free) / rt)
    return best


def end_loss(d, T_C, dG, proofreading=False):
    """reachable_loss(d, d.best(T_C), T_C, proofreading) と同じ値。dG は d.dG(T_C)

    表示に使う構造の 3' 側に損になる欠陥がなく、その構造が T_C で最安定構造から end_closing_dG 以内なら、損は 0 と決まる。最安定構造の dG は、
    全構造をまとめた dG より低くならないので、dG と比べれば、最安定構造を探さなくても分かる。
    """
    s = display(d)
    if extension_loss(d.P, d.B, s.pairs, proofreading) == 0.0 and d.at(s, T_C) < dG + RULES["end_closing_dG"] - 1e-6:
        return 0.0
    return reachable_loss(d, d.best(T_C), T_C, proofreading)


def priming_loss(dG, T_C, primer_conc, G50, anneal_s=30.0):
    """鋳型の最初の1本が写し取られるまでに余分にかかるサイクル数 (結合の弱さによる分)。

    1サイクルで鋳型にプライマーが付いて伸びる確率 e = 1 - exp(-ln2 (t/30)^a exp(-h (dG - RT ln(P/0.4 uM) - G50)/RT))。
    ミスマッチのあるプライマーでも、2サイクル目以降はプライマー自身の配列が産物に入るので、損は最初の1回だけになる。
    """
    c = RULES["priming"]
    rt = R * (T_C + T0)
    g = dG - rt * math.log(primer_conc / 0.4e-6)
    x = min(60.0, max(-60.0, -c["h"] * (g - G50) / rt + c["a"] * math.log(anneal_s / 30.0)))
    return min(-math.log2(-math.expm1(-math.exp(x) * math.log(2.0))), RULES["loss_cap"])


def _fill(a, b):
    """向かい合う対合していない区間 a, b (b は 3'->5') の中で、欠陥の塩基数が最も少なくなる塩基対 [(a の番号, b の番号)]"""
    best = {}
    for x in range(len(a), -1, -1):
        for y in range(len(b), -1, -1):
            if x == len(a) or y == len(b):
                best[x, y] = len(a) - x + len(b) - y, ()
                continue
            wc = COMP.get(a[x]) == b[y]
            c = [(best[x + 1, y + 1][0] + (not wc), (((x, y),) if wc else ()) + best[x + 1, y + 1][1]),
                 (best[x, y + 1][0] + 1, best[x, y + 1][1]), (best[x + 1, y][0] + 1, best[x + 1, y][1])]
            best[x, y] = min(c, key=lambda v: (v[0], len(v[1])))
    return list(best[0, 0][1])


def simplest(P, B, pairs):
    """構造 pairs の位置関係のまま、欠陥の塩基数が最も少なくなるように塩基対を補った整列。

    近い欠陥どうしの間の1〜2塩基対は、最安定構造では開いて1つの大きなループになりやすい。欠陥を数えるときは、配列の対応として数える。
    """
    (i0, k0), (i1, k1) = pairs[0], pairs[-1]
    wc = lambda i, k: 0 <= k < len(B) and COMP.get(P[i]) == B[k]
    out = [(i, k0 - i0 + i) for i in range(i0) if wc(i, k0 - i0 + i)]
    for (i, k), (i2, k2) in zip(pairs, pairs[1:]):
        out.append((i, k))
        if i2 - i > 1 and k2 - k > 1:
            out += [(i + 1 + x, k + 1 + y) for x, y in _fill(P[i + 1:i2], B[k + 1:k2])]
    return out + [(i1, k1)] + [(i, k1 - i1 + i) for i in range(i1 + 1, len(P)) if wc(i, k1 - i1 + i)]


def display(d):
    """整列と欠陥の表示に使う構造。ミスマッチやギャップの数え方が、評価する温度によって変わらないように、37 C で決める。

    末端 (か、その2塩基以内) まで閉じた構造が、最安定構造から少しのエネルギーで作れるなら、それも候補にして、欠陥の塩基数が最も
    少ないものを使う (末端がほつれただけの塩基をミスマッチに数えないため)。同じ数なら、ギャップの少ないもの。
    鋳型が部位の途中で切れていれば、向かい合う塩基がある範囲の端 (lo, hi) まで閉じた構造も候補にする。
    """
    if d._show is None:
        d._show = d.tidy(37.0, RULES["show_dG"])
    return d._show


def shown(d, s, ta, proofreading=False):
    """-> (表示に使う構造, 3' 側の欠陥による伸長の損)。s は ta での最安定構造"""
    return display(d), reachable_loss(d, s, ta, proofreading)


def interactions(n, pairs):
    """最近接モデルの足し算では表せない効果が、その構造に何回現れるか {名前: 回数}。値は実験で求める (experiments/)。

    gapmm:k  ギャップと、間に k 塩基対をはさんだミスマッチ     mmmm:k  間に k 塩基対をはさんだミスマッチどうし
    end:k    外側に k-1 塩基対しか残らない欠陥 (1 = 末端の塩基のミスマッチ)      level:gap / level:mm  欠陥1か所の全体の水準
    隣り合う欠陥 (k = 0) は1つのループとして最近接モデルに入っている。両端に2塩基以上続く不対合は数えない。
    n はプライマーの長さ、pairs は simplest() の整列
    """
    return _interactions(_defect_loops(pairs), len(pairs), (pairs[0][0], n - 1 - pairs[-1][0]))


def _defect_loops(pairs):
    """-> [(手前にある塩基対の数, ミスマッチ数, ギャップの有無), ...]"""
    x = [(q, i2 - i - 1, k2 - k - 1) for q, ((i, k), (i2, k2)) in enumerate(zip(pairs, pairs[1:]), 1) if i2 - i > 1 or k2 - k > 1]
    return [(q, min(a, b), a != b) for q, a, b in x]


def _interactions(loops, size, ends):
    """interactions() の中身。size = 塩基対の数、ends = 両端の対合していない塩基の数"""
    out = {}
    up = lambda k, c=1: out.__setitem__(k, out.get(k, 0) + c)
    for q, m, g in loops:
        o = min(q, size - q)
        if o < 6:
            up(f"end:{o + 1}")
        if m:
            up("level:mm", m)
        if g:
            up("level:gap")
    for e in ends:
        if e == 1:
            up("end:1")
            up("level:mm")
    for q, m, g in loops:
        if g and not m:
            r = min((abs(q - q2) for q2, m2, _ in loops if m2), default=99)
            if r <= 9:
                up(f"gapmm:{min((1, 2, 3, 4, 6, 8), key=lambda z: abs(z - r))}")
    for (q, m, g), (q2, m2, g2) in zip(loops, loops[1:]):
        if m and m2 and not g and not g2 and q2 - q <= 4:
            up(f"mmmm:{q2 - q}")
    return out


class Coupling:
    """interactions() の効果による補正。末端側の欠陥は、その外側がほどけて「ない」状態もとるので、
    欠陥の所で両端がほどけた構造を並べ、それぞれの重みで平均する。values = {名前: 55 C の dG (kcal/mol)}"""

    def __init__(self, d, values):
        self.d, pairs = d, simplest(d.P, d.B, display(d).pairs)
        P, B, sh, ln_na = d.P, d.B, d.cond.shift(d.P), d.cond.ln_na
        H, S = [0.0], [0.0]                             # 塩基対 0..j までの段の和
        for (i, k), (i2, k2) in zip(pairs, pairs[1:]):
            h, s, hs, c = d.model.loop(P[i], P[i + 1:i2], P[i2], B[k], B[k + 1:k2], B[k2])
            H.append(H[-1] + h + c * ln_na)
            S.append(S[-1] + s + hs * sh)
        loops, rows = _defect_loops(pairs), []
        cut = [0] + [q for q, _, _ in loops] + [len(pairs)]                                 # らせんの切れ目
        for x, a in enumerate(cut[:-1]):
            l = bisect_left(d.nodes, pairs[a])
            for y, b in enumerate(cut[x + 1:], x):
                r = bisect_left(d.nodes, pairs[b - 1])
                rows.append((d.HL[l] + H[b - 1] - H[a] + d.HR[r], d.SL[l] + S[b - 1] - S[a] + d.SR[r],
                             _interactions([(q - a, m, g) for q, m, g in loops[x:y]], b - a, (pairs[a][0], len(P) - 1 - pairs[b - 1][0]))))
        self.H, self.S = np.array([r[0] for r in rows]), np.array([r[1] for r in rows])
        self.count = [r[2] for r in rows]
        self.x = np.array([sum(values.get(k, 0.0) * c for k, c in q.items()) for q in self.count])

    def _w(self, T_C):
        T = self.d._T(T_C)
        g = -(self.H - T * self.S) / (R * T)
        w = np.exp(g - g.max())
        return w / w.sum(), np.exp(-self.x / (R * T)), R * T

    def __call__(self, T_C):
        """結合の dG に足す値 (kcal/mol)"""
        w, e, rt = self._w(T_C)
        return -rt * math.log(float(w @ e))

    def expected(self, T_C):
        """補正の、各効果に対する微分 = その効果が現れる回数の平均 {名前: 回数}"""
        w, e, _ = self._w(T_C)
        w, out = w * e / float(w @ e), {}
        for p, q in zip(w, self.count):
            for k, c in q.items():
                out[k] = out.get(k, 0.0) + float(p) * c
        return out


def cycle_loss(loss1, loss2=0.0):
    """2サイクル目以降の遅れ。産物に付く確率が e1, e2 なら、産物は1サイクルに 1+sqrt(e1 e2) 倍しか増えない。"""
    g = math.log1p(2.0 ** (-0.5 * (loss1 + loss2)))
    return min(RULES["cycles"] * (math.log(2.0) / g - 1.0), RULES["loss_cap"])


def level(delay):
    """増幅の見込み。高い = 遅れ3サイクル (8倍) 以内。中間 = 14サイクル以内で、鋳型が十分あれば増えるが、混合試料では他の種に負ける。"""
    lim = RULES["levels"]
    return "高い" if delay <= lim["high"] else "中間" if delay <= lim["low"] else "低い"


class Evaluator:
    """同じ溶液条件・同じ酵素でたくさんの組を計算するための入れ物。"""

    def __init__(self, model, cond, ta=None, preset=None, uncertainty=True, anneal_s=30.0, G50=None, tailed=False):
        self.model, self.cond, self.ta, self.preset, self.anneal_s = model, cond, ta, preset or {}, anneal_s
        self.tailed = tailed                                            # 5' 側に、鋳型と合わない尾部 (アダプターなど) が付くプライマー
        self.unc = Uncertainty(uncertainty if isinstance(uncertainty, str) else None) if uncertainty else None
        self.proofreading = bool(self.preset.get("proofreading"))
        self.G50 = RULES["priming"]["G50_proofreading" if self.proofreading else "G50"] if G50 is None else G50
        done = model.raw.get("interaction", {})                         # 実験で求めた相互作用の項 {名前: [値, 標準誤差]}
        self.inter = {k: v[0] for k, v in done.items()}
        self.inter_sd = {**RULES["interaction_sd"], **{k: v[1] for k, v in done.items()}}
        self._cache, self._primers = {}, {}

    def primer(self, seq, name=""):
        k = (seq, name)
        if k not in self._primers:
            self._primers[k] = Primer(seq, self.model, self.cond, name)
        return self._primers[k]

    def clear(self):
        """ためた途中の結果を捨てる。鋳型ごとに呼べば、何本計算してもメモリーが増えない"""
        self._cache = {}
        for p in self._primers.values():
            p._fold = {}
            if sum(b.pool.E.nbytes for b in p._product.values() if isinstance(b, Binding)) > 2e7:
                p._product = {k: v for k, v in p._product.items() if not isinstance(v, Binding)}
        if len(self._primers) > 200:                                    # 長いプライマーでは、1本 3 MB ほど
            self._primers = {}
        if len(self.model._loop_cache) > 200_000:
            self.model._loop_cache.clear()

    # ------------------------------------------------------------------ アニーリング温度
    def offset(self):
        """完全に合う鋳型での推奨アニーリング温度 - Tm (C)。メーカーの規則がなければ Taq での実測に基づく値。"""
        return self.preset.get("ta_offset_C", RULES["taq_offset_C"])

    def rule_ta(self, primers):
        """メーカーの規則 (なければ Taq での実測の平均) で決めた、完全に合う鋳型を増やすときのアニーリング温度"""
        r = self.preset
        if "ta_fixed_C" in r:
            return float(r["ta_fixed_C"])
        if "ta_count_rule" in r:                                        # 2(A+T) + 4(G+C) - 5 が above を超えれば high、以下なら low
            x = r["ta_count_rule"]
            n = min(sum(2 if set(IUPAC[c]) & set("AT") else 4 for c in p.seq) - 5 for p in primers)
            return float(x["high"] if n > x["above"] else x["low"])
        return min(r.get("ta_limit_C", 72.0), min(p.perfect()[0] for p in primers) + self.offset())

    def standard_ta(self, primers):
        """完全に合う鋳型を増やすときの推奨アニーリング温度。規則の温度がこのプライマーには高すぎるなら、増幅が遅れ始める温度の 1 C 下まで下げる"""
        return min(self.rule_ta(primers), min(self.perfect_ta_max(p) for p in primers) - 1.0)

    def perfect_ta_max(self, p):
        """完全に合う鋳型でも増幅が1サイクル遅れる温度"""
        k = ("max", p.seq)
        if k not in p._product:
            b = p.product(p.extremes()[0])
            late = lambda t: self.first_loss(b, b, t) + cycle_loss(self.own_loss(b, t))
            p._product[k] = falling_root(lambda t: 1.0 - late(t), max(b.plain_tm(), 0.0))
        return p._product[k]

    def _ta_rec(self, p, ta_max):
        """遅れ始める温度より margin 低い温度。ただし、完全に合う鋳型での推奨温度は超えない。その推奨温度がもともと margin より小さい余裕しか
        取っていない試薬では、その余裕でよいとする (1 C まで)"""
        std = self.standard_ta([p])
        return min(std, ta_max - min(RULES["ta_margin_C"], max(1.0, self.perfect_ta_max(p) - std)))

    # ------------------------------------------------------------------ 増幅の遅れ
    def _loss(self, dG, ta):
        return priming_loss(dG, ta, self.cond.conc_eff, self.G50, self.anneal_s)

    def losses(self, b):
        """計算ずみの、部位 b の1回の写し取りの損 {温度: サイクル数}。産物の Binding は clear() のあとも使い続けるので、条件ごとに分けて覚える"""
        return b.loss.setdefault((self.G50, self.anneal_s), {})

    def copy_loss(self, b: Binding, ta):
        """結合の弱さによる、1回の写し取りの損 (サイクル数)"""
        v = self.losses(b)
        if ta not in v:
            v[ta] = self._loss(b.dG(ta), ta)
        return v[ta]

    def least_loss(self, dG, ta):
        """二重鎖だけの dG (least_dG) から分かる、写し取りの損の下限。折りたたみは結合を弱めるだけなので、本当の損はこれより小さくならない。
        プライマー対の遅れ (pair_delay) も、2本のこの値の和 (loss_cap まで) より小さくならない"""
        return self._loss(dG, ta)

    def half_dG(self, T_C):
        """鋳型の半分にプライマーが付く結合の dG"""
        return R * (T_C + T0 + self.cond.tm_shift) * math.log(self.cond.conc_eff)

    def own_loss(self, own, ta):
        """産物に付いて写し取るときの損 (サイクル数)。尾部つきのプライマーは、産物には尾部ごと付くので損をしない"""
        return 0.0 if self.tailed else self.copy_loss(own, ta)

    def first_loss(self, b, own, ta):
        """最初の写し取りの遅れ。産物に付くときと同じ分は、2サイクル目以降の遅れ (cycle_loss) に含まれているので除く"""
        return max(0.0, self.copy_loss(b, ta) - self.own_loss(own, ta))

    # 次の3つは Bindings.run で進める手順
    def _find_ta_max(self, b, own):
        """部位 b の Ta_max。own = その部位が増やした産物の Binding"""
        def spare(t):
            v = yield t, 3 if self.tailed else 4
            y = 0.0 if self.tailed else self._loss(v.pop(), t)
            return 1.0 - (max(0.0, self._loss(b.total(v, t), t) - y) + cycle_loss(y))
        tm = yield from b.find_tm()
        return (yield from falling(spare, max(tm, 0.0) if math.isfinite(tm) else 0.0))

    def _find_losses(self, b, temps):
        """温度 temps での損 (losses(b) に入れる)"""
        out = self.losses(b)
        for t in temps:
            if t not in out:
                out[t] = self._loss(b.total((yield t, 3), t), t)

    def _find_own(self, b, temps):
        """産物の Tm と損"""
        yield from b.find_tm()
        yield from self._find_losses(b, temps)

    def _find_all(self, b, own, ta, temps):
        """-> (Ta_max, ta での Bindings.parts)"""
        tmax = yield from self._find_ta_max(b, own)
        x = yield ta, 3
        self.losses(b)[ta] = self._loss(b.total(x, ta), ta)
        yield from self._find_losses(b, temps)
        return tmax, x

    def pair_delay(self, hits, ta=None):
        """プライマー対の遅れ。2本の鎖はそれぞれ1回ずつ、合わないプライマーで写し取られる必要があるので、足し算になる。"""
        ta = hits[0].ta if ta is None else ta
        return min(sum(h.first(ta) + h.delay_ext for h in hits) + cycle_loss(*(h.own(ta) for h in hits)), RULES["loss_cap"])

    def plain(self, p, x, h, ta):
        """部位 x の計算結果 h の first と own を、ほかの部位とまとめずに計算した値 (温度 ta) に替えたもの。まとめた計算とは、丸め誤差の分だけ違うことがある"""
        own = 0.0 if self.tailed else self._loss(p.product(h.variant).dG(ta), ta)
        first = max(0.0, self._loss(self.binding(p, *x).dG(ta), ta) - own)
        return replace(h, first=lambda t: first, own=lambda t: own)

    # ------------------------------------------------------------------ 1か所の評価
    def site(self, p: Primer, site: str, left="N", right="N", ta=None) -> Hit:
        """site: プライマーと同じ向きに書いた鋳型 (5'->3')。left/right はその両隣の塩基 ("" = 鋳型の端、"N" = 不明)。"""
        return self.sites(p, [(site, left, right)], next(x for x in (ta, self.ta, self.standard_ta([p])) if x is not None))[0]

    def sites(self, p, items, ta, temps=()):
        """たくさんの部位をまとめて計算する。items = [(site, left, right), ...] -> Hit のリスト。site() を1つずつ呼ぶのと同じ値。
        temps は、あとで Hit.first と Hit.own を呼ぶ温度。ta が -inf (推奨温度が求まらないほど弱いプライマー) なら、どこにも結合しないとする"""
        keys = [(p.seq, p.name, *x, ta) for x in items]
        new = {k: self.binding(p, *x) for k, x in zip(keys, items) if k not in self._cache}
        bs = list(dict.fromkeys(b for b in new.values() if b.folds)) if math.isfinite(ta) else []
        heat = dict(zip(bs, self._heat(p, bs, ta, temps))) if bs else {}
        for k, b in new.items():
            self._cache[k] = self._site(p, *k[2:], b, heat.get(b))
        return [self._cache[k] for k in keys]

    def _heat(self, p, bs, ta, temps):
        """部位 bs (Binding のリスト) についての、温度を変えながらくり返す計算を、まとめて行う。ta と temps での損は Binding.loss に入れておく。
        -> 部位ごとの (Ta_max と、ta での、結合の dG, 二重鎖だけの dG, 鋳型の折りたたみの分, 結合割合, 3' 末端まで対合した割合)"""
        many, own, q, T, RT = Bindings(bs), [p.product(b.d.P) for b in bs], np.arange(len(bs)), np.full(len(bs), ta), R * bs[0].pool._T(ta)
        new = list(dict.fromkeys(own))
        Bindings(new).run([self._find_own(b, () if self.tailed else (ta, *temps)) for b in new])
        x = many.run([self._find_all(b, o, ta, temps) for b, o in zip(bs, own)], own[0] if p.n_var == 1 else Bindings(own))
        G = [b.total(y, ta) for b, (_, y) in zip(bs, x)]
        d = many.piles[0] if p.n_var == 1 else Pile([b.d for b in bs])
        k = [-y[0] / RT for _, y in x] if p.n_var == 1 else d.lnK(q, T).tolist()
        return [(t, g, -u * RT, y[2], *bound(u, u3, self.cond.conc_eff * math.exp(-u - g / RT))) for (t, y), g, u, u3 in zip(x, G, k, d.closed().lnK(q, T).tolist())]

    def tms(self, p, items):
        """たくさんの部位の Tm (Hit.tm) だけを計算する -> 配列"""
        bs = [self.binding(p, *x) for x in items]
        new = list(dict.fromkeys(b for b in bs if b.folds))
        Bindings(new).run([b.find_tm() for b in new])
        return np.array([b.tm() for b in bs])

    def ranks(self, p, items, tm):
        """部位を Tm の高さで選ぶための値。tm (部位 items の Tm) のうち、ほかとの差が丸め誤差ほどしかないものだけ、まとめずに計算し直す。
        同じ場所を少しずらして切り出した部位どうしでは、Tm の差が 1e-13 C ほどのことがあり、まとめ方で選ぶものが変わらないようにするため"""
        v = dict(zip(items, tm))
        v = {x: self.binding(p, *x).plain_tm() if sum(abs(t - y) < 1e-4 for y in v.values()) > 1 else t for x, t in v.items()}
        return [v[x] for x in items]

    def least_dG(self, p, items, T_C):
        """折りたたみを差し引く前の、二重鎖だけの結合の自由エネルギー (kcal/mol) の下限。T_C は部位ごとの温度 -> 配列。
        本当の結合はこれより強くならないので、見込みのない部位をふるい落とすのに使う。計算できない部位 (鋳型に R や Y があるなど) では -inf"""
        return p.sieve.dG([left + site + right for site, left, right in items], T_C)

    def binding(self, p, raw, left, right):
        raw = raw.upper().replace("U", "T")
        k = ("binding", p.seq, raw, left, right)
        if k not in self._cache:
            bottom = "".join(c if c in IUPAC else "N" for c in complement(raw))
            self._cache[k] = Binding(p, (left and COMP.get(left, "N")) + bottom + (right and COMP.get(right, "N")), self.inter)
        return self._cache[k]

    def _site(self, p, raw, left, right, ta, b, heat):
        """b = その部位の Binding、heat = その部位についての _heat() の結果 (結合しなければ None)"""
        n, o, raw = len(p.seq), len(left), raw.upper().replace("U", "T")
        d, cap = b.d, RULES["loss_cap"]
        if heat is None:
            return Hit(p.name, d.P if p.n_var == 1 else p.extremes()[0], raw, -math.inf, math.nan, math.nan, p.perfect()[0], ta, math.inf, 0.0, 0.0, cap, 0.0, 0.0, -math.inf,
                       -math.inf, n, 0, 1, [], "(結合なし)", first=lambda t: cap, own=lambda t: 0.0)
        show, own = display(d), p.product(d.P)
        pairs = simplest(d.P, d.B, show.pairs)
        defects, n_mm, n_gap = self._defects(d, show, pairs, ta)
        (tmax, G, Gd, fold, x, y), tm, dsd = heat, b._tm, math.nan
        if self.unc and math.isfinite(tm):
            dsd = self._dtm_sd(d, tm, defects)
        from3 = 1 if pairs[-1][0] < n - 1 else next(
            (n - i2 + (i2 - i > 1) for (i, k), (i2, k2) in zip(pairs[-2::-1], pairs[:0:-1]) if i2 - i > 1 or k2 - k > 1), n - pairs[0][0] + 1 if pairs[0][0] else 0)
        lo, hi = pairs[0][1] - pairs[0][0] - o, pairs[-1][1] + n - 1 - pairs[-1][0] - o
        return Hit(p.name, d.P, raw, tm, math.hypot(dsd, RULES["tm_sd"]["lab"]), dsd, own.tm(), ta, G, x, y,
                   self.first_loss(b, own, ta), end_loss(d, ta, Gd, self.proofreading), cycle_loss(self.own_loss(own, ta)), tmax, self._ta_rec(p, tmax),
                   n_mm, n_gap, from3, defects, draw(d.P, complement(left + raw + right), pairs), (lo, hi),
                   ambiguous=sum(c not in BASES for c in raw[max(0, lo):hi + 1]), site_fold=fold, missing=max(0, -lo) + max(0, hi + 1 - len(raw)),
                   first=lambda t: self.first_loss(b, own, t), own=lambda t: self.own_loss(own, t))

    def _dtm_sd(self, d, tm, defects):
        """完全に合う場合との差の標準誤差: パラメータの推定誤差、欠陥の種類ごとの実測とのずれ、データの少ない相互作用 (ギャップの近くのミスマッチなど)"""
        e, v = RULES["tm_sd"], self.unc.sd(d, tm) ** 2
        for x in defects:                                               # 3塩基以上続くミスマッチは実測が少なく、ずれも大きい
            v += ("ギャップ" in x.kind) * e["gap"] ** 2 + ("ギャップ" != x.kind[:4]) * e["mismatch_run" if x.mismatch >= 3 else "mismatch"] ** 2
        per_kcal = d._T(tm) / abs(d.enthalpy(tm))                       # 結合の dG が 1 kcal/mol 変わったときの Tm の変化 (C)
        near = {k: c for k, c in Coupling(d, {}).expected(tm).items() if not k.startswith("level")} if defects else {}
        return math.sqrt(v + sum((c * self.inter_sd.get(k, 0.0) * per_kcal) ** 2 for k, c in near.items()))

    def _defects(self, d, s, pairs, ta):
        """構造 s の中の欠陥を、正しい塩基対だった場合との差 (kcal/mol) 付きで並べる。pairs は simplest() の整列。-> (リスト, ミスマッチ数, ギャップ塩基数)"""
        P, B, n, T = d.P, d.B, len(d.P), d._T(ta)
        sh, ln_na = self.cond.shift(P), self.cond.ln_na

        def g(*k):
            H, S, hs, c = self.model.loop(*k)
            return H + c * ln_na - T * (S + hs * sh)

        perfect = lambda i, j: sum(g(P[q], "", P[q + 1], COMP[P[q]], "", COMP[P[q + 1]]) for q in range(i, j))
        out, n_mm, n_gap = [], 0, 0
        (i0, k0), (i1, k1) = s.pairs[0], s.pairs[-1]
        closed = set(pairs)                             # 配列の対応としては合っている塩基 (構造の中では開いていても)
        if i0 > 0:
            out.append(Defect("5'末端側の不対合", n - i0 + 1, f"5'-{P[:i0 + 1]}", -perfect(0, i0)))
            n_mm += sum((i, k0 - i0 + i) not in closed for i in range(i0))
        for (i, k), (i2, k2) in zip(s.pairs, s.pairs[1:]):
            a, b = i2 - i - 1, k2 - k - 1
            if a == b == 0:
                continue
            q = [(i, k)] + sorted(x for x in closed if i < x[0] < i2) + [(i2, k2)]
            sizes = [(y[0] - x[0] - 1, y[1] - x[1] - 1) for x, y in zip(q, q[1:])]
            m, gap = sum(min(z) for z in sizes), sum(abs(u - v) for u, v in sizes)
            n_mm, n_gap = n_mm + m, n_gap + gap
            name = "+".join(x for x in (f"ミスマッチ{m if m > 1 else ''}" if m else "", f"ギャップ{gap}塩基" if gap else "") if x) + ("(間の塩基対も開く)" if len(q) > 2 else "")
            w = max(a, b)
            # 欠けた塩基がある場合は、残っている段だけを比べる
            out.append(Defect(name, n - i2 + 1 if a else n - i2, f"5'-{P[i]}{P[i + 1:i2].ljust(w, '-')}{P[i2]}-3'/3'-{B[k]}{B[k + 1:k2].ljust(w, '-')}{B[k2]}-5'",
                              g(P[i], P[i + 1:i2], P[i2], B[k], B[k + 1:k2], B[k2]) - perfect(i, i2), m))
        if i1 < n - 1:
            out.append(Defect("3'末端側の不対合", 1, f"{P[i1:]}-3'", -perfect(i1, n - 1)))
            n_mm += sum((i, k1 - i1 + i) not in closed for i in range(i1 + 1, n))
        return out, n_mm, n_gap

    # ------------------------------------------------------------------ 鋳型から探す
    def spots(self, p: Primer, template: str, top=3, strands="+-", margin=4.0):
        """鋳型 (5'->3') の両鎖から、結合しそうな場所を概算で探す。-> Spot のリスト (鎖ごとに良い順)"""
        out, n, L, template = [], len(p.seq), len(template), template.upper()
        for st in strands:
            for g, k, i in p.scanner.candidates(template if st == "+" else revcomp(template), top, margin):
                lo = k - i + 1
                out.append(Spot(g, st, *((lo, lo + n - 1) if st == "+" else (L - lo - n + 2, L - lo + 1)), template, k - i))
        return out

    def _range(self, p, x, margin=6):
        """spots() の1か所を計算するときに切り出す範囲。ギャップの分を見込んで、両側に margin 塩基の余裕をとる。余裕がギャップより狭いと、
        切り出した範囲から部位がはみ出して Tm が低く出るので、計算の対象にしているギャップの上限 (6塩基) に合わせてある"""
        return max(0, x.off - margin), min(len(x.text), x.off + len(p.seq) + margin)

    def window(self, p: Primer, x):
        """spots() の1か所の配列を、プライマーと同じ向きに切り出す -> (配列, 左隣の塩基, 右隣の塩基)"""
        L, (a, b) = len(x.text), self._range(p, x)
        s = x.text[max(0, a - 1):b + 1] if x.strand == "+" else revcomp(x.text[max(0, L - b - 1):L - a + 1])
        side = lambda c: c if c in BASES else "N"
        return s[a > 0:len(s) - (b < L)], side(s[0]) if a > 0 else "", side(s[-1]) if b < L else ""

    def at(self, p: Primer, x, ta=None) -> Hit:
        """spots() の1か所を正確に計算する"""
        return self.place(p, x, self.site(p, *self.window(p, x), ta=ta))

    def place(self, p, x, h):
        """window() で切り出した部位の計算結果 h に、鋳型の中の位置を付ける"""
        L, a = len(x.text), self._range(p, x)[0]
        lo, hi = a + h.span[0] + 1, a + h.span[1] + 1
        cut = max(0, 1 - lo) + max(0, hi - L)
        lo, hi = max(1, lo), min(L, hi)
        if x.strand == "-":
            lo, hi = L - hi + 1, L - lo + 1
        return replace(h, start=lo, end=hi, strand=x.strand, missing=cut)

    def search(self, p: Primer, template: str, top=1, strands="+-", ta=None):
        """鋳型の中の結合部位 -> Tm の高い順の Hit"""
        x = self.spots(p, template, max(3, top), strands)
        h = [self.at(p, s, ta) for s in x]
        tm = self.ranks(p, [self.window(p, s) for s in x], [z.tm for z in h])
        return [h[k] for k in sorted(range(len(h)), key=lambda k: -tm[k])[:top]]


@dataclass
class Spot:
    """結合しそうな場所。start, end は + 鎖の座標 (1 から) の概算"""
    dG: float
    strand: str
    start: int
    end: int
    text: str                           # 鋳型の + 鎖 (5'->3')
    off: int                            # その鎖の中で、プライマーの 5' 端が向かい合う位置
