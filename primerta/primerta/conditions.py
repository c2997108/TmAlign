"""溶液の条件 (塩、Mg2+、dNTP、変性剤、鎖の濃度) を、エネルギーの補正に直す。

塩補正は Owczarzy 2004 (1価) と Owczarzy 2008 (Mg2+ と、1価との混合)。どちらも
  1/Tm(条件) = 1/Tm(1 M NaCl) + (補正)
の形なので、「各段の dS に dH x 補正 を足す」ことと同じになる。ミスマッチやバルジの段は
dH の代わりに平均の dH を使う (塩はリン酸の電荷を遮るので、塩基の種類によらない)。
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache

HBAR = -8.33


@dataclass
class Conditions:
    na: float = 0.05            # Na+ + K+ + NH4+ (M)
    tris: float = 0.0           # Tris の総濃度 (M)。半分がイオン化しているとして 1価イオンに加える
    mg: float = 0.0             # Mg2+ (M)
    dntp: float = 0.0           # dNTP の合計 (M)。Mg2+ と 1:1 で結合する (Ka = 3e4 /M)
    primer: float = 0.25e-6     # プライマー濃度 (M)
    template: float = 0.0       # 鋳型濃度 (M)。0 = プライマー大過剰
    dmso: float = 0.0           # % (v/v)
    formamide: float = 0.0      # % (v/v)
    dmso_per_pct: float = 0.7   # 1% あたりの Tm 低下 (C)。von Ahsen 2001 の実測 0.75 と酵素メーカーの 0.55〜0.60 の間
    formamide_per_pct: float = 0.6
    extra_shift: float = 0.0    # その他の添加剤による Tm の低下 (C)

    def __post_init__(self):
        if self.mono <= 0 and self.mg <= 0:
            raise ValueError("塩の濃度が 0 です")
        if self.conc_eff <= 0:
            raise ValueError("プライマー濃度は鋳型濃度の半分より大きくしてください")

    # ---- 濃度
    @property
    def mono(self):
        return self.na + self.tris / 2.0

    @property
    def free_mg(self):
        """dNTP に取られなかった Mg2+ (M)"""
        if self.mg <= 0 or self.dntp <= 0:
            return max(self.mg, 0.0)
        ka = 3.0e4
        b = ka * self.dntp - ka * self.mg + 1.0
        return (-b + math.sqrt(b * b + 4.0 * ka * self.mg)) / (2.0 * ka)

    @property
    def conc_eff(self):
        """プライマー過剰: [P] - [T]/2。等量なら 合計/4 と同じ。"""
        return self.primer - self.template / 2.0

    @property
    def tm_shift(self):
        """変性剤による Tm の低下 (C)"""
        return self.dmso * self.dmso_per_pct + self.formamide * self.formamide_per_pct + self.extra_shift

    # ---- 塩補正
    def _terms(self, f):
        """-> (段の dH にかける補正, 鎖の両端1組あたりの補正 x 2)"""
        mon, mg = self.mono, self.free_mg
        lna = math.log(mon) if mon > 0 else -math.inf
        ratio = math.sqrt(mg) / mon if mon > 0 else math.inf
        if mg <= 0 or ratio < 0.22:
            return (4.29 * f - 3.95) * 1e-5 * lna + 9.40e-6 * lna * lna, 0.0
        a, b, c, d, e, g1, g2 = 3.92e-5, -9.11e-6, 6.26e-5, 1.42e-5, -4.82e-4, 5.25e-4, 8.31e-5
        if ratio < 6.0:
            a *= 0.843 - 0.352 * math.sqrt(mon) * lna
            d *= 1.279 - 4.03e-3 * lna - 8.03e-3 * lna * lna
            g2 *= 0.486 - 0.258 * lna + 5.25e-3 * lna ** 3
        lmg = math.log(mg)
        return a + b * lmg + f * (c + d * lmg), e + g1 * lmg + g2 * lmg * lmg

    def shift(self, seq):
        """1/Tm のずれのうち、段の数に比例する分 (1/K)"""
        return self._terms(sum(x in "GC" for x in seq) / len(seq))[0]

    @property
    def end_shift(self):
        """鎖の長さによらない分を dS (kcal/mol/K) にしたもの。式の 1/(2(N-1)) x dH は dH が N-1 に比例するので定数になる。"""
        return 0.5 * HBAR * self._terms(0.5)[1]

    @property
    def na_equivalent(self):
        """GC 50%・20塩基対のとき、同じ Tm になる Na+ 濃度 (M)"""
        d, e = self._terms(0.5)
        return _na_equivalent(d + e / 38.0)

    @property
    def ln_na(self):
        return math.log(self.na_equivalent)


@lru_cache(None)
def _na_equivalent(target):
    """段の補正が target になる Na+ 濃度 (M)"""
    lo, hi = math.log(1e-3), 0.0
    fn = lambda L: (4.29 * 0.5 - 3.95) * 1e-5 * L + 9.40e-6 * L * L
    for _ in range(60):
        m = 0.5 * (lo + hi)
        lo, hi = (m, hi) if fn(m) > target else (lo, m)
    return math.exp(0.5 * (lo + hi))
