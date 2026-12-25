//! 溶液の条件を、エネルギーの補正に直す (conditions.py)。

use crate::math::{R, T0};

const HBAR: f64 = -8.33;

#[derive(Clone, Default)]
pub struct Cond {
    pub mono: f64,     // 1価イオン (M)
    pub mg: f64,       // Mg2+ (M)
    pub dntp: f64,     // dNTP の合計 (M)
    pub primer: f64,   // プライマー (M)
    pub tm_shift: f64, // 変性剤による Tm の低下 (C)
    pub ln_na: f64,    // 同じ効果になる Na+ 濃度の対数
    pub end_shift: f64,
}

impl Cond {
    pub fn new(mono: f64, mg: f64, dntp: f64, primer: f64, tm_shift: f64) -> Cond {
        let mut c = Cond { mono, mg, dntp, primer, tm_shift, ..Default::default() };
        c.end_shift = 0.5 * HBAR * c.terms(0.5).1;
        c.ln_na = c.ln_na();
        c
    }

    /// dNTP に取られなかった Mg2+ (M)
    fn free_mg(&self) -> f64 {
        if self.mg <= 0.0 || self.dntp <= 0.0 {
            return self.mg.max(0.0);
        }
        let ka = 3.0e4;
        let b = ka * self.dntp - ka * self.mg + 1.0;
        (-b + (b * b + 4.0 * ka * self.mg).sqrt()) / (2.0 * ka)
    }

    /// (段の dH にかける補正, 鎖の両端1組あたりの補正 x 2)。f = GC の割合
    fn terms(&self, f: f64) -> (f64, f64) {
        let (mon, mg) = (self.mono, self.free_mg());
        let lna = if mon > 0.0 { mon.ln() } else { f64::NEG_INFINITY };
        let ratio = if mon > 0.0 { mg.sqrt() / mon } else { f64::INFINITY };
        if mg <= 0.0 || ratio < 0.22 {
            return ((4.29 * f - 3.95) * 1e-5 * lna + 9.40e-6 * lna * lna, 0.0);
        }
        let (mut a, b, c, mut d, e, g1, mut g2) = (3.92e-5, -9.11e-6, 6.26e-5, 1.42e-5, -4.82e-4, 5.25e-4, 8.31e-5);
        if ratio < 6.0 {
            a *= 0.843 - 0.352 * mon.sqrt() * lna;
            d *= 1.279 - 4.03e-3 * lna - 8.03e-3 * lna * lna;
            g2 *= 0.486 - 0.258 * lna + 5.25e-3 * (lna * lna * lna);
        }
        let lmg = mg.ln();
        (a + b * lmg + f * (c + d * lmg), e + g1 * lmg + g2 * lmg * lmg)
    }

    /// 1/Tm のずれのうち、段の数に比例する分 (1/K)。f = GC の割合
    pub fn shift(&self, f: f64) -> f64 {
        self.terms(f).0
    }

    fn ln_na(&self) -> f64 {
        let (d, e) = self.terms(0.5);
        let target = d + e / 38.0;
        let (mut lo, mut hi) = (1e-3f64.ln(), 0.0);
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if (4.29 * 0.5 - 3.95) * 1e-5 * m + 9.40e-6 * m * m > target {
                lo = m
            } else {
                hi = m
            }
        }
        (0.5 * (lo + hi)).exp().ln()
    }

    /// 計算に使う絶対温度。変性剤は「温度が上がったのと同じ」とみなす
    pub fn kelvin(&self, tc: f64) -> f64 {
        tc + T0 + self.tm_shift
    }

    /// 鋳型の半分にプライマーが付く結合の dG
    pub fn half_dg(&self, tc: f64) -> f64 {
        R * self.kelvin(tc) * self.primer.ln()
    }
}
