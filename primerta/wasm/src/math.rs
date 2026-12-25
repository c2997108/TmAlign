//! 数値計算の小道具。

use core::arch::wasm32::*;

pub const R: f64 = 1.987204e-3; // kcal/mol/K
pub const T0: f64 = 273.15;

/// exp を2つずつ (Cephes の有理近似。誤差は最後の1〜2ビット)。709 を超えれば無限大、-708 より小さければ 0
#[inline(always)]
fn exp2(x: v128) -> v128 {
    let k = f64x2_nearest(f64x2_mul(x, f64x2_splat(std::f64::consts::LOG2_E)));
    let r = f64x2_sub(x, f64x2_mul(k, f64x2_splat(6.93145751953125e-1)));
    let r = f64x2_sub(r, f64x2_mul(k, f64x2_splat(1.42860682030941723212e-6)));
    let q = f64x2_mul(r, r);
    let horner = |c: &[f64]| c[1..].iter().fold(f64x2_splat(c[0]), |s, &x| f64x2_add(f64x2_mul(s, q), f64x2_splat(x)));
    let p = f64x2_mul(r, horner(&[1.26177193074810590878e-4, 3.02994407707441961300e-2, 9.99999999999999999910e-1]));
    let d = horner(&[3.00198505138664455042e-6, 2.52448340349684104192e-3, 2.27265548208155028766e-1, 2.00000000000000000009e0]);
    let y = f64x2_div(p, f64x2_sub(d, p));
    let y = f64x2_add(f64x2_add(y, y), f64x2_splat(1.0));
    // 2^k を掛ける。k + 1.5 x 2^52 の下の桁が、そのまま整数の k になる
    let e = i64x2_shl(i64x2_add(f64x2_add(k, f64x2_splat(6755399441055744.0)), i64x2_splat(1023)), 52);
    let y = f64x2_mul(y, e);
    let y = v128_bitselect(y, f64x2_splat(f64::INFINITY), f64x2_le(x, f64x2_splat(709.0)));
    v128_and(y, f64x2_ge(x, f64x2_splat(-708.0)))
}

/// out[e] = exp((T x s[e] - h[e]) x c)
pub fn weights(h: &[f64], s: &[f64], t: f64, c: f64, out: &mut Vec<f64>) {
    let n = h.len();
    assert!(s.len() == n);
    out.clear();
    out.reserve(n + 1);
    let (vt, vc) = (f64x2_splat(t), f64x2_splat(c));
    // SAFETY: 読むのは長さ n の範囲だけ。書くのは、n + 1 個ぶん確保した範囲だけ
    unsafe {
        let mut e = 0;
        while e + 2 <= n {
            let x = f64x2_sub(f64x2_mul(vt, v128_load(s.as_ptr().add(e) as *const v128)), v128_load(h.as_ptr().add(e) as *const v128));
            v128_store(out.as_mut_ptr().add(e) as *mut v128, exp2(f64x2_mul(x, vc)));
            e += 2;
        }
        if e < n {
            *out.as_mut_ptr().add(e) = exp((t * s[e] - h[e]) * c);
        }
        out.set_len(n);
    }
}

#[inline]
pub fn exp(x: f64) -> f64 {
    f64x2_extract_lane::<0>(exp2(f64x2_splat(x)))
}

/// 減少する関数 f(t) = 0 の解。割線法で進み、うまく進めないときは区間を二分する。t は最初に調べる値。解が lo より下なら -inf
/// (hybrid.falling と同じ手順なので、最後の値も同じになる)
pub fn falling(mut f: impl FnMut(f64) -> f64, mut t: f64, mut lo: f64, tol: f64) -> f64 {
    let (low, mut hi) = (lo, 130.0);
    let mut old: Option<(f64, f64)> = None;
    for _ in 0..100 {
        let x = f(t);
        if x > 0.0 {
            lo = t
        } else {
            hi = t
        }
        let mut step = match old {
            None => t + 1f64.copysign(x),
            Some((t1, x1)) => {
                let slope = if (x - x1).is_finite() { (x - x1) / (t - t1) } else { 0.0 };
                if slope < -1e-9 { t - x / slope } else { f64::NAN }
            }
        };
        old = Some((t, x));
        if !(lo < step && step < hi) {
            step = 0.5 * (lo + hi);
        }
        if (step - t).abs() < tol || hi - lo < tol {
            return if step > lo + tol || lo > low || f(lo) > 0.0 { step } else { f64::NEG_INFINITY };
        }
        t = step;
    }
    t
}
