//! 鋳型の中から、プライマーが結合する場所を探す。

use crate::cond::Cond;
use crate::math::T0;
use crate::tables::{Tables, BASES, BIT, COMP, E};

/// 塩基の集合 -> 対になる塩基の集合
pub fn comp_set(x: u8) -> u8 {
    if x > 15 { 0 } else { x.reverse_bits() >> 4 }
}

/// 塩基の文字 -> 塩基の集合。読めない文字は 16
pub fn letter_set(c: u8) -> u8 {
    match c.to_ascii_uppercase() {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' | b'U' => 8,
        b'R' => 5,
        b'Y' => 10,
        b'S' => 6,
        b'W' => 9,
        b'K' => 12,
        b'M' => 3,
        b'B' => 14,
        b'D' => 13,
        b'H' => 11,
        b'V' => 7,
        _ => 16,
    }
}

/// 短い鋳型の中で、最もよく合う位置を概算で求めるもの (scan.py の Scanner と同じ値)。鋳型に R や Y などがあるときの、最初の推測に使う
pub struct Approx {
    sets: Vec<u8>,
    stack: Vec<f32>,
    loops: [[f32; 4]; 4],
}

impl Approx {
    pub fn new(t: &Tables, cond: &Cond, sets: &[u8]) -> Approx {
        let (temp, sh) = (50.0 + T0, cond.shift(0.5));
        let g = |e: &E| e[0] - temp * (e[1] + e[2] * sh) + e[3] * cond.ln_na;
        let bases = |s: u8| BASES.into_iter().filter(move |&x| s & BIT[x as usize] != 0);
        let stack = sets.windows(2).map(|w| bases(w[0]).flat_map(|x| bases(w[1]).map(move |y| (x, y))).map(|(x, y)| g(&t.quick(COMP[x as usize], &[], COMP[y as usize], &[]))).fold(f64::INFINITY, f64::min) as f32).collect();
        let mut loops = [[0.0; 4]; 4];
        for (q, v) in t.scan.chunks(24).enumerate() {
            let mut v: Vec<f64> = v.iter().map(g).collect();
            v.sort_by(f64::total_cmp);
            loops[(q + 1) / 4][(q + 1) % 4] = (v[6] - (v[6] - v[5]) * 0.25) as f32; // 0.25 分位点
        }
        Approx { sets: sets.to_vec(), stack, loops }
    }

    /// bottom = 鋳型 (3'->5') の各位置の塩基の集合 -> (dG の概算, 右端の対の鋳型側の位置, プライマー側の位置)
    pub fn best(&self, bottom: &[u8]) -> Option<(f32, usize, usize)> {
        let (m, mut f, mut out) = (bottom.len(), vec![f32::INFINITY; self.sets.len() * bottom.len()], None);
        for (i, &s) in self.sets.iter().enumerate() {
            for (k, &b) in bottom.iter().enumerate() {
                if s & comp_set(b) == 0 {
                    continue;
                }
                let mut x = 0f32;
                for a in 0..4.min(i) {
                    for b in 0..4.min(k) {
                        x = x.min(f[(i - 1 - a) * m + k - 1 - b] + if a + b == 0 { self.stack[i - 1] } else { self.loops[a][b] });
                    }
                }
                f[i * m + k] = x;
            }
        }
        for k in 0..m {
            for i in 0..self.sets.len() {
                let x = f[i * m + k];
                if x <= -1.0 && out.is_none_or(|o: (f32, usize, usize)| x < o.0) {
                    out = Some((x, k, i));
                }
            }
        }
        out
    }
}

// ---------------------------------------------------------------------- 候補の探索
use crate::duplex::first_base;
use crate::math::R;
use crate::tables::{MAX_BULGE, MAX_LOOP, N, NONE};
use core::arch::wasm32::*;

const PAD: usize = 160; // 鋳型の両側に付ける、塩基のない部分。プライマーの長さの上限 80 と、余裕の分
const BLOCK: usize = 4096; // 一度に計算する長さ。CPU のいちばん内側のキャッシュに収める
const PARTS: usize = 9; // 計算に使う配列の数: 4 行分の値、far、drop、best、same、score
const BEHIND: f64 = 4.0; // すぐ近くに、これ (kcal/mol) より強い候補があれば、候補にしない。そこが部位でも、強いほうの候補を正確に計算すれば、たいてい見つかる

/// 1本の鎖 (プライマーと同じ向き)
#[derive(Default)]
pub struct Strand {
    pub sets: Vec<u8>, // 塩基の集合。16 = 種類が分からない
    one: Vec<u8>,      // 塩基の種類: A C G T = 0-3、4 = 対を作らない、5-15 = R や Y など
    two: Vec<u8>,      // 手前の塩基 x 4 + 塩基。どちらかが決まっていなければ 128
    odd: Vec<u8>,      // 手前の塩基か、その塩基が、R や Y などなら 255。1つもなければ空
}

impl Strand {
    pub fn new(sets: Vec<u8>) -> Strand {
        let one_of: [u8; 17] = std::array::from_fn(|x| match x {
            1 => 0,
            2 => 1,
            4 => 2,
            8 => 3,
            0 | 15 | 16 => 4,
            3 | 5 | 6 | 7 => x as u8 + 2, // 5 7 8 9
            x => x as u8 + 1,             // 9-14 -> 10-15
        });
        let letter = |x: u8| if x < 16 && x.count_ones() == 1 { x.trailing_zeros() as u8 } else { 128 };
        let (mut one, mut two) = (vec![4; sets.len() + 2 * PAD], vec![128; sets.len() + 2 * PAD]);
        let mut last = 128;
        for (k, &x) in sets.iter().enumerate() {
            one[PAD + k] = one_of[x as usize];
            let l = letter(x);
            two[PAD + k] = if last | l > 3 { 128 } else { last * 4 + l };
            last = l;
        }
        let mut odd = vec![];
        if one.iter().any(|&x| x > 4) {
            odd = (0..one.len()).map(|k| if one[k] > 4 || k > 0 && one[k - 1] > 4 { 255 } else { 0 }).collect();
        }
        Strand { sets, one, two, odd }
    }

    pub fn len(&self) -> usize {
        self.sets.len()
    }
}

/// ある温度での自由エネルギー
struct At {
    temp: f64,
    shift: f64,
    na: f64,
}

impl At {
    fn g(&self, e: E) -> f64 {
        e[0] + e[3] * self.na - self.temp * (e[1] + e[2] * self.shift)
    }

    /// 割合 w で混ざっているものをまとめた自由エネルギー
    fn mix(&self, x: impl Iterator<Item = (f64, f64)>) -> f64 {
        let rt = R * self.temp;
        -rt * x.map(|(g, w)| w * (-g / rt).exp()).sum::<f64>().ln()
    }
}

/// 行 (プライマーの塩基 i と、鋳型の位置 k の対) ごとの、エネルギーの得 (目盛り)。t = 鋳型の塩基。[ ] の中の塩基で引く
struct Gain {
    start: v128, // [t[k-1], t[k]] ここが左端になるとき
    right: v128, // [t[k], t[k+1]] ここが右端になるとき
    stack: v128, // [t[k-1], t[k]] 手前の対に続くとき。以下、間に (プライマー側 x 鋳型側) の塩基が残るとき
    l11: v128,   // [t[k-1], t[k]]
    l01: v128,   // [t[k-1], t[k]]
    l21: v128,   // [t[k-1], t[k]]
    l02: v128,   // [t[k-2], t[k-1]]
    l12: v128,   // [t[k-2], t[k-1]]
    l22: v128,   // [t[k-2], t[k-1]]
    l10: v128,
    l20: v128,
    open: v128,  // [t[k], t[k+1]] ここから、もっと大きいループが始まるとき
    close: v128, // [t[k-1], t[k]] ここで、もっと大きいループが終わるとき
    l03: v128,   // 鋳型側だけに 3 塩基以上が残るとき
    drop: v128,  // [t[k-1], t[k]] ここから、プライマー側だけに 3 塩基以上が残るループが始まるとき
    pick: v128,  // [t[k-1], t[k]] それが終わるとき
}

impl Gain {
    fn new([start, right, stack, l11, l01, l21, l02, l12, l22, l10, l20, open, close, l03, drop, pick]: [v128; 16]) -> Gain {
        Gain { start, right, stack, l11, l01, l21, l02, l12, l22, l10, l20, open, close, l03, drop, pick }
    }
}

struct Row {
    valid: v128, // 塩基の種類 -> 対になるか
    gain: Gain,
    most: Gain, // それぞれの表の最大値。鋳型の塩基が R や Y などのときに使う
}

/// 1本のプライマーが、ある温度で鋳型の半分に結合しうる場所を探すための表。分配関数の対数を、8 ビットの目盛りで計算する
pub struct Scan {
    pub unit: f64, // 1目盛りの大きさ (kcal/mol)
    rows: Vec<Row>,
    log: v128,       // 対数の和の補正: 差 / 2 (目盛り) -> 大きいほうに足す値
    more: [v128; 4], // もっと大きいループの、大きさによる損: プライマー側1塩基ごと、鋳型側の余分 1・2・4 塩基
    slip: [v128; 4], // 片側だけに 3 塩基残る場合と比べた、4・5・6 塩基のときの損と、1 塩基ごとの損
    base: i8,
    limit: i8,
    behind: v128,      // BEHIND の目盛り
    points: [v128; 4], // 一致率の上限の計算に使う、対1つの点と、鋳型側だけに 1・2・4 塩基が余るときの減点
    least: v128,       // 一致率が足りるのに要る点
    work: Vec<v128>, // 計算に使う配列
}

fn vector(v: [i8; 16]) -> v128 {
    // SAFETY: 16 バイトの配列を読むだけ
    unsafe { v128_load(v.as_ptr() as *const v128) }
}

fn table(x: [f64; 16], unit: f64) -> v128 {
    vector(x.map(|g| (-g / unit).round().clamp(-128.0, 127.0) as i8))
}

/// 2つの値 (対数) の、和の対数
#[inline(always)]
fn add_log(log: v128, a: v128, b: v128) -> v128 {
    let m = i8x16_max(a, b);
    let d = u8x16_avgr(i8x16_sub(m, i8x16_min(a, b)), i8x16_splat(0));
    i8x16_add_sat(m, u8x16_swizzle(log, d))
}

/// 1つ手前の 16 か所 a と、いまの 16 か所 b から、N 塩基手前の 16 か所
macro_rules! back {
    (1, $a:expr, $b:expr) => { i8x16_shuffle::<15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30>($a, $b) };
    (2, $a:expr, $b:expr) => { i8x16_shuffle::<14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29>($a, $b) };
    (4, $a:expr, $b:expr) => { i8x16_shuffle::<12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27>($a, $b) };
}

impl Scan {
    /// need = 全構造をまとめたエネルギー (会合の項は含まない) が、これより低ければ候補にする。min_id = 整列の一致率 (0-1) の下限
    pub fn new(t: &Tables, cond: &Cond, sets: &[u8], tc: f64, shift: f64, need: f64, min_id: f64) -> Scan {
        let (n, at, inf) = (sets.len(), At { temp: cond.kelvin(tc), shift, na: cond.ln_na }, f64::INFINITY);
        let rt = R * at.temp;
        let bases = |s: u8| BASES.into_iter().filter(move |&x| s & BIT[x as usize] != 0);
        let comp = |x: u8| COMP[x as usize];
        let share: Vec<f64> = sets.iter().map(|x| 1.0 / x.count_ones() as f64).collect();
        let near = |i: Option<usize>| i.and_then(|i| sets.get(i)).map_or(NONE, |&x| if x.count_ones() > 1 { N } else { first_base(x) });
        let min = |x: &mut dyn Iterator<Item = f64>| x.fold(inf, f64::min);
        // 対 r (下の塩基 bl) と対 i (br) の間のループ。inside = 下の鎖の塩基。プライマー側の混合塩基は、まとめる
        let gap = |r: usize, i: usize, bl: u8, br: u8, inside: &[u8]| -> f64 {
            let l1 = i - r - 1;
            if l1 == 0 {
                return at.g(t.quick(bl, &[], br, inside));
            }
            let mut l: Vec<u8> = sets[r + 1..i].iter().map(|&x| first_base(x)).collect();
            let w = if l1 == 1 { share[r + 1] } else { share[r + 1] * share[i - 1] };
            let mut all = vec![];
            for u in bases(sets[r + 1]).filter(|&u| inside.first().is_none_or(|&x| x != comp(u))) {
                for v in bases(sets[i - 1]).filter(|&v| (l1 > 1 || u == v) && inside.last().is_none_or(|&x| x != comp(v))) {
                    (l[0], l[l1 - 1]) = (u, v);
                    all.push((at.g(t.quick(bl, &l, br, inside)), w));
                }
            }
            at.mix(all.into_iter())
        };
        // もっと大きいループ (ほとんどは内部ループ) は、両端の段と、大きさによる項の和。大きさの項を c0 + l1 x more[0] + (鋳型側の余分) で下から押さえる
        let size = |l1: usize, l2: usize| at.g(t.wide(l1, l2));
        let least = |l1: usize| min(&mut (1..=l1.min(MAX_LOOP - l1)).filter(|&l2| (l1, l2) != (3, 3)).map(|l2| size(l1, l2)));
        let row = min(&mut (4..MAX_LOOP).map(|l1| (least(l1) - least(3)) / (l1 - 3) as f64));
        let c0 = least(3) - 3.0 * row;
        let extra = |h: usize| min(&mut (1..MAX_LOOP).filter(|&l1| 2 * l1 + h <= MAX_LOOP && l1 + h > 2).map(|l1| size(l1, l1 + h) - c0 - row * l1 as f64));
        let (e1, e2) = (extra(1).max(0.0), extra(2).max(0.0));
        let e4 = min(&mut (4..8).map(|h| extra(h) - (h & 1) as f64 * e1 - (h >> 1 & 1) as f64 * e2)).max(0.0);

        // 片側だけに 3 塩基以上が残るループ (バルジ) は、両端の対の種類による項と、大きさによる項の和
        let bulge = |n: usize, bl: u8, br: u8| at.g(t.quick(bl, &[0; MAX_BULGE][..n], br, &[]));
        let [s4, s5, s6] = [4, 5, 6].map(|n| bulge(n, 0, 0) - bulge(3, 0, 0));

        // [左の対の塩基, 右の対の塩基] を決めずに、最もよいものを使う
        let (mut raw, mut best, mut worst) = (vec![], 0f64, 0f64);
        for i in 0..n {
            let own = rt * -share[i].ln();
            let end = |side: usize, v: u8, a: u8, b: u8| {
                let [h, s] = t.end(side, comp(v), a, b);
                h - at.temp * s
            };
            // f(鋳型の塩基 x, y)。対になれない塩基なら、使わないので 0 にする
            let all = |ok: bool, f: &dyn Fn(u8, u8) -> f64| -> [f64; 16] { std::array::from_fn(|q| if ok { f(BASES[q / 4], BASES[q % 4]) } else { inf }) };
            let pair = |i: usize, b: u8, f: &dyn Fn() -> f64| if sets[i] & BIT[b as usize] != 0 { f() } else { inf };
            // 間に l1 x inside の塩基が残るループ
            let loops = |l1: usize, v: u8, inside: &[u8]| min(&mut bases(sets[i - 1 - l1]).map(|a| gap(i - 1 - l1, i, comp(a), comp(v), inside))) + own;
            let any = |l1: usize, inside: &[u8]| min(&mut bases(sets[i]).map(|v| loops(l1, v, inside)));
            let start = all(true, &|u, v| pair(i, v, &|| end(0, v, near(i.checked_sub(1)), comp(u)) + own));
            let right = all(true, &|v, w| pair(i, v, &|| end(1, v, near(Some(i + 1)), comp(w))));
            let v = [
                all(i > 0, &|u, v| pair(i, v, &|| pair(i - 1, u, &|| gap(i - 1, i, comp(u), comp(v), &[]) + own))),
                all(i > 1, &|u, v| pair(i, v, &|| loops(1, v, &[comp(u)]))),
                all(i > 0, &|u, v| pair(i, v, &|| loops(0, v, &[comp(u)]))),
                all(i > 2, &|u, v| pair(i, v, &|| loops(2, v, &[comp(u)]))),
                all(i > 0, &|u, w| any(0, &[comp(u), comp(w)])),
                all(i > 1, &|u, w| any(1, &[comp(u), comp(w)])),
                all(i > 2, &|u, w| any(2, &[comp(u), comp(w)])),
                [if i > 1 { any(1, &[]) } else { inf }; 16],
                [if i > 2 { any(2, &[]) } else { inf }; 16],
                all(i + 1 < n, &|v, w| pair(i, v, &|| at.mix(bases(sets[i + 1]).filter(|&u| w != u).map(|u| (at.g(t.step(comp(v), u, comp(w))), share[i + 1]))))),
                all(i > 0, &|u, v| pair(i, v, &|| at.mix(bases(sets[i - 1]).filter(|&w| u != w).map(|w| (at.g(t.step(v, comp(u), w)), share[i - 1]))) + own + c0)),
                [if i > 0 { min(&mut bases(sets[i]).flat_map(|v| bases(sets[i - 1]).map(move |u| (u, v))).map(|(u, v)| at.g(t.quick(comp(u), &[], comp(v), &[0; 3])))) + own } else { inf }; 16],
                all(true, &|_, v| pair(i, v, &|| bulge(3, comp(v), 0))),
                all(i > 3, &|_, v| pair(i, v, &|| bulge(3, 0, comp(v)) - bulge(3, 0, 0) + own)),
            ];
            best = v.iter().flatten().fold(best, |m, x| m.max(-x));
            worst = start.iter().filter(|x| x.is_finite()).fold(worst, |m, x| m.max(*x));
            let mut all = vec![start, right];
            all.extend(v);
            raw.push(all);
        }
        let unit = ((-need).max(1.0) + best + worst + 0.5) / 250.0;
        let base = (-127.0 + ((best + worst) / unit).ceil()) as i8;
        let rows = raw.into_iter().enumerate().map(|(i, v)| {
            let get = |f: &dyn Fn([f64; 16]) -> v128| Gain::new(std::array::from_fn(|q| f(v[q])));
            let valid = std::array::from_fn(|q| if sets[i] & [1, 2, 4, 8, 0, 3, 0, 5, 6, 7, 9, 10, 11, 12, 13, 14][q] != 0 { 127 } else { -128 });
            Row { valid: vector(valid), gain: get(&|x| table(x, unit)), most: get(&|x| table([x.into_iter().fold(inf, f64::min); 16], unit)) }
        }).collect();
        let cost = |x: f64| i8x16_splat((x / unit).round().min(127.0) as i8);
        // 一致率 = 対の数 / (プライマーの塩基数 + 鋳型側だけに余る塩基の数)。下限に届くのは、(対の数) - 下限 x (余る塩基の数) が、下限 x プライマーの塩基数 以上のとき。
        // 対1つを、なるべく大きい整数の点にする。余る塩基の減点は切り捨てるので、点は大きめに出る
        let (point, min_id) = (250 / n, min_id.clamp(0.0, 1.0));
        let less = (min_id * point as f64) as usize;
        Scan {
            unit, behind: cost(BEHIND), points: [point, less, 2 * less, 4 * less].map(|x| u8x16_splat(x.min(255) as u8)), least: u8x16_splat((min_id * (point * n) as f64 - 1e-6).ceil() as u8),
            rows, base, work: vec![i8x16_splat(-128); PARTS * (BLOCK + 2 * PAD + 64) / 16], limit: (base as f64 + (-need / unit).floor()).clamp(-128.0, 127.0) as i8, more: [cost(row), cost(e1), cost(e2), cost(e4)], slip: [s4, s5, s6, s4.min(s5 / 2.0).min(s6 / 3.0)].map(cost),
            log: vector(std::array::from_fn(|q| (rt / unit * (-(2.0 * q as f64) * unit / rt).exp().ln_1p()).round() as i8)),
        }
    }

    /// 候補の場所 (プライマーの 5' 端が向かい合う位置) と、その強さ (大きいほど強い)
    pub fn find(&mut self, s: &Strand, out: &mut Vec<(isize, u16)>) {
        let n = self.rows.len();
        let mut work = std::mem::take(&mut self.work);
        let (mut at, hi) = (-(n as isize) + 1, s.len() as isize);
        while at < hi {
            let end = (at + BLOCK as isize).min(hi);
            // 塩基の種類が決まっていない所があれば、少し遅いほうで計算する
            let near = |x: isize| (x + PAD as isize).clamp(0, s.odd.len() as isize) as usize;
            if s.odd[near(at - 48)..near(end + n as isize + 64)].iter().any(|&x| x > 0) {
                self.block::<true>(s, at, (end - at) as usize, &mut work, out);
            } else {
                self.block::<false>(s, at, (end - at) as usize, &mut work, out);
            }
            at = end;
        }
        self.work = work;
    }

    /// 位置 from から len か所を調べる。ODD = 鋳型の塩基に R や Y などがある
    fn block<const ODD: bool>(&self, s: &Strand, from: isize, len: usize, work: &mut [v128], out: &mut Vec<(isize, u16)>) {
        const EXTRA: usize = 32; // 位置より手前の、余分な塩基で届きうる範囲
        let n = self.rows.len();
        let width = (len + n + 2 * EXTRA).next_multiple_of(16);
        let size = work.len() / PARTS;
        let first = from + PAD as isize - EXTRA as isize; // 鋳型の、この位置から
        assert!(width + n + 48 <= size * 16 && first > 0 && first as usize + width + 17 <= s.one.len() && s.one.len() == s.two.len());
        for q in 0..PARTS {
            work[q * size..][..(width + n + 80).div_ceil(16)].fill(i8x16_splat(if q < 7 { -128 } else { 0 }));
        }
        let (base, log, [m1, e1, e2, e4], [s4, s5, s6, more]) = (i8x16_splat(self.base), self.log, self.more, self.slip);
        // SAFETY: work を PARTS 個に分けた1つ1つは、それぞれ size x 16 バイトの領域の、先頭から 32 バイト目を 0 番とする。読み書きするのは -16 から width + n + 16 まで。
        // one と two は、first の 1 つ手前から first + width + 17 まで読む。どちらも、上の assert の範囲に収まる
        unsafe {
            let p = work.as_mut_ptr() as *mut i8;
            let part = |q: usize| p.add(q * size * 16 + 32);
            let (far, drop, best) = (part(4), part(5), part(6));
            let (one, two) = (s.one.as_ptr().add(first as usize), s.two.as_ptr().add(first as usize));
            let odd = if ODD { s.odd.as_ptr().add(first as usize) } else { std::ptr::null() };
            let load = |p: *const i8, k: usize, back: usize| v128_load(p.add(k).sub(back) as *const v128);
            for (i, r) in self.rows.iter().enumerate() {
                let [now, up1, up2, up3] = [0, 3, 2, 1].map(|q| part((i + q) % 4));
                let mut last = [i8x16_splat(-128); 5]; // 1つ手前の 16 か所の途中の値
                let sum = best.offset(n as isize - 1 - i as isize);
                let four = &self.rows[i.saturating_sub(4)];
                for k in (0..width).step_by(16) {
                    // 表を引く塩基の組: t[k-2], t[k-1] と、t[k-1], t[k] と、t[k], t[k+1]
                    let pair = |d: isize| {
                        let at = |p: *const u8| v128_load(p.add(k).offset(d) as *const v128);
                        (at(two), if ODD { at(odd) } else { i8x16_splat(0) })
                    };
                    let (c0, c, c1) = (pair(-1), pair(0), pair(1));
                    macro_rules! gain {
                        ($r:expr, $x:ident, $c:expr) => {{
                            let g = u8x16_swizzle($r.gain.$x, $c.0);
                            if ODD { v128_bitselect($r.most.$x, g, $c.1) } else { g }
                        }};
                    }
                    let old = load(far, k, 0);
                    let skip = back!(1, last[3], old); // 1つ手前の行の、1つ手前の位置
                    let add = |x: v128, g: v128| i8x16_add_sat(x, g);
                    // いろいろなループを経て、この対に来るもの
                    let mut x = i8x16_max(add(load(up2, k, 2), gain!(r, l11, c)), add(load(up1, k, 2), gain!(r, l01, c)));
                    x = i8x16_max(x, i8x16_max(add(load(up3, k, 2), gain!(r, l21, c)), add(load(up1, k, 3), gain!(r, l02, c0))));
                    x = i8x16_max(x, i8x16_max(add(load(up2, k, 3), gain!(r, l12, c0)), add(load(up3, k, 3), gain!(r, l22, c0))));
                    x = i8x16_max(x, i8x16_max(add(load(up2, k, 1), r.gain.l10), add(load(up3, k, 1), r.gain.l20)));
                    x = i8x16_max(x, add(skip, gain!(r, close, c)));
                    // 鋳型側だけに 3-6 塩基が残るもの
                    let b = i8x16_max(load(up1, k, 4), i8x16_sub_sat(load(up1, k, 5), s4));
                    let b = i8x16_max(b, i8x16_max(i8x16_sub_sat(load(up1, k, 6), s5), i8x16_sub_sat(load(up1, k, 7), s6)));
                    x = i8x16_max(x, add(b, r.gain.l03));
                    // プライマー側だけに 3 塩基以上が残るもの。now には、まだ 4 行前の値が入っている (始めの 4 行では -128)
                    let j = i8x16_max(add(load(now, k, 0), gain!(four, drop, c)), i8x16_sub_sat(load(drop, k, 0), more));
                    v128_store(drop.add(k) as *mut v128, j);
                    x = i8x16_max(x, add(back!(1, last[4], j), gain!(r, pick, c)));
                    // 手前の対に続くものと、ここから始まるもの
                    x = add_log(log, x, add_log(log, add(load(up1, k, 1), gain!(r, stack, c)), add(base, gain!(r, start, c))));
                    x = i8x16_min(x, u8x16_swizzle(r.valid, v128_load(one.add(k) as *const v128)));
                    v128_store(now.add(k) as *mut v128, x);
                    // ここで終わるもの
                    let to = sum.add(k) as *mut v128;
                    v128_store(to, add_log(log, v128_load(to), add(x, gain!(r, right, c1))));
                    // ここから大きいループに入るもの。鋳型側は7塩基まで余分に進める
                    let a = add(x, gain!(r, open, c1));
                    let b = i8x16_max(a, i8x16_sub_sat(back!(1, last[0], a), e1));
                    let d = i8x16_max(b, i8x16_sub_sat(back!(2, last[1], b), e2));
                    let e = i8x16_max(d, i8x16_sub_sat(back!(4, last[2], d), e4));
                    v128_store(far.add(k) as *mut v128, i8x16_max(e, i8x16_sub_sat(i8x16_max(old, skip), m1)));
                    last = [a, b, d, old, j];
                }
            }
            // 一致率の点。same = 手前の行までの、その位置までで最もよい点、score = 右端の対の位置ごとの、最もよい点
            let (same, score, [point, c1, c2, c4]) = (part(7), part(8), self.points);
            for (i, r) in self.rows.iter().enumerate() {
                let (to, mut last) = (score.offset(n as isize - 1 - i as isize), [u8x16_splat(0); 4]);
                for k in (0..width).step_by(16) {
                    let (old, to) = (load(same, k, 0), to.add(k) as *mut v128);
                    let skip = back!(1, last[0], old);
                    let can = i8x16_gt(u8x16_swizzle(r.valid, v128_load(one.add(k) as *const v128)), i8x16_splat(0));
                    let pair = v128_and(u8x16_add_sat(skip, point), can);
                    v128_store(to, u8x16_max(v128_load(to), pair));
                    // 対になるか、ならないか、プライマー側だけが余るか。その後に、鋳型側だけに7塩基まで余るもの
                    let a = u8x16_max(u8x16_max(pair, skip), old);
                    let b = u8x16_max(a, u8x16_sub_sat(back!(1, last[1], a), c1));
                    let c = u8x16_max(b, u8x16_sub_sat(back!(2, last[2], b), c2));
                    v128_store(same.add(k) as *mut v128, u8x16_max(c, u8x16_sub_sat(back!(4, last[3], c), c4)));
                    last = [old, a, b, c];
                }
            }
            // 右端の対の位置が、16 塩基手前から続く 32 か所にある構造を、まとめた値。窓の中には、右端がずれた構造もできるので、広くまとめる。
            // 1、2、4、8、16 か所先の値を、順に足していく
            let (start, wide) = (EXTRA + n - 1, far); // best と score の番号 = 位置 - from + start。far は、もう使わない
            for d in [1, 2, 4, 8, 16] {
                let of = if d == 1 { best } else { wide };
                for k in (start - 16..start + len + 16).step_by(16) {
                    v128_store(wide.add(k) as *mut v128, add_log(log, load(of, k, 0), load(of, k + d, 0)));
                }
            }
            self.pick([best, wide.sub(16), score].map(|p| p.add(start) as *const i8), from, len, out);
        }
    }

    /// 位置 from から len か所の best (そこに右端が来る構造をまとめた値)、wide (前後もまとめた値)、score (一致率の点) から、候補を選ぶ
    ///
    /// # Safety
    /// 3つとも、8 つ手前から len + 40 まで読めること
    unsafe fn pick(&self, [best, wide, score]: [*const i8; 3], from: isize, len: usize, out: &mut Vec<(isize, u16)>) {
        for k in (0..len).step_by(16) {
            let load = |p: *const i8, d: isize| v128_load(p.add(k).offset(d) as *const v128);
            let same = |d| u8x16_ge(load(score, d), self.least);
            let strong = v128_and(same(0), i8x16_ge(load(wide, 0), i8x16_splat(self.limit)));
            if !v128_any_true(strong) {
                continue;
            }
            // 近くの候補より、あまり弱くない所。一致率の点が足りない位置は、候補にならないので、比べない
            let rival = |d| v128_bitselect(load(best, d), i8x16_splat(-128), same(d));
            let near = i8x16_ge(i8x16_add_sat(load(best, 0), self.behind), (-7..8).map(rival).fold(rival(-8), |a, b| i8x16_max(a, b)));
            let mut hit = i8x16_bitmask(v128_and(strong, near)) as u32 & if len - k < 16 { (1 << (len - k)) - 1 } else { 0xFFFF };
            while hit != 0 {
                let q = k + hit.trailing_zeros() as usize;
                hit &= hit - 1;
                out.push((from + q as isize, ((*best.add(q) as i16 + 128) as u16) << 8 | *score.add(q) as u8 as u16));
            }
        }
    }
}

/// 位置 off の部位を計算するときに切り出す範囲。両側に6塩基の余裕をとる -> (始まり, 両隣の塩基も付けた、向かい合う鎖 (3'->5') の塩基の集合)
pub fn window(s: &[u8], off: isize, n: usize) -> (usize, usize, Vec<u8>) {
    let (a, b) = ((off - 6).max(0) as usize, (off + n as isize + 6).clamp(0, s.len() as isize) as usize);
    let side = |x: u8| if x.count_ones() == 1 { comp_known(x) } else { 16 };
    let mut out = Vec::with_capacity(b - a + 2);
    if a > 0 {
        out.push(side(s[a - 1]));
    }
    out.extend(s[a..b].iter().map(|&x| comp_known(x)));
    if b < s.len() {
        out.push(side(s[b]));
    }
    (a, (a > 0) as usize, out)
}

/// 向かい合う塩基の集合。分からないものは 16
pub fn comp_known(x: u8) -> u8 {
    if x == 0 || x > 14 { 16 } else { comp_set(x) }
}
