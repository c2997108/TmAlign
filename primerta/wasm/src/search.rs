//! 鋳型全体から、プライマーが結合する部位を探す。
//!
//! 位置 off の窓 = プライマーの 5' 端が off に向かい合うときに覆う範囲と、その両側の 6 塩基。窓を1つずつ計算して、表示する構造の右端の対が、
//! ちょうど off を示すものを部位とする。中心からずれた窓だと、部位の端が切れて鋳型の折りたたみが減り、Tm が実際より高く出ることがあるため。
//! 半分より多く重なる部位は、結合の強いほうだけを残す。
//!
//! 1. Scan が、すべての位置で、結合の強さと、整列の一致率の上限を概算し、見込みのある位置だけを残す
//! 2. 残った位置を、強そうな順に調べる。見つかった部位と半分より多く重なる位置は、それより強くなる見込みがなければ調べない
//! 3. Sieve が、その窓の結合の dG と折りたたみを手早く計算し、足りないものを除く。残った窓だけを、正確に計算する。その構造が
//!    別の位置を示すなら、示された位置の窓も、手早い計算の結果によらず、正確に計算する
//!
//! 概算で除くので、見落としがありうる。Tm の下限が 30 C、一致率の下限が 65 % のとき、すべての窓を1つずつ計算した結果 (部位 約 18,000 か所) と比べると
//! 見落としはなく、余裕 (SLACK など) を大きくした計算の結果 (約 104,000 か所) と比べると 9 か所 (30-35 C) だった。一致率の下限を 50 % にすると
//! 0.02 % で、時間は、混合塩基の多いプライマーでは約4倍かかる

use crate::cond::Cond;
use crate::duplex::first_base;
use crate::math::{exp, R};
use crate::pcr::{Eval, Primer};
use crate::scan::{window, Scan, Strand};
use crate::tables::{Tables, BASES, BIT, COMP, E, N, NONE, WANT};
use std::collections::{BTreeMap, HashMap, HashSet};

const SLACK: f64 = 1.5; // Scan の概算が、正確な値より弱く出る分 (kcal/mol)。まれに、これより弱く出るので、見落としがありうる
const LOOSE: f64 = 2.5; // 混合塩基があるときに、鋳型の折りたたみで候補を除く余裕 (kcal/mol)。折りたたむ範囲が、少しずれることがあるため
const CLOSE: f64 = 1.5; // 混合塩基があるときに、2つの構造のどちらが安定かを、手早い計算では決められない差 (kcal/mol)
const WEAK: f64 = 2.5; // 見つかった部位と重なる位置は、Scan の概算が、その部位よりこれ (kcal/mol) を超えて弱ければ調べない
const CLEAR: f64 = 0.2; // 見つかった部位とほとんど同じ窓は、結合が、その部位よりこれ (kcal/mol) を超えて強くなければ調べない
const KEEP: usize = 20_000; // 計算したことを覚えておく窓の数

/// 温度を決めて、部位の二重鎖を計算するもの。Duplex を作るより、ずっと速い。
/// BEST = false なら全構造をまとめた dG (Duplex::dg と同じ値)、true なら最も安定な構造 (Duplex::best) の両端の位置を求める。
///
/// 混合塩基があるときは、1つの塩補正 (shift) で代表するので、Duplex の値とは少し違う。大きいループの重みが (左端の段) x (大きさ) x (右端の段) に
/// 分かれることを使って、ループを1つずつ数えずに計算する
struct Sieve<const BEST: bool> {
    sets: Vec<u8>,
    shift: f64, // 塩補正
    ln_na: f64,
    kelvin: f64,
    init: f64,                             // 会合の項
    ends: [Vec<f64>; 2],                   // [プライマーの位置][対の塩基][外側の塩基] の重み
    share: Vec<f64>,                       // 混合塩基の中の1種類の割合
    small: Vec<f64>,                       // 小さいループの重み。初めて出てきたときに計算する (NaN = まだ)
    size: [[f64; 10]; 10],                 // 大きいループの、大きさによる重み。size[a] は、プライマー側が a 塩基、鋳型側が 10-a, ..., 1 塩基のもの
    step: [Vec<[f64; 4]>; 2],              // その左端と右端の段 [プライマーの位置][対の塩基][内側の塩基]。プライマーの内側の塩基ごと
    bulge: ([f64; 5], [f64; 5], [f64; 4]), // 片側だけに 3-6 塩基が残るループの、両端の対と大きさによる重み
    z: [Vec<f64>; 3],
    from: Vec<i16>, // BEST のとき: その対までの最も安定な構造の、左端の対の位置
}

// 小さいループ (プライマー側 x 鋳型側) の、表の中での始まり。鋳型側の内側の塩基ごとに 1・5・25・125 通りある
const S00: usize = 0;
const S10: usize = 1;
const S20: usize = 2;
const S01: usize = 3;
const S11: usize = 8;
const S02: usize = 13;
const S22: usize = 38;
const S33: usize = 63;
const SMALL: usize = 188;
const EDGE: usize = 11; // 計算に使う配列の、上と左の余白
const INDEX: [usize; 7] = [0, 1, 2, 0, 3, 0, 0]; // 塩基の番号 -> 0-3

/// 構造の端の位置は、プライマーと鋳型の対の番号の差 (鋳型 - プライマー) で表す
impl<const BEST: bool> Sieve<BEST> {
    fn new(t: &Tables, cond: &Cond, sets: &[u8], shift: f64, tc: f64) -> Self {
        let (n, kelvin) = (sets.len(), cond.kelvin(tc));
        let c = 1.0 / (R * kelvin);
        let near = |i: Option<usize>| i.and_then(|i| sets.get(i)).map_or(NONE, |&x| if x.count_ones() > 1 { N } else { first_base(x) });
        let ends = [0, 1].map(|side| {
            (0..n * 5 * 7).map(|q| {
                let [h, s] = t.end(side, (q / 7 % 5) as u8, near(if side == 0 { (q / 35).checked_sub(1) } else { Some(q / 35 + 1) }), (q % 7) as u8);
                exp((kelvin * s - h) * c)
            }).collect()
        });
        let w = |e: E| exp((kelvin * (e[1] + e[2] * shift) - (e[0] + e[3] * cond.ln_na)) * c);
        let share: Vec<f64> = sets.iter().map(|x| 1.0 / x.count_ones().max(1) as f64).collect();
        let step = [0, 1].map(|side| {
            (0..n * 25).map(|q| {
                let (i, b, y) = (q / 25, (q / 5 % 5) as u8, (q % 5) as u8); // b = 対の下の塩基、y = その内側の塩基
                let next = if side == 0 { i + 1 } else { i.wrapping_sub(1) };
                let ok = |u: u8| next < n && b != N && sets[next] & BIT[u as usize] != 0 && u != COMP[y as usize];
                BASES.map(|u| if !ok(u) { 0.0 } else { w(if side == 0 { t.step(b, u, y) } else { t.step(COMP[b as usize], y, u) }) * share[next] })
            }).collect()
        });
        let size = std::array::from_fn(|a| std::array::from_fn(|q| if a == 0 || a + q > 9 || a <= 3 && 10 - a - q == a { 0.0 } else { w(t.wide(a, 10 - a - q)) }));
        let bulge = |x: u8, y: u8, l: usize| w(t.quick(COMP[x as usize], &[0; 6][..l], COMP[y as usize], &[]));
        let all = |f: &dyn Fn(u8) -> f64| std::array::from_fn(|x| if x == N as usize { 0.0 } else { f(x as u8) });
        let bulge = (all(&|x| bulge(x, 0, 3)), all(&|y| bulge(0, y, 3) / bulge(0, 0, 3)), [3, 4, 5, 6].map(|l| bulge(0, 0, l) / bulge(0, 0, 3)));
        Sieve {
            sets: sets.to_vec(), shift, ln_na: cond.ln_na, kelvin, init: t.init[0] - kelvin * (t.init[1] + cond.end_shift), ends, share, small: vec![f64::NAN; n * SMALL * 16], size, step, bulge,
            z: Default::default(), from: vec![],
        }
    }

    /// 同じ対になるものをまとめる: 重みの和か、最大値
    fn join(x: impl Iterator<Item = f64>) -> f64 {
        x.fold(0.0, |a, b| if BEST { a.max(b) } else { a + b })
    }

    /// b = 相手の鎖 (3'->5') の塩基の番号 -> [最も安定な構造, その中で右端の対が位置 at にあるもの] の (重み, 左端の対の位置, 右端の対の位置)。
    /// BEST = false なら、1つ目の重みが全構造の重みの和で、ほかは使わない
    fn run(&mut self, t: &Tables, b: &[u8], at: isize) -> [(f64, isize, isize); 2] {
        let (n, m, w) = (self.sets.len(), b.len(), b.len() + EDGE);
        let (mut z, mut from) = (std::mem::take(&mut self.z), std::mem::take(&mut self.from));
        for x in &mut z {
            x.clear();
            x.resize((n + EDGE) * w, 0.0);
        }
        if BEST {
            from.resize((n + EDGE) * w, 0);
        }
        // zz = その対を右端とする構造の重み。open と slip は、それに大きいループの左端の段と、片側だけのループの左端の対の重みを掛けたもの
        let [zz, open, slip] = &mut z;
        let (mut top, mut own) = ((0.0, 0, 0), (0.0, 0, 0));
        for i in 0..n {
            let (can, row, single) = (self.sets[i], (i + EDGE) * w, i > 0 && self.sets[i - 1].count_ones() == 1);
            for k in 0..m {
                let br = b[k] as usize;
                if can & WANT[br] == 0 {
                    continue;
                }
                let here = row + k + EDGE;
                let left = if k > 0 { b[k - 1] } else { NONE } as usize;
                let mut x = self.ends[0][(i * 5 + br) * 7 + left];
                let mut start = k as i16 - i as i16;
                // 手前の対 q から続く構造を加える
                macro_rules! add {
                    ($v:expr, $q:expr) => {{
                        let v = $v;
                        if !BEST {
                            x += v;
                        } else if v > x {
                            (x, start) = (v, from[$q]);
                        }
                    }};
                }
                if i > 0 && k > 0 {
                    // 小さいループ
                    macro_rules! small {
                        ($l1:expr, $l2:expr, $q:expr) => {{
                            let (l1, l2) = ($l1, $l2);
                            let at = here - (l1 + 1) * w - l2 - 1;
                            if zz[at] > 0.0 {
                                let q = ((i * 4 + INDEX[b[k - 1 - l2] as usize]) * 4 + INDEX[br]) * SMALL + $q;
                                if self.small[q].is_nan() {
                                    self.small[q] = self.weight(t, i, l1, b[k - 1 - l2], &b[k - l2..k], b[k]);
                                }
                                add!(zz[at] * self.small[q], at);
                            }
                        }};
                    }
                    small!(0, 0, S00);
                    small!(1, 0, S10);
                    small!(2, 0, S20);
                    if k > 1 {
                        small!(0, 1, S01 + left);
                        small!(1, 1, S11 + left);
                    }
                    if k > 2 {
                        let q = b[k - 2] as usize * 5 + left;
                        small!(0, 2, S02 + q);
                        small!(2, 2, S22 + q);
                    }
                    if k > 3 {
                        small!(3, 3, S33 + (b[k - 3] as usize * 5 + b[k - 2] as usize) * 5 + left);
                    }
                    // 両側に塩基が残る、大きいループ
                    let close = &self.step[1][(i * 5 + br) * 5 + left];
                    let (first, last) = (if single { 1 } else { 2 }, Self::join(close.iter().copied()));
                    let mut sum = 0.0;
                    for a in first..=9.min(i) {
                        let end = here - (a + 1) * w - 1;
                        let (far, size) = (&open[end + a - 10..end], &self.size[a][..10 - a]);
                        if !BEST {
                            sum += dot(far, size);
                        } else if most(far, size) * last > x {
                            for (q, (u, v)) in far.iter().zip(size).enumerate() {
                                add!(u * v * last, end + a - 10 + q);
                            }
                        }
                    }
                    if !BEST {
                        x += sum * last;
                    }
                    if !single && i > 1 {
                        // プライマー側に残る1塩基が混合塩基なら、両端の段の塩基が同じになるように、塩基ごとに計算する
                        let end = here - 2 * w - 1;
                        for l2 in 2..=9.min(k - 1) {
                            if zz[end - l2] > 0.0 {
                                let u = &self.step[0][((i - 2) * 5 + b[k - 1 - l2] as usize) * 5 + b[k - l2] as usize];
                                add!(zz[end - l2] * self.size[1][9 - l2] * Self::join(u.iter().zip(close).map(|(u, v)| u * v)) / self.share[i - 1], end - l2);
                            }
                        }
                    }
                    // 片側だけに 3 塩基以上が残るループ
                    let (l, r, s) = &self.bulge;
                    let far = here - w - 1;
                    for (q, s) in s.iter().enumerate() {
                        add!(l[br] * slip[far - 3 - q] * s, far - 3 - q);
                    }
                    if left != N as usize {
                        for a in 3..=6.min(i - 1) {
                            add!(l[COMP[left] as usize] * r[COMP[br] as usize] * zz[far - a * w] * s[a - 3], far - a * w);
                        }
                    }
                }
                x *= self.share[i];
                zz[here] = x;
                if k + 1 < m {
                    open[here] = x * Self::join(self.step[0][(i * 5 + br) * 5 + b[k + 1] as usize].iter().copied());
                }
                slip[here] = x * self.bulge.1[br];
                let end = x * self.ends[1][(i * 5 + br) * 7 + if k + 1 < m { b[k + 1] } else { NONE } as usize];
                if !BEST {
                    top.0 += end;
                } else {
                    from[here] = start;
                    let x = (end, start as isize, k as isize - i as isize);
                    if end > top.0 {
                        top = x;
                    }
                    if x.2 == at && end > own.0 {
                        own = x;
                    }
                }
            }
        }
        (self.z, self.from) = (z, from);
        [top, own]
    }

    /// 構造の重みの和 -> 結合の dG
    fn dg(&self, z: f64) -> f64 {
        if z > 0.0 { self.init - R * self.kelvin * z.ln() } else { f64::INFINITY }
    }

    /// プライマーの i 番目の対と、間に l1 塩基をはさんだ手前の対の間のループの重み。混合塩基の書き分けは、まとめる (Duplex::build と同じ)
    #[cold]
    fn weight(&self, t: &Tables, i: usize, l1: usize, bl: u8, inside: &[u8], br: u8) -> f64 {
        let sets = &self.sets;
        let w = |l: &[u8]| {
            let e = t.quick(bl, l, br, inside);
            exp((self.kelvin * (e[1] + e[2] * self.shift) - (e[0] + e[3] * self.ln_na)) / (R * self.kelvin))
        };
        if l1 == 0 {
            return w(&[]);
        }
        let mut l: Vec<u8> = sets[i - l1..i].iter().map(|&x| first_base(x)).collect();
        let (x1, x2) = (sets[i - l1], sets[i - 1]);
        let part = if l1 == 1 { self.share[i - 1] } else { self.share[i - l1] * self.share[i - 1] };
        let mut all = vec![];
        for u in BASES.into_iter().filter(|&u| x1 & BIT[u as usize] != 0 && inside.first().is_none_or(|&x| u != COMP[x as usize])) {
            for v in BASES.into_iter().filter(|&v| x2 & BIT[v as usize] != 0 && (l1 > 1 || u == v) && inside.last().is_none_or(|&x| v != COMP[x as usize])) {
                (l[0], l[l1 - 1]) = (u, v);
                all.push(part * w(&l));
            }
        }
        Self::join(all.into_iter())
    }
}

/// 同じ長さの配列の、積の和
#[inline(always)]
fn dot(a: &[f64], b: &[f64]) -> f64 {
    use core::arch::wasm32::*;
    let n = a.len().min(b.len());
    let mut s = f64x2_splat(0.0);
    // SAFETY: どちらの配列も、読むのは先頭の n 個だけ
    unsafe {
        let (a, b) = (a.as_ptr(), b.as_ptr());
        for q in (0..n & !1).step_by(2) {
            s = f64x2_add(s, f64x2_mul(v128_load(a.add(q) as *const v128), v128_load(b.add(q) as *const v128)));
        }
        if n & 1 == 1 {
            s = f64x2_add(s, f64x2_mul(v128_load64_zero(a.add(n - 1) as *const u64), v128_load64_zero(b.add(n - 1) as *const u64)));
        }
    }
    f64x2_extract_lane::<0>(s) + f64x2_extract_lane::<1>(s)
}

/// 同じ長さの配列の、積の最大値
fn most(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).fold(0.0, |m, (x, y)| m.max(x * y))
}

/// 位置 off の窓が、CAGCAG... のような繰り返しか: 部位の長さの半分までのどれかの数だけずらすと、6割以上の塩基が一致する
fn repeats(s: &[u8], off: isize, n: usize) -> bool {
    let b = &s[(off - 6).max(0) as usize..(off + n as isize + 6).clamp(0, s.len() as isize) as usize];
    (1..=(n / 2).min(b.len() / 2)).any(|d| 10 * b.iter().zip(&b[d..]).filter(|x| x.0 & x.1 != 0).count() >= 6 * (b.len() - d))
}

/// 鎖 s の中で、対の両端が ends にある構造と同じものが、d だけずれた所にもできるか: 両隣の塩基まで、同じ配列か
pub fn again(s: &[u8], ends: (isize, isize), d: isize) -> bool {
    let base = |k: isize| s.get(k as usize); // 負の数は、大きな数になるので None
    (ends.0 - 1..=ends.1 + 1).all(|k| base(k) == base(k + d))
}

/// 見つかった部位
pub struct Found {
    pub off: isize, // 位置 (プライマーの 5' 端が向かい合う位置。右端の対から数えたもの)
    pub dg: f64,    // 探した温度での、結合の dG (折りたたみの分も含む)
}

/// 窓を1つ、正確に計算した結果
#[derive(Clone, Copy)]
struct Seen {
    off: isize,
    place: isize,         // 表示する構造の右端の対が示す位置
    ends: (isize, isize), // 表示する構造の、両端の対の位置
    same: bool,           // 整列の一致率が足りるか
    dg: f64,              // 結合の dG
    pool: f64,            // そのうち、折りたたみを除いたもの
}

/// 窓に向かい合う鎖 (3'->5') の塩基の集合と、窓の先頭から数えた、その位置 (off)
type View = (Vec<u8>, isize);

/// 窓について計算したこと。同じ配列の窓を計算し直さないように、覚えておく
#[derive(Clone, Copy)]
struct Known {
    pool: f64,                  // 折りたたみを除いた、結合の dG。NaN = まだ計算していない
    own: Option<bool>,          // 最も安定な構造か、それに近いものが、その位置にあるか
    weak: bool,                 // 概算では結合が足りないか。ほかの窓からたどり着いたときは、正確に計算する
    seen: Option<Option<Seen>>, // 正確に計算した結果 (off = 0 で、位置は窓の先頭から数えたもの)。結合が足りなければ Some(None)
}

/// 位置 off の窓 -> (窓の先頭の、鎖の中での位置, 窓)
fn view(s: &Strand, off: isize, n: usize) -> (isize, View) {
    let (from, left, b) = window(&s.sets, off, n);
    let start = from as isize - left as isize;
    (start, (b, off - start))
}

/// 塩基の集合 -> 番号。R や Y など、1つに決まらないものがあれば None。16 (種類が分からない) も1つと数える
fn plain(b: &[u8]) -> Option<Vec<u8>> {
    b.iter().all(|x| x.count_ones() <= 1).then(|| b.iter().map(|&x| first_base(x)).collect())
}

/// 1本のプライマーで、Tm が min_tm (C) 以上、一致率が min_id (0-1) 以上の部位を探すもの
pub struct Finder {
    tc: f64,
    min_id: f64,
    limit: f64, // 鋳型の半分にプライマーが付くときの、結合の dG
    fold: f64,  // そのうち、プライマーの折りたたみに使われる分
    loose: f64, // 鋳型の折りたたみの余裕
    scan: Scan,
    all: Sieve<false>,
    best: [(Sieve<true>, f64); 2], // 50 C と 37 C のもの。数 = 最も安定な構造の重みの何倍までを調べるか
    known: HashMap<View, Known>,
}

impl Finder {
    pub fn new(ev: &Eval, p: &Primer, min_tm: f64, min_id: f64) -> Finder {
        let (shift, limit, fold) = (ev.strongest(p), ev.cond.half_dg(min_tm), ev.least_fold(p, min_tm));
        let all = Sieve::new(&ev.t, &ev.cond, &p.sets, shift, min_tm);
        let scan = Scan::new(&ev.t, &ev.cond, &p.sets, min_tm, shift, limit - fold - all.init + SLACK, min_id);
        // 最も安定な構造は、混ざっている配列の平均の GC 含量で決める
        let gc = p.sets.iter().map(|x| (x & 6).count_ones() as f64 / x.count_ones() as f64).sum::<f64>() / p.len() as f64;
        let (loose, close) = if p.variants > 1.0 { (LOOSE, CLOSE) } else { (1e-6, 1e-9) };
        // 鋳型の折りたたむ範囲は、50 C で最も安定な構造で決まる。表示するのは、37 C で最も安定な構造との差が rules.show までの構造
        let best = [(50.0, close), (37.0, close + ev.t.rules.show)].map(|(tc, within)| {
            let x = Sieve::new(&ev.t, &ev.cond, &p.sets, ev.cond.shift(gc), tc);
            let weight = exp(-within / (R * x.kelvin));
            (x, weight)
        });
        Finder { tc: min_tm, min_id, limit, fold, loose, scan, all, best, known: HashMap::new() }
    }

    /// s から部位を探す
    pub fn find(&mut self, ev: &Eval, p: &Primer, s: &Strand, out: &mut Vec<Found>) {
        let mut cand = vec![];
        self.scan.find(s, &mut cand);
        cand.sort_unstable_by_key(|x| (std::cmp::Reverse(x.1), x.0)); // 強そうな順
        let half = (p.len() as isize - 1) / 2;
        // taken = 部位の位置 -> (部位, 元の候補の強さの概算)。near = そのうち、位置 x と半分より多く重なる、最も強いもの
        let near = |taken: &BTreeMap<isize, (Seen, u8)>, x: isize| taken.range(x - half..=x + half).map(|x| *x.1).reduce(|a, b| if b.0.dg < a.0.dg { b } else { a });
        let (mut done, mut taken, mut sites, mut later) = (HashSet::new(), BTreeMap::new(), vec![], vec![]);
        for (off, score) in cand {
            if done.contains(&off) {
                continue;
            }
            let c = (off, (score >> 8) as u8);
            // 見つかった部位と重なるものは、それより強くなる見込みがなければ、後回しにする
            if self.behind(ev, p, s, c, near(&taken, off)) {
                later.push(c);
            } else if let Some(x) = self.follow(ev, p, s, off, &mut done) {
                taken.insert(x.place, (x, c.1));
                sites.push((x, c.1));
            }
        }
        // 半分より多く重なる部位は、結合の強いほうだけを残す。それで後回しにした理由がなくなった候補があれば、調べてから選び直す
        loop {
            sites.sort_by(|(a, _): &(Seen, u8), (b, _)| a.dg.total_cmp(&b.dg).then(a.off.cmp(&b.off)));
            taken.clear();
            for &x in &sites {
                if near(&taken, x.0.place).is_none() {
                    taken.insert(x.0.place, x);
                }
            }
            let count = sites.len();
            later.retain(|&c| {
                let wait = self.behind(ev, p, s, c, near(&taken, c.0));
                if !wait {
                    sites.extend(self.follow(ev, p, s, c.0, &mut done).map(|x| (x, c.1)));
                }
                wait
            });
            if sites.len() == count {
                break;
            }
        }
        for (x, _) in sites {
            if taken.remove(&x.place).is_some() {
                out.push(Found { off: x.off, dg: x.dg });
            }
        }
    }

    /// 位置 off の窓から始めて、表示する構造が示す位置へ、窓を動かしていく -> 部位。done = 調べた位置
    fn follow(&mut self, ev: &Eval, p: &Primer, s: &Strand, mut off: isize, done: &mut HashSet<isize>) -> Option<Seen> {
        if done.contains(&off) || !self.sift(ev, p, s, off) {
            return None;
        }
        let mut path: Vec<Seen> = vec![];
        loop {
            if let Some(q) = path.iter().position(|x| x.off == off) {
                // 動かなくなった。いくつかの位置を回り続けるときは、その中で最も強いもの
                return path[q..].iter().filter(|x| x.same).copied().reduce(|a, b| if b.dg < a.dg { b } else { a });
            }
            if !done.insert(off) {
                return None; // ここから先は、もう調べてある
            }
            let mut x = self.look(ev, p, s, off)?;
            // CACACA のような繰り返しの中では、いくつかの位置に同じ構造ができる。off の位置にもできるなら、そこを部位とする
            if again(&s.sets, x.ends, off - x.place) {
                x.place = off;
            }
            path.push(x);
            off = x.place;
        }
    }

    /// 候補 (位置, 強さの概算) が、半分より多く重なる部位 near より強くなる見込みがないか
    fn behind(&mut self, ev: &Eval, p: &Primer, s: &Strand, (off, strength): (isize, u8), near: Option<(Seen, u8)>) -> bool {
        let Some((x, best)) = near else { return false };
        if (best as f64 - strength as f64) * self.scan.unit > WEAK {
            return true;
        }
        let (_, view) = view(s, off, p.len());
        let Some(b) = plain(&view.0) else { return false };
        let mut known = self.recall(&view);
        let pool = self.pool(ev, &b, &mut known);
        // ずれが 6 塩基以内なら、窓はほとんど同じで、折りたたみの分もあまり違わないので、それを除いた結合どうしを比べれば足りる。
        // ただし、繰り返しの中では、窓が示す位置が大きくずれるので、足りない
        let close = (off - x.place).abs() <= 6 && !repeats(&s.sets, off, p.len());
        // 結合は、少なくともプライマーの折りたたみの分だけ弱くなるので、それでも部位より弱いなら、強くはならない。ほかの位置を示す窓は、部位にならない
        let weak = if close { pool > x.pool - CLEAR } else { pool + self.fold > x.dg || !self.own(ev, &b, view.1, &mut known) };
        self.remember(view, known);
        weak
    }

    /// 窓について、これまでに計算したこと
    fn recall(&self, view: &View) -> Known {
        self.known.get(view).copied().unwrap_or(Known { pool: f64::NAN, own: None, weak: false, seen: None })
    }

    fn remember(&mut self, view: View, known: Known) {
        if self.known.len() >= KEEP {
            self.known.clear();
        }
        self.known.insert(view, known);
    }

    /// 窓 b の、折りたたみを除いた結合の dG
    fn pool(&mut self, ev: &Eval, b: &[u8], known: &mut Known) -> f64 {
        if known.pool.is_nan() {
            let z = self.all.run(&ev.t, b, 0)[0].0;
            known.pool = self.all.dg(z);
        }
        known.pool
    }

    /// 窓 b の位置 at に、最も安定な構造か、それに近いものがあるか
    fn own(&mut self, ev: &Eval, b: &[u8], at: isize, known: &mut Known) -> bool {
        *known.own.get_or_insert_with(|| {
            let (sieve, within) = &mut self.best[1];
            let [top, own] = sieve.run(&ev.t, b, at);
            own.0 >= top.0 * *within
        })
    }

    /// 位置 off の窓を、正確に計算する必要があるか
    fn sift(&mut self, ev: &Eval, p: &Primer, s: &Strand, off: isize) -> bool {
        let (_, view) = view(s, off, p.len());
        let mut known = self.recall(&view);
        if let Some(x) = known.seen {
            return x.is_some();
        }
        let Some(b) = plain(&view.0) else { return true };
        if known.weak || known.own == Some(false) {
            return false;
        }
        let spare = self.limit - self.fold - self.pool(ev, &b, &mut known);
        let ok = spare >= 0.0 && {
            let (sieve, within) = &mut self.best[0];
            let [top, own] = sieve.run(&ev.t, &b, view.1);
            let fits = |x: (f64, isize, isize)| {
                let site = b[x.1.max(0) as usize..b.len().min((x.2 + p.len() as isize) as usize)].iter().rev().copied().collect();
                ev.fold(p, site).penalty(self.tc) <= spare + self.loose
            };
            own.0 >= top.0 * *within && fits(own) || fits(top)
        };
        known.weak = !ok;
        let ok = ok && self.own(ev, &b, view.1, &mut known);
        self.remember(view, known);
        ok
    }

    /// 位置 off の窓を、正確に計算する。結合が足りなければ None
    fn look(&mut self, ev: &Eval, p: &Primer, s: &Strand, off: isize) -> Option<Seen> {
        let (start, view) = view(s, off, p.len());
        let mut known = self.recall(&view);
        let x = known.seen.unwrap_or_else(|| self.study(ev, p, &view.0));
        known.seen = Some(x);
        self.remember(view, known);
        x.map(|x| Seen { off, place: start + x.place, ends: (start + x.ends.0, start + x.ends.1), ..x })
    }

    /// b = 窓に向かい合う鎖 (3'->5') の塩基の集合
    fn study(&self, ev: &Eval, p: &Primer, b: &[u8]) -> Option<Seen> {
        let pool = ev.pool(p, b);
        let alone = pool.dg(self.tc);
        if alone + self.fold > self.limit {
            return None;
        }
        let d = ev.choose(p, &pool);
        let dg = alone + ev.fold_up(p, pool, d.clone()).penalty(self.tc);
        if dg > self.limit {
            return None;
        }
        let shape = ev.shape(&d);
        let (&(_, from), &(i, to)) = (shape.pairs.first()?, shape.pairs.last()?);
        Some(Seen { off: 0, place: to as isize - i as isize, ends: (from as isize, to as isize), same: shape.identity(p.len()) >= self.min_id - 1e-9, dg, pool: alone })
    }
}
