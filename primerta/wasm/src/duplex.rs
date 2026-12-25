//! 2本の鎖の会合と、1本の鎖の折りたたみの分配関数 (hybrid.py の Duplex と Hairpin)。
//!
//! 塩基対とループを並べる順番も、足し算の順番も、Python 版と同じにしてある。同じ dG の構造が並んだときに、同じものを選ぶため。

use crate::cond::Cond;
use crate::math::{exp, falling, weights, R};
use crate::tables::{Features, Tables, BASES, BIT, COMP, E, MAX_BULGE, MAX_LOOP, N, NONE, WANT};
use std::cell::{OnceCell, RefCell};
use std::rc::Rc;

pub type Pair = (usize, usize); // (プライマー側の番号, 相手側の番号)

/// 1つの二重鎖構造
#[derive(Clone)]
pub struct Structure {
    pub pairs: Vec<Pair>,
    pub dg: f64,
    pub primer: Vec<u8>, // 混合塩基は、この構造で使っている塩基に置き換えてある
    first: usize,        // 最初の対、間のループ、最後の対の番号
    edges: Vec<usize>,
    last: usize,
}

/// ある温度での、最も安定な構造の表
struct Low {
    t: f64,
    start: Vec<f64>, // その対だけの構造の dG
    c: Vec<f64>,     // その対を右端とする、最も安定な構造の dG (右端と会合の項は含まない)
    g: Vec<f64>,     // 各ループの dG
}

/// 最安定構造からの差が小さい構造に出てくる、対とループ
pub struct Near {
    pub start: Vec<(usize, f64)>,
    pub loops: Vec<(usize, usize, f64, usize)>, // (手前の対, 次の対, dG, ループの番号)
    pub ends: Vec<(usize, f64, f64)>,           // (右端になれる対, 右端の項の H, T*S)
}

/// 温度 T での、確率と平均
pub struct Prob {
    pub loops: Vec<f64>,
    pub h: f64, // 全構造の平均 dH
    pub g: f64, // 結合の dG
}

pub struct Duplex {
    pub p: Vec<u8>, // プライマー (5'->3') の塩基の番号。混合塩基は、含まれる塩基の1つ目
    pub b: Vec<u8>, // 相手の鎖 (3'->5')
    pub nodes: Vec<Pair>,
    pub hl: Vec<f64>,
    pub sl: Vec<f64>,
    pub hr: Vec<f64>,
    pub sr: Vec<f64>,
    can: Vec<u8>, // プライマーの各位置に入りうる塩基の集合
    mixed: bool,
    first: Vec<u32>, // 対 q へ来るループは first[q]..first[q + 1]
    src: Vec<u16>,
    alt: Vec<[u8; 2]>, // 混合塩基があるときの、プライマー側の対合しない塩基の両端の書き分け
    h: Vec<f64>,
    s: Vec<f64>,
    raw: Vec<[f64; 2]>, // 塩補正をする前の (dS, 塩補正に使う実効 dH)
    shift: f64,
    hi: f64,
    si: f64,
    zero: f64, // 0 C の絶対温度 (変性剤の分を足したもの)
    low: RefCell<Option<Rc<Low>>>,
    show: OnceCell<Structure>,
}

thread_local! {
    static WORK: RefCell<[Vec<f64>; 4]> = const { RefCell::new([Vec::new(), Vec::new(), Vec::new(), Vec::new()]) };
}

/// 混合塩基の中の1種類の割合 (エントロピーの形)
pub fn share(size: u32) -> f64 {
    R * (1.0 / size.max(1) as f64).ln()
}

fn logaddexp0(x: f64) -> f64 {
    x.max(0.0) + (-x.abs()).exp().ln_1p()
}

impl Duplex {
    /// p = プライマー (5'->3') の各位置に入りうる塩基の集合、b = 相手の鎖 (3'->5') の塩基の番号
    pub fn new(t: &Tables, cond: &Cond, can: &[u8], b: &[u8]) -> Duplex {
        let mixed = can.iter().any(|x| x.count_ones() > 1);
        let mut d = Duplex::build(t, cond, can, b, mixed, None);
        if mixed && !d.nodes.is_empty() {
            // 塩補正は GC 含量によるので、最もよく合う配列に合わせる
            let s = d.best(50.0).unwrap().primer;
            d.salt(cond.shift(gc(s.iter().map(|&x| BIT[x as usize]), s.len())));
        }
        d
    }

    /// 1本の鎖 (5'->3') が自分で折りたたむ構造
    pub fn hairpin(t: &Tables, cond: &Cond, seq: &[u8]) -> Duplex {
        let (n, can) = (seq.len(), seq.iter().map(|&x| BIT[x as usize]).collect::<Vec<_>>());
        let b: Vec<u8> = seq.iter().rev().copied().collect();
        let mut d = Duplex::build(t, cond, &can, &b, false, Some(n));
        for (q, &(i, k)) in d.nodes.iter().enumerate() {
            let j = n - 1 - k;
            let (size, [h, s]) = (j - i - 1, t.end(1, seq[j], NONE, NONE));
            // 末端 A-T の項。3塩基ループはこれだけ、4塩基以上はこれの代わりに閉じ対の内側の末端ミスマッチ
            let fix = match size {
                3 => if seq[i] == 1 { -0.7 } else { 0.2 },
                4 => if seq[i + 1] == 2 && seq[j - 1] == 0 { -0.3 } else { 1.0 },
                _ => 0.6,
            };
            d.hr[q] = if size == 3 { h } else { d.hr[q] - h };
            d.sr[q] = (if size == 3 { s } else { d.sr[q] - s }) - (t.hairpin[size] + fix) / 310.15;
        }
        (d.hi, d.si) = (0.0, 0.0);
        d
    }

    fn build(t: &Tables, cond: &Cond, can: &[u8], b: &[u8], mixed: bool, fold: Option<usize>) -> Duplex {
        let (n, m, p) = (can.len(), b.len(), can.iter().map(|&x| first_base(x)).collect::<Vec<u8>>());
        let (max_loop, max_bulge) = if fold.is_some() { (8, 4) } else { (MAX_LOOP, MAX_BULGE) };
        let pairs = |i: usize, k: usize| can[i] & WANT[b[k] as usize] != 0 && fold.is_none_or(|n| i + k + 4 < n);
        // ループの端に Watson-Crick 対になれる塩基が開いたまま残る状態は数えない
        let open = |i: usize, k: usize| can[i] & !WANT[b[k] as usize] != 0;
        // 位置 k より手前の 11 か所の対 (下の桁が近いほう)。free は、そのうち次の塩基どうしが開いていられるもの
        let w = m + 1;
        let (mut near, mut free, mut number) = (vec![0u16; n * w], vec![0u16; n * w], vec![0u16; n * w]);
        let mut nodes = Vec::with_capacity(n * m / 3);
        for i in 0..n {
            let (mut x, mut y) = (0u16, 0u16);
            for k in 0..m {
                let at = pairs(i, k);
                if at {
                    number[i * w + k] = nodes.len() as u16;
                    nodes.push((i, k));
                }
                x = (x << 1 | at as u16) & 0x7FF;
                y = (y << 1 | (at && i + 1 < n && k + 1 < m && open(i + 1, k + 1)) as u16) & 0x7FF;
                near[i * w + k + 1] = x;
                free[i * w + k + 1] = y;
            }
        }
        let size = nodes.len();
        let share: [f64; 5] = std::array::from_fn(|x| share(x as u32));
        let mut d = Duplex {
            p, b: b.to_vec(), can: can.to_vec(), mixed, first: Vec::with_capacity(size + 1), src: Vec::with_capacity(size * 12), alt: vec![], h: Vec::with_capacity(size * 12),
            s: Vec::with_capacity(size * 12), raw: Vec::with_capacity(size * 12), hl: Vec::with_capacity(size), sl: Vec::with_capacity(size), hr: Vec::with_capacity(size),
            sr: Vec::with_capacity(size), shift: 0.0, hi: t.init[0], si: t.init[1] + cond.end_shift, zero: cond.kelvin(0.0), low: RefCell::new(None), show: OnceCell::new(), nodes,
        };
        let outer = (1u16 << (max_bulge + 1)) - 1;
        for q in 0..size {
            let (i, k) = d.nodes[q];
            d.first.push(d.src.len() as u32);
            if i > 0 && k > 0 {
                let inner = open(i - 1, k - 1);
                for l1 in (0..=max_loop.min(i - 1)).rev() {
                    let r = (i - 1 - l1) * w;
                    let mut x = if l1 == 0 { near[r + k] & outer } else { near[r + k] & (l1 <= max_bulge) as u16 };
                    if l1 > 0 && inner {
                        x |= free[r + k] & ((1u16 << (max_loop - l1 + 1)) - 2);
                    }
                    while x != 0 {
                        let l2 = 15 - x.leading_zeros() as usize;
                        x ^= 1 << l2;
                        let k0 = k - 1 - l2;
                        let from = number[r + k0];
                        let (bl, br, inside) = (b[k0], b[k], &b[k0 + 1..k]);
                        let mut put = |e: E, s: f64| {
                            d.src.push(from);
                            d.h.push(e[0] + e[3] * cond.ln_na);
                            d.raw.push([s, e[2]]);
                        };
                        if !mixed {
                            let e = t.quick(bl, &d.p[i - l1..i], br, inside);
                            put(e, e[1]);
                            continue;
                        }
                        // プライマー側の対合しない塩基は、両端だけを書き分ける (中の塩基は、ほとんど効かない)
                        let own = share[can[i].count_ones() as usize];
                        if l1 == 0 {
                            let e = t.quick(bl, &[], br, inside);
                            put(e, e[1] + 0.0 + own);
                            d.alt.push([0, 0]);
                            continue;
                        }
                        let mut l = [0u8; MAX_LOOP];
                        l[..l1].copy_from_slice(&d.p[i - l1..i]);
                        let (x1, x2) = (can[i - l1], can[i - 1]);
                        let ent = R * (1.0 / (if l1 == 1 { x1.count_ones() } else { x1.count_ones() * x2.count_ones() }) as f64).ln();
                        for u in BASES {
                            if x1 & BIT[u as usize] == 0 || l2 > 0 && u == COMP[inside[0] as usize] {
                                continue;
                            }
                            for v in BASES {
                                if x2 & BIT[v as usize] == 0 || l1 == 1 && u != v || l2 > 0 && v == COMP[inside[l2 - 1] as usize] {
                                    continue;
                                }
                                (l[0], l[l1 - 1]) = (u, v);
                                let e = t.quick(bl, &l[..l1], br, inside);
                                put(e, e[1] + ent + own);
                                d.alt.push([u, v]);
                            }
                        }
                    }
                }
            }
            let at = |x: Option<&u8>, i: usize| x.map_or(NONE, |&x| if mixed && can[i].count_ones() > 1 { N } else { x });
            let (l, r) = (t.end(0, b[k], if i > 0 { at(d.p.get(i - 1), i - 1) } else { NONE }, if k > 0 { b[k - 1] } else { NONE }),
                          t.end(1, b[k], if i + 1 < n { at(d.p.get(i + 1), i + 1) } else { NONE }, if k + 1 < m { b[k + 1] } else { NONE }));
            d.hl.push(l[0]);
            d.sl.push(if mixed { l[1] + share[can[i].count_ones() as usize] } else { l[1] });
            d.hr.push(r[0]);
            d.sr.push(r[1]);
        }
        d.first.push(d.src.len() as u32);
        d.salt(cond.shift(gc(can.iter().copied(), n)));
        d
    }

    fn salt(&mut self, shift: f64) {
        self.shift = shift;
        self.s.clear();
        self.s.extend(self.raw.iter().map(|x| x[0] + x[1] * shift));
        *self.low.get_mut() = None;
    }

    /// 計算に使うループの数 (使うメモリーの目安)
    pub fn loops(&self) -> usize {
        self.src.len()
    }

    pub fn kelvin(&self, tc: f64) -> f64 {
        tc + self.zero
    }

    fn range(&self, q: usize) -> std::ops::Range<usize> {
        self.first[q] as usize..self.first[q + 1] as usize
    }

    // ------------------------------------------------------------------ 分配関数
    /// 会合定数の対数 (1/M)。end3 なら、プライマーの 3' 末端の塩基が対合した構造だけ
    pub fn ln_k(&self, tc: f64, end3: bool) -> f64 {
        if self.nodes.is_empty() {
            return f64::NEG_INFINITY;
        }
        let t = self.kelvin(tc);
        let tot = WORK.with_borrow_mut(|[w, z, right, _]| {
            let c = 1.0 / (R * t);
            self.forward(t, w, z);
            weights(&self.hr, &self.sr, t, c, right);
            let from = if end3 { self.nodes.partition_point(|x| x.0 + 1 < self.p.len()) } else { 0 };
            z[from..].iter().zip(&right[from..]).map(|(x, y)| x * y).sum::<f64>()
        });
        if tot > 0.0 { tot.ln() - (self.hi - t * self.si) / (R * t) } else { f64::NEG_INFINITY }
    }

    /// w = 各ループの重み、z = 各対を右端とする構造の重みの和
    fn forward(&self, t: f64, w: &mut Vec<f64>, z: &mut Vec<f64>) {
        let c = 1.0 / (R * t);
        weights(&self.h, &self.s, t, c, w);
        weights(&self.hl, &self.sl, t, c, z);
        for q in 0..z.len() {
            let r = self.range(q);
            let x: f64 = self.src[r.clone()].iter().zip(&w[r]).map(|(&p, &w)| z[p as usize] * w).sum();
            z[q] += x;
        }
    }

    /// 全構造をまとめた会合の自由エネルギー (kcal/mol, 1 M 標準状態)
    pub fn dg(&self, tc: f64) -> f64 {
        -R * self.kelvin(tc) * self.ln_k(tc, false)
    }

    pub fn probabilities(&self, tc: f64) -> Prob {
        let t = self.kelvin(tc);
        WORK.with_borrow_mut(|[w, z, right, back]| {
            let c = 1.0 / (R * t);
            self.forward(t, w, z);
            weights(&self.hr, &self.sr, t, c, right);
            back.clear();
            back.extend_from_slice(right);
            for q in (0..back.len()).rev() {
                for e in self.range(q) {
                    back[self.src[e] as usize] += back[q] * w[e];
                }
            }
            let total: f64 = z.iter().zip(right.iter()).map(|(x, y)| x * y).sum();
            let mut h = self.hi;
            for q in 0..back.len() {
                for e in self.range(q) {
                    w[e] = z[self.src[e] as usize] * w[e] * back[q] / total;
                    h += w[e] * self.h[e];
                }
                h += z[q] * right[q] / total * self.hr[q] + exp((t * self.sl[q] - self.hl[q]) * c) * back[q] / total * self.hl[q];
            }
            Prob { loops: w.clone(), h, g: -R * t * (total.ln() - (self.hi - t * self.si) / (R * t)) }
        })
    }

    /// K(T) x conc = 1 となる温度 (C)。結合しないときは -inf
    pub fn tm(&self, conc: f64) -> f64 {
        let lc = conc.ln();
        if self.nodes.is_empty() { f64::NEG_INFINITY } else { falling(|t| self.ln_k(t, false) + lc, 55.0, -95.0, 1e-4) }
    }

    // ------------------------------------------------------------------ 最安定構造
    fn lowest_at(&self, t: f64) -> Rc<Low> {
        if let Some(x) = &*self.low.borrow() {
            if x.t == t {
                return x.clone();
            }
        }
        let line = |h: &[f64], s: &[f64]| h.iter().zip(s).map(|(h, s)| h - t * s).collect::<Vec<f64>>();
        let (g, start) = (line(&self.h, &self.s), line(&self.hl, &self.sl));
        let mut c = start.clone();
        for q in 0..c.len() {
            let r = self.range(q);
            c[q] = self.src[r.clone()].iter().zip(&g[r]).fold(c[q], |m, (&p, &g)| m.min(c[p as usize] + g));
        }
        let x = Rc::new(Low { t, start, c, g });
        *self.low.borrow_mut() = Some(x.clone());
        x
    }

    /// 最も安定な構造。塩基対を作れなければ None
    pub fn best(&self, tc: f64) -> Option<Structure> {
        let t = self.kelvin(tc);
        let low = self.lowest_at(t);
        let tot = |q: usize| low.c[q] + self.hr[q] - t * self.sr[q];
        let q = (0..low.c.len()).fold(None, |m: Option<usize>, q| if m.is_none_or(|m| tot(q) < tot(m)) { Some(q) } else { m })?;
        let back = |q: usize| if low.c[q] < low.start[q] { self.range(q).find(|&e| low.c[self.src[e] as usize] + low.g[e] == low.c[q]).map(|e| (self.src[e] as usize, e)) } else { None };
        Some(self.trace(q, back, tot(q) + self.hi - t * self.si))
    }

    /// 最安定構造より within (kcal/mol) 以上不安定な構造にしか出てこない対とループを除く。stop 番より手前の対へ来るループは調べない
    pub fn near(&self, tc: f64, within: f64, stop: usize) -> Near {
        let t = self.kelvin(tc);
        let (low, lim, src) = (self.lowest_at(t), within + 1e-6, &self.src);
        let mut far: Vec<f64> = (0..low.c.len()).map(|q| low.c[q] + self.hr[q] - t * self.sr[q]).collect();
        let least = far.iter().copied().fold(f64::INFINITY, f64::min);
        far.iter_mut().for_each(|x| *x -= least);
        let ends = (0..far.len()).filter(|&q| far[q] < lim).map(|q| (q, self.hr[q], t * self.sr[q])).collect();
        let (mut start, mut loops) = (vec![], vec![]);
        for q in (stop..far.len()).rev() {
            let f = far[q];
            if f < lim {
                for e in self.range(q).rev() {
                    let p = src[e] as usize;
                    let y = low.c[p] + low.g[e] - low.c[q] + f;
                    if y < lim {
                        loops.push((p, q, low.g[e], e));
                        if y < far[p] {
                            far[p] = y;
                        }
                    }
                }
                if low.start[q] - low.c[q] + f < lim {
                    start.push((q, low.start[q]));
                }
            }
        }
        start.reverse();
        loops.reverse();
        Near { start, loops, ends }
    }

    /// 対 q を右端とする、最も安定な構造の dG (右端と会合の項は含まない) と、その対を右端とするときの値の最小
    pub fn prefix(&self, tc: f64) -> (Vec<f64>, f64) {
        let t = self.kelvin(tc);
        let low = self.lowest_at(t);
        (low.c.clone(), (0..low.c.len()).map(|q| low.c[q] + (self.hr[q] - t * self.sr[q])).fold(f64::INFINITY, f64::min))
    }

    /// 整列と欠陥の表示に使う構造 (pcr.py の display)。評価する温度によって変わらないように、37 C で決める
    pub fn show(&self, within: f64) -> &Structure {
        self.show.get_or_init(|| self.tidy(37.0, within))
    }

    /// 最安定構造からのエネルギーの差が within (kcal/mol) より小さい構造のうち、欠陥の塩基数が最も少ないもの (hybrid.py の Duplex.tidy)
    fn tidy(&self, tc: f64, within: f64) -> Structure {
        type Back = Vec<Option<(usize, usize)>>;
        type Top = Option<(i64, f64, usize)>;
        let (t, nd, n, size) = (self.kelvin(tc), &self.nodes, self.p.len(), self.nodes.len());
        let Near { start, loops, ends } = self.near(tc, within, 0);
        // ループの中の、欠陥の塩基数 x 1000 + ギャップの塩基数
        let odd: Vec<i64> = loops.iter().map(|&(p, q, ..)| {
            let (a, b) = ((nd[q].0 - nd[p].0) as i64, (nd[q].1 - nd[p].1) as i64);
            if a == 1 && b == 1 { 0 } else { 1000 * a.max(b) - 1000 + (a - b).abs() }
        }).collect();
        let less = |x: f64, q: usize, y: f64, r: usize| x < y || x == y && q < r;
        // プライマーの first 番の塩基から始まる構造 -> 最後の対の位置ごとの (欠陥の数, 右端と会合の項を除く dG, 最後の対)、その中の最も安定なもの、たどるための表
        let search = |first: Option<usize>| -> (Vec<Top>, Top, Back) {
            let (mut c, mut back, mut bad, mut top) = (vec![f64::NAN; size], vec![None; size], vec![0i64; size], vec![None; n]);
            for &(q, x) in &start {
                if first.is_none_or(|f| nd[q].0 == f) {
                    c[q] = x;
                    bad[q] = 1000 * nd[q].0 as i64;
                }
            }
            for (&(p, q, g, e), o) in loops.iter().zip(&odd) {
                if !c[p].is_nan() {
                    let x = c[p] + g;
                    if c[q].is_nan() || x < c[q] {
                        (c[q], back[q], bad[q]) = (x, Some((p, e)), bad[p] + o);
                    }
                }
            }
            for &(q, h, s) in &ends {
                if !c[q].is_nan() {
                    let (x, i) = (c[q] + h - s, nd[q].0);
                    if top[i].is_none_or(|v: (i64, f64, usize)| x < v.1) {
                        top[i] = Some((bad[q] + 1000 * (n - 1 - i) as i64, x, q));
                    }
                }
            }
            let all = top.iter().flatten().fold(None, |m: Top, v| if m.is_none_or(|m| less(v.1, v.2, m.1, m.2)) { Some(*v) } else { m });
            (top, all, back)
        };
        let (_, all, back) = search(None);
        let (o, low, q) = all.unwrap();
        let mut best = (o, low + self.hi - t * self.si, q, back);
        let mut least = vec![i64::MAX / 2; size]; // その対から右端までの、欠陥の数の下限
        for &(q, ..) in &ends {
            least[q] = 1000 * (n - 1 - nd[q].0) as i64;
        }
        for (&(p, q, ..), o) in loops.iter().zip(&odd).rev() {
            least[p] = least[p].min(least[q] + o);
        }
        // 最安定構造より欠陥の少ない構造がありうるときだけ、全部の組を調べる
        if start.iter().any(|&(q, _)| 1000 * nd[q].0 as i64 + least[q] < best.0) {
            let mut q = best.2;
            let (i1, k1) = nd[q];
            while let Some((p, _)) = best.3[q] {
                q = p;
            }
            let (i0, k0) = nd[q];
            let (lo, hi) = (i0.saturating_sub(k0), (n - 1).min(i1 + self.b.len() - 1 - k1));
            let mut seen: Vec<(usize, i64)> = vec![];
            let mut done = vec![];
            for first in [None, Some(0), Some(1), Some(2), Some(lo), Some(lo + 1)] {
                if done.contains(&first) {
                    continue;
                }
                done.push(first);
                let (top, all, back) = search(first);
                let end = |x: usize| if x < n { top[x] } else { None };
                for (o, x, q) in [all, end(n - 1), end(n - 2), end(n - 3), end(hi), if hi > 0 { end(hi - 1) } else { None }].into_iter().flatten() {
                    let key = (q, (x * 1e9).round() as i64);
                    if x < low + within && !seen.contains(&key) {
                        seen.push(key);
                        let g = x + self.hi - t * self.si;
                        if o < best.0 || o == best.0 && g < best.1 {
                            best = (o, g, q, back.clone());
                        }
                    }
                }
            }
        }
        self.trace(best.2, |q| best.3[q], best.1)
    }

    /// back(対) = (手前の対, ループの番号) をたどって、対 q で終わる構造を作る
    fn trace(&self, last: usize, back: impl Fn(usize) -> Option<(usize, usize)>, dg: f64) -> Structure {
        let (mut q, mut pairs, mut edges) = (last, vec![self.nodes[last]], vec![]);
        while let Some((p, e)) = back(q) {
            q = p;
            pairs.push(self.nodes[p]);
            edges.push(e);
        }
        pairs.reverse();
        edges.reverse();
        let primer = if self.mixed { self.spell(&pairs, &edges) } else { self.p.clone() };
        Structure { pairs, dg, primer, first: q, edges, last }
    }

    /// 混合塩基を、構造 pairs で使っている塩基に置き換えたプライマーの配列
    fn spell(&self, pairs: &[Pair], edges: &[usize]) -> Vec<u8> {
        let ((i0, k0), (i1, k1)) = (pairs[0], pairs[pairs.len() - 1]);
        let mut s: Vec<u8> = (0..self.p.len()).map(|q| {
            // 両端の対合していない部分: 向かいの塩基に合うものがあれば選ぶ
            let k = if q < i0 { (k0 + q).checked_sub(i0) } else { (k1 + q).checked_sub(i1) };
            let x = k.and_then(|k| self.b.get(k)).map_or(N, |&x| COMP[x as usize]);
            if self.can[q] & 15 & BIT[x as usize] != 0 { x } else { self.p[q] }
        }).collect();
        for (&e, w) in edges.iter().zip(pairs.windows(2)) {
            let (i, i2) = (w[0].0, w[1].0);
            s[i + 1..i2].copy_from_slice(&self.p[i + 1..i2]);
            if i2 - i > 1 {
                s[i + 1] = self.alt[e][0];
                s[i2 - 1] = self.alt[e][1];
            }
        }
        for &(i, k) in pairs {
            s[i] = COMP[self.b[k] as usize];
        }
        s
    }

    /// 構造 s の、温度 tc での dG
    pub fn at(&self, s: &Structure, tc: f64) -> f64 {
        let t = self.kelvin(tc);
        let (h, x) = s.edges.iter().fold((0.0, 0.0), |(h, x), &e| (h + self.h[e], x + self.s[e]));
        self.hl[s.first] + h + self.hr[s.last] + self.hi - t * (self.sl[s.first] + x + self.sr[s.last] + self.si)
    }

    // ------------------------------------------------------------------ 折りたたみ
    /// 最安定の折りたたみ構造の dG (kcal/mol)
    fn fold(&self, tc: f64) -> f64 {
        let t = self.kelvin(tc);
        WORK.with_borrow_mut(|[c, ..]| {
            c.clear();
            let mut out = f64::INFINITY;
            for q in 0..self.nodes.len() {
                let r = self.range(q);
                let x = self.src[r.clone()].iter().zip(&self.h[r.clone()]).zip(&self.s[r]).fold(self.hl[q] - t * self.sl[q], |m, ((&p, h), s)| m.min(c[p as usize] + (h - t * s)));
                c.push(x);
                out = out.min(x + self.hr[q] - t * self.sr[q]);
            }
            out
        })
    }

    /// 折りたたみのぶん、相手との会合が弱まる量 RT ln(1 + K) (kcal/mol)
    pub fn penalty(&self, tc: f64) -> f64 {
        let rt = R * self.kelvin(tc);
        if self.nodes.is_empty() { 0.0 } else { rt * logaddexp0(-self.fold(tc) / rt) }
    }

    /// 最安定の折りたたみ構造がほどける温度 (C)
    pub fn fold_tm(&self) -> f64 {
        if self.nodes.is_empty() { f64::NEG_INFINITY } else { falling(|t| -self.fold(t), 40.0, -80.0, 1e-3) }
    }

    // ------------------------------------------------------------------ パラメータに対する微分
    /// パラメータの推定誤差による、Tm (= tc) の標準誤差 (C) と、全構造の平均 dH
    pub fn spread(&self, t: &Tables, tc: f64) -> (f64, f64) {
        let (k, p) = (self.kelvin(tc), self.probabilities(tc));
        let (slope, x) = ((p.g - p.h) / k - p.g / k, k / t.tref);
        let mut v = t.spread();
        for q in 0..self.nodes.len() {
            let (i2, k2) = self.nodes[q];
            for e in self.range(q) {
                if p.loops[e] > 1e-5 {
                    let (i, k1) = self.nodes[self.src[e] as usize];
                    let stack = if i2 - i == 1 && k2 - k1 == 1 { self.shift } else { 0.0 };
                    let f: Features = t.features(self.b[k1], &self.p[i + 1..i2], self.b[k2], &self.b[k1 + 1..k2]);
                    v.add(&f, p.loops[e] * x / slope, p.loops[e] * (1.0 - x - k * stack) / slope);
                }
            }
        }
        (v.sd(), p.h)
    }
}

/// 集合の中の1つ目の塩基
pub fn first_base(set: u8) -> u8 {
    match set {
        16 => N,
        0 | 32 => 5,
        x => BASES[x.trailing_zeros() as usize],
    }
}

/// G か C に決まっている塩基の割合
pub fn gc(sets: impl Iterator<Item = u8>, n: usize) -> f64 {
    sets.filter(|&x| x == 2 || x == 4).count() as f64 / n as f64
}
