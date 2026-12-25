//! プライマーどうしの二量体。
//!
//! 計算方法は Duplex と同じ分配関数。ただし、どちらのプライマーに混合塩基があってもよく、混ざっている配列のすべての組について、会合定数を平均する。
//! 塩基対は、塩基の種類ごとに分けて数え、対合しない塩基については、端の項とループの重みを平均する。1組ずつ計算して平均した値と同じになる。
//! ただし塩補正だけは、それぞれの配列の GC 含量ではなく、その平均で計算する

use crate::cond::Cond;
use crate::duplex::{first_base, share, Pair};
use crate::math::{falling, weights, R, T0};
use crate::pcr::options;
use crate::tables::{Tables, BIT, COMP, E, MAX_BULGE, MAX_LOOP, NONE};
use std::collections::HashMap;

/// 2本のプライマーどうしの結合
pub struct Dimer {
    pub end: f64,               // どちらかのプライマーの 3' 末端の塩基が対合した構造だけの dG (kcal/mol)
    pub all: f64,               // すべての構造をまとめた dG
    pub tm: f64,                // 溶液の条件での Tm (C)
    pub shapes: [Vec<Pair>; 2], // end と all のそれぞれで、最も大きく効く構造の塩基対 (a の番号, b の番号)。番号はどちらも 5' 端から数える
}

/// a と b = プライマーの各位置に入りうる塩基の集合 (5'->3')。same = 同じプライマーどうし。
/// dG は、ほかの道具の値や目安と比べられるように、標準的な条件 (37 C、1 M NaCl) で計算する
pub fn dimer(t: &Tables, cond: &Cond, a: &[u8], b: &[u8], same: bool) -> Dimer {
    let g = Graph::new(t, a, &b.iter().rev().copied().collect::<Vec<u8>>());
    let gc = |v: &[u8]| v.iter().map(|x| (x & 6).count_ones() as f64 / x.count_ones() as f64).sum::<f64>() / v.len() as f64;
    // 塩補正は、2本の GC 含量での値の平均にする
    let at = |c: &Cond, tc: f64| g.weights(t, c, 0.5 * (c.shift(gc(a)) + c.shift(gc(b))), tc);
    let (w, init) = at(&Cond::new(1.0, 0.0, 0.0, cond.primer, 0.0), 37.0);
    let [first, last, both, all] = [(true, false), (false, true), (true, true), (false, false)].map(|(x, y)| g.run(&w, x, y, false).0);
    // 同じプライマーどうしでは、2本の役割を入れ替えた構造を別々に数えているので、会合定数は半分になる
    let dg = |sum: f64| -R * (37.0 + T0) * (sum.ln() + init - if same { std::f64::consts::LN_2 } else { 0.0 });
    let shape = |(_, pairs): (f64, Vec<Pair>)| pairs.into_iter().map(|(i, k)| (i, b.len() - 1 - k)).collect();
    let (x, y) = (g.run(&w, true, false, true), g.run(&w, false, true, true));
    // それぞれの半分が二量体になる温度。同じプライマーどうしでも、上の数え方の会合定数では、同じ式になる
    let melt = |tc: f64| {
        let (w, init) = at(cond, tc);
        g.run(&w, false, false, false).0.ln() + init + (cond.primer / 2.0).ln()
    };
    Dimer {
        end: dg(first + last - both), all: dg(all), tm: if all > 0.0 { falling(melt, 55.0, -95.0, 1e-3) } else { f64::NEG_INFINITY },
        shapes: [shape(if y.0 > x.0 { y } else { x }), shape(g.run(&w, false, false, true))],
    }
}

/// 混合塩基のある所に入りうる塩基の並び。途中の塩基は、1つ目で代表する。それが重みに効くのは 3x3 のループだけなので (three)、そのときは、途中も書き分ける
fn words(sets: &[u8], three: bool) -> Vec<Vec<u8>> {
    sets.iter().enumerate().fold(vec![vec![]], |all: Vec<Vec<u8>>, (j, &set)| {
        let some: Vec<u8> = options(set).take(if three || j == 0 || j + 1 == sets.len() { 4 } else { 1 }).collect();
        all.iter().flat_map(|w| some.iter().map(move |&c| [&w[..], &[c]].concat())).collect()
    })
}

/// a (5'->3') と b (3'->5') の間にできる構造。塩基対と、その間のループをたどるもの
struct Graph {
    n: usize,               // a の塩基数
    nodes: Vec<Pair>,       // 塩基対 (a の番号, b の番号)。塩基の種類ごとに、別の対とする
    own: Vec<f64>,          // その対を作る塩基を持つ配列の割合
    ends: [Vec<u32>; 2],    // その対が左端、右端になるときの項
    first: Vec<u32>,        // 対 q へ来るループは first[q]..first[q + 1]
    loops: Vec<(u32, u32)>, // (手前の対, 項)
    stop: Vec<usize>,       // 項 x は、energy の stop[x - 1]..stop[x] の重みの和
    energy: Vec<E>,
}

impl Graph {
    fn new(t: &Tables, a: &[u8], b: &[u8]) -> Graph {
        let (n, m) = (a.len(), b.len());
        let mut x = Graph { n, nodes: vec![], own: vec![], ends: [vec![], vec![]], first: vec![0], loops: vec![], stop: vec![], energy: vec![] };
        let mut number = vec![u32::MAX; n * m * 5]; // [a の番号][b の番号][b の塩基] -> 対の番号
        let [a1, b1] = [a, b].map(|v| v.iter().map(|&x| first_base(x)).collect::<Vec<u8>>());
        let mut known: HashMap<u64, u32> = HashMap::new(); // 混合塩基のあるループの種類 -> 項
        // ループの重みに効く塩基: 両端のものと、3塩基なら中のもの
        let code = |x: &[u8]| x.iter().enumerate().filter(|(j, _)| *j == 0 || j + 1 == x.len() || x.len() == 3).fold(x.len() as u64, |s, (_, &set)| s << 4 | set as u64);
        let near = |x: Option<&u8>| x.map_or(vec![NONE], |&x| options(x).collect());
        for i in 0..n {
            for k in 0..m {
                for y in options(b[k]).filter(|&y| a[i] & BIT[COMP[y as usize] as usize] != 0) {
                    number[(i * m + k) * 5 + y as usize] = x.nodes.len() as u32;
                    x.nodes.push((i, k));
                    x.own.push(1.0 / (a[i].count_ones() * b[k].count_ones()) as f64);
                    for (side, (i2, k2)) in [(i.wrapping_sub(1), k.wrapping_sub(1)), (i + 1, k + 1)].into_iter().enumerate() {
                        let (up, down) = (near(a.get(i2)), near(b.get(k2)));
                        let list = up.iter().flat_map(|&u| down.iter().map(move |&v| (u, v))).map(|(u, v)| t.end(side, y, u, v)).map(|[h, s]| [h, s, 0.0, 0.0]);
                        let q = x.term(up.len() * down.len(), list);
                        x.ends[side].push(q);
                    }
                    for l1 in 0..i.min(MAX_LOOP + 1) {
                        for l2 in 0..k.min(if l1 == 0 { MAX_BULGE } else { MAX_LOOP - l1 } + 1) {
                            if l2 == 0 && l1 > MAX_BULGE {
                                continue;
                            }
                            let (i0, k0) = (i - 1 - l1, k - 1 - l2);
                            let (u, v) = (&a[i0 + 1..i], &b[k0 + 1..k]);
                            for z in options(b[k0]) {
                                let from = number[(i0 * m + k0) * 5 + z as usize];
                                if from == u32::MAX {
                                    continue;
                                }
                                let q = if u.iter().chain(v).all(|x| x.count_ones() == 1) {
                                    x.ring(t, z, &[&a1[i0 + 1..i]], y, &[&b1[k0 + 1..k]])
                                } else {
                                    let three = l1 == 3 && l2 == 3;
                                    *known.entry(code(u) << 22 | code(v) << 6 | (z as u64) << 3 | y as u64).or_insert_with(|| x.ring(t, z, &words(u, three), y, &words(v, three)))
                                };
                                x.loops.push((from, q));
                            }
                        }
                    }
                    x.first.push(x.loops.len() as u32);
                }
            }
        }
        x
    }

    /// 同じ割合で混ざっている count 種類のものの、重みの平均を表す項を加える -> その番号。list = そのうち、数えるもののエネルギー
    fn term(&mut self, count: usize, list: impl Iterator<Item = E>) -> u32 {
        self.energy.extend(list.map(|e| [e[0], e[1] + share(count as u32), e[2], e[3]]));
        self.stop.push(self.energy.len());
        self.stop.len() as u32 - 1
    }

    /// ループの項を加える。bl と br = 左右の対の、b の塩基。up と down = その間の、a と b の塩基の並び (混ざっているもののすべて)
    fn ring(&mut self, t: &Tables, bl: u8, up: &[impl AsRef<[u8]>], br: u8, down: &[impl AsRef<[u8]>]) -> u32 {
        // 対になれる塩基が、ループの端に開いたまま残る状態は数えない
        let open = |x: &[u8], y: &[u8]| x.is_empty() || y.is_empty() || x[0] != COMP[y[0] as usize] && x[x.len() - 1] != COMP[y[y.len() - 1] as usize];
        let all = up.iter().flat_map(|x| down.iter().map(move |y| (x.as_ref(), y.as_ref())));
        self.term(up.len() * down.len(), all.filter(|&(x, y)| open(x, y)).map(|(x, y)| t.quick(bl, x, br, y)))
    }

    /// 温度 tc での (項ごとの重み, 会合の項の対数)。shift = 塩補正
    fn weights(&self, t: &Tables, cond: &Cond, shift: f64, tc: f64) -> (Vec<f64>, f64) {
        let (kelvin, mut w, mut from) = (cond.kelvin(tc), vec![], 0);
        let (h, s): (Vec<f64>, Vec<f64>) = self.energy.iter().map(|e| (e[0] + e[3] * cond.ln_na, e[1] + e[2] * shift)).unzip();
        weights(&h, &s, kelvin, 1.0 / (R * kelvin), &mut w);
        let term = self.stop.iter().map(|&to| w[std::mem::replace(&mut from, to)..to].iter().sum()).collect();
        (term, (kelvin * (t.init[1] + cond.end_shift) - t.init[0]) / (R * kelvin))
    }

    /// 構造の重みの和。first なら b の 3' 末端の塩基、last なら a の 3' 末端の塩基が対合した構造だけを数える。
    /// best なら、和の代わりに、最も大きいものと、その塩基対
    fn run(&self, term: &[f64], first: bool, last: bool, best: bool) -> (f64, Vec<Pair>) {
        // z = その対を右端とする構造の重みの和か最大値、from = その手前の対
        let (mut z, mut from) = (vec![0.0; self.nodes.len()], vec![None; self.nodes.len()]);
        let (mut all, mut end) = (0.0, None);
        for q in 0..z.len() {
            let mut x = if first && self.nodes[q].1 > 0 { 0.0 } else { term[self.ends[0][q] as usize] };
            for &(p, e) in &self.loops[self.first[q] as usize..self.first[q + 1] as usize] {
                let y = z[p as usize] * term[e as usize];
                if !best {
                    x += y;
                } else if y > x {
                    (x, from[q]) = (y, Some(p as usize));
                }
            }
            z[q] = x * self.own[q];
            let y = if last && self.nodes[q].0 + 1 < self.n { 0.0 } else { z[q] * term[self.ends[1][q] as usize] };
            if !best {
                all += y;
            } else if y > all {
                (all, end) = (y, Some(q));
            }
        }
        let mut pairs: Vec<Pair> = std::iter::successors(end, |&q| from[q]).map(|q| self.nodes[q]).collect();
        pairs.reverse();
        (all, pairs)
    }
}
