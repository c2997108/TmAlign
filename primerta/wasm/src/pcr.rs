//! プライマーと鋳型の組を評価する (pcr.py): Tm、アニーリング温度の目安、増幅の遅れ。

use crate::cond::Cond;
use crate::duplex::{first_base, gc, Duplex, Pair, Structure};
use crate::math::{falling, R, T0};
use crate::scan::Approx;
use crate::tables::{Tables, BASES, BIT, COMP, N};
use std::cell::{OnceCell, RefCell};
use std::collections::BTreeMap;
use std::rc::Rc;

/// 試薬や使い方で決まるもの。NaN = 指定なし
#[derive(Clone)]
pub struct Settings {
    pub offset: f64,     // メーカーの推奨温度 - Tm
    pub limit: f64,      // 推奨温度の上限
    pub fixed: f64,      // メーカーが示す1つの温度
    pub count: [f64; 3], // 2(A+T) + 4(G+C) - 5 が count[0] を超えれば count[1]、以下なら count[2]
    pub proofreading: bool,
    pub tailed: bool, // 5' 側に、鋳型と合わない尾部 (アダプターなど) が付く
}

pub struct Eval {
    pub t: Tables,
    pub cond: Cond,
    pub set: Settings,
    pub g50: f64,
}

// 覚えておく折りたたみと産物の数。産物は1つで 100 KB ほどだが、混合塩基の多い長いプライマーではとても大きいので、ループの数でも制限する
const FOLDS: usize = 256;
const PRODUCTS: usize = 64;
const LOOPS: usize = 1_000_000;

/// 1本のプライマー。混合塩基を含むときは、混ざっている配列の全体を1本のプライマーとして扱う
pub struct Primer {
    pub sets: Vec<u8>, // 各位置に入りうる塩基の集合 (A C G T = 1 2 4 8)
    pub variants: f64, // 混ざっている配列の数
    pub approx: Approx,
    folds: RefCell<BTreeMap<Vec<u8>, Rc<Duplex>>>,
    products: RefCell<BTreeMap<Vec<u8>, Rc<Binding>>>,
    extremes: OnceCell<(Vec<u8>, Vec<u8>)>,
    perfect: OnceCell<(f64, f64)>,
    hot: OnceCell<f64>,
}

/// プライマーが鋳型の1か所に付くときの自由エネルギー。プライマーと、鋳型の向かい合う部分が、それぞれ自分で折りたたむ分も含む
pub struct Binding {
    pub pool: Rc<Duplex>, // 混合塩基のプライマーの全体との二重鎖
    pub d: Rc<Duplex>,    // その中で最もよく合う1種類との二重鎖
    folds: Option<[Rc<Duplex>; 2]>,
    tm: OnceCell<f64>,
}

/// 整列と、その中の欠陥の数
pub struct Shape {
    pub pairs: Vec<Pair>,
    pub mismatch: usize,
    pub gap: usize,
    defects: Vec<(usize, usize)>, // 欠陥ごとの (ミスマッチの数, ギャップの塩基数)
}

impl Shape {
    /// 整列の一致率 (0-1)。整列の長さは、プライマーの塩基数と、鋳型側だけに余っている塩基数の和
    pub fn identity(&self, n: usize) -> f64 {
        let extra: usize = self.pairs.windows(2).map(|w| (w[1].1 - w[0].1).saturating_sub(w[1].0 - w[0].0)).sum();
        self.pairs.len() as f64 / (n + extra) as f64
    }
}

/// 部位1か所の計算結果 (pcr.py の Hit)
#[derive(Clone, Default)]
pub struct Hit {
    pub tm: f64,
    pub tm_sd: f64,
    pub dtm_sd: f64,
    pub tm_perfect: f64,
    pub ta: f64,
    pub dg: f64,
    pub bound: f64,
    pub bound3: f64,
    pub delay_bind: f64,
    pub delay_ext: f64,
    pub own_loss: f64, // 産物を1回写し取るときの損。プライマー対の遅れの計算に使う
    pub delay_cycle: f64,
    pub ta_max: f64,
    pub ta_rec: f64,
    pub site_fold: f64,
    pub mismatch: usize,
    pub gap: usize,
    pub from3: usize,
    pub pairs: Vec<Pair>,
    pub variant: Vec<u8>,
}

fn complement(seq: &[u8]) -> Vec<u8> {
    seq.iter().map(|&x| COMP[x as usize]).collect()
}

fn bits(codes: &[u8]) -> Vec<u8> {
    codes.iter().map(|&x| BIT[x as usize]).collect()
}

/// 丸め誤差を補う足し算 (Python の sum と同じ値)。同じ段からなる配列の和が、並び順によらず同じになるように使う
fn sum(x: impl Iterator<Item = f64>) -> f64 {
    let (s, c) = x.fold((0.0f64, 0.0f64), |(s, c), x| {
        let t = s + x;
        (t, c + if s.abs() >= x.abs() { (s - t) + x } else { (x - t) + s })
    });
    s + c
}

/// 集合に入っている塩基
pub fn options(set: u8) -> impl Iterator<Item = u8> {
    BASES.into_iter().filter(move |&x| set & BIT[x as usize] != 0)
}

/// 種類が1つに決まっていない塩基を、最もよく結合するように決める -> 二重鎖 (pcr.py の settle)。
/// seq = 最初の推測、open = [(位置, ありうる塩基の集合)]、side = seq がプライマーなら 0、鋳型なら 1
fn settle(mut seq: Vec<u8>, open: &[(usize, u8)], side: usize, show: f64, build: impl Fn(&[u8]) -> Duplex) -> Rc<Duplex> {
    let made: RefCell<BTreeMap<Vec<u8>, (Rc<Duplex>, f64)>> = RefCell::default();
    let get = |s: &[u8]| {
        if let Some(x) = made.borrow().get(s) {
            return x.clone();
        }
        let d = Rc::new(build(s));
        let x = (d.clone(), if open.is_empty() { 0.0 } else { d.ln_k(50.0, false) });
        made.borrow_mut().insert(s.to_vec(), x.clone());
        x
    };
    // 配列 s の整列で、塩基 q が合っていれば 1.0
    let paired = |s: &[u8], q: usize| {
        let d = get(s).0;
        if d.nodes.is_empty() {
            return 0.0;
        }
        let x = d.show(show);
        simplest(&x.primer, &d.b, &x.pairs).iter().any(|y| [y.0, y.1][side] == q) as u8 as f64
    };
    let better = |new: &[u8], old: &[u8], q: usize| {
        let (x, mut y) = (get(new).1, get(old).1);
        if x > y + 1.0 + 1e-9 || x + 1.0 <= y + 1e-9 {
            return x > y;
        }
        y += paired(old, q);
        x > y + 1e-9 || x + 1.0 > y + 1e-9 && x + paired(new, q) > y + 1e-9
    };
    for _ in 0..3 {
        let old = seq.clone();
        for &(q, set) in open {
            for c in options(set) {
                let mut new = seq.clone();
                new[q] = c;
                if new != seq && better(&new, &seq, q) {
                    seq = new;
                }
            }
        }
        if seq == old {
            break;
        }
    }
    get(&seq).0
}

impl Primer {
    /// sets = 各位置に入りうる塩基の集合
    pub fn new(ev: &Eval, sets: &[u8]) -> Primer {
        Primer {
            sets: sets.to_vec(), variants: sets.iter().map(|x| x.count_ones() as f64).product(), approx: Approx::new(&ev.t, &ev.cond, sets), folds: RefCell::default(),
            products: RefCell::default(), extremes: OnceCell::new(), perfect: OnceCell::new(), hot: OnceCell::new(),
        }
    }

    pub fn len(&self) -> usize {
        self.sets.len()
    }

    /// 混ざっている配列のすべて
    fn all(&self) -> Vec<Vec<u8>> {
        self.sets.iter().fold(vec![vec![]], |all: Vec<Vec<u8>>, &s| all.iter().flat_map(|v| options(s).map(move |c| [&v[..], &[c]].concat())).collect())
    }

    /// 途中の結果を捨てる
    pub fn forget(&self) {
        self.folds.borrow_mut().clear();
        self.products.borrow_mut().clear();
    }
}

impl Binding {
    /// 鋳型の半分にプライマーが付く温度 (C)。付かなければ -inf
    pub fn tm(&self, cond: &Cond) -> f64 {
        *self.tm.get_or_init(|| {
            let (t, lc) = (self.pool.tm(cond.primer), cond.primer.ln());
            if self.folds.is_none() || !t.is_finite() {
                return f64::NEG_INFINITY;
            }
            falling(|t| lc - self.dg(t) / (R * self.pool.kelvin(t)), t.max(-50.0), -60.0, 1e-3)
        })
    }

    /// プライマー全体の濃度に対する、結合の自由エネルギー (kcal/mol)
    pub fn dg(&self, tc: f64) -> f64 {
        self.pool.dg(tc) + self.penalty(tc)
    }

    /// 折りたたみのために、結合が弱まる分
    pub fn penalty(&self, tc: f64) -> f64 {
        self.folds.as_ref().map_or(0.0, |[a, b]| a.penalty(tc) + b.penalty(tc))
    }

    pub fn binds(&self) -> bool {
        self.folds.is_some()
    }
}

impl Eval {
    fn cap(&self) -> f64 {
        self.t.rules.cap
    }

    pub fn fold(&self, p: &Primer, seq: Vec<u8>) -> Rc<Duplex> {
        let mut v = p.folds.borrow_mut();
        if v.len() >= FOLDS {
            v.clear();
        }
        v.entry(seq).or_insert_with_key(|s| Rc::new(Duplex::hairpin(&self.t, &self.cond, s))).clone()
    }

    /// bottom = 鋳型 (3'->5') の各位置の塩基の集合。R や Y などは、最もよく結合する塩基とみなす (合いうるなら合うとみなす)。
    /// 16 (N) は「塩基はあるが種類が分からない」で、塩基対を作らない
    pub fn binding(&self, p: &Primer, bottom: &[u8]) -> Binding {
        let pool = self.pool(p, bottom);
        let d = self.choose(p, &pool);
        self.fold_up(p, pool, d)
    }

    /// プライマー全体との二重鎖
    pub fn pool(&self, p: &Primer, bottom: &[u8]) -> Rc<Duplex> {
        let n = p.len();
        let codes: Vec<(usize, u8)> = bottom.iter().enumerate().filter(|x| x.1.count_ones() > 1).map(|(k, &x)| (k, x)).collect();
        let mut b: Vec<u8> = bottom.iter().map(|&x| first_base(x)).collect();
        if !codes.is_empty() {
            // 最初の推測: 概算で最もよく合う位置で、向かい合うプライマーの塩基に合いうるなら、合う塩基
            let off = p.approx.best(bottom).map_or(0, |(_, k, i)| k as isize - i as isize);
            for &(k, set) in &codes {
                let i = k as isize - off;
                if i >= 0 && i < n as isize {
                    b[k] = options(set).find(|&x| p.sets[i as usize] & BIT[COMP[x as usize] as usize] != 0).unwrap_or(b[k]);
                }
            }
        }
        settle(b, &codes, 1, self.t.rules.show, |b| Duplex::new(&self.t, &self.cond, &p.sets, b))
    }

    /// 混ざっているプライマーの中で最もよく合う1種類との二重鎖
    pub fn choose(&self, p: &Primer, pool: &Rc<Duplex>) -> Rc<Duplex> {
        if p.variants == 1.0 || pool.nodes.is_empty() {
            return pool.clone();
        }
        let s = pool.best(50.0).unwrap(); // 最安定構造で対合している混合塩基は、もう決まっている
        let open: Vec<(usize, u8)> = (0..p.len()).filter(|&i| p.sets[i].count_ones() > 1 && s.pairs.binary_search_by_key(&i, |x| x.0).is_err()).map(|i| (i, p.sets[i])).collect();
        settle(s.primer, &open, 0, self.t.rules.show, |s| Duplex::new(&self.t, &self.cond, &bits(s), &pool.b))
    }

    /// 二重鎖に、プライマーと鋳型の折りたたみを加える
    pub fn fold_up(&self, p: &Primer, pool: Rc<Duplex>, d: Rc<Duplex>) -> Binding {
        let n = p.len();
        let folds = d.best(50.0).map(|s| {
            let ((i0, k0), (i1, k1)) = (s.pairs[0], s.pairs[s.pairs.len() - 1]);
            let site = pool.b[k0.saturating_sub(i0)..(k1 + n - i1).min(pool.b.len())].iter().rev().copied().collect();
            [self.fold(p, d.p.clone()), self.fold(p, site)]
        });
        Binding { pool, d, folds, tm: OnceCell::new() }
    }

    /// 混合塩基のうち variant が増やした産物 (variant と完全に合う) への結合
    pub fn product(&self, p: &Primer, variant: &[u8]) -> Rc<Binding> {
        if let Some(x) = p.products.borrow().get(variant) {
            return x.clone();
        }
        let bottom: Vec<u8> = [&[16][..], &bits(&complement(variant)), &[16]].concat();
        let x = Rc::new(self.binding(p, &bottom));
        let mut v = p.products.borrow_mut();
        if v.len() >= PRODUCTS || v.values().map(|x| x.pool.loops()).sum::<usize>() > LOOPS {
            v.clear();
        }
        v.insert(variant.to_vec(), x.clone());
        x
    }

    /// 混ざっている配列のうち、完全に合う鋳型への結合が (最も弱いもの, 最も強いもの)
    fn extremes<'a>(&self, p: &'a Primer) -> &'a (Vec<u8>, Vec<u8>) {
        p.extremes.get_or_init(|| {
            let (t, sh, na) = (50.0 + T0, self.cond.shift(gc(p.sets.iter().copied(), p.len())), self.cond.ln_na);
            let step = |x: u8, y: u8| {
                let e = self.t.quick(COMP[x as usize], &[], COMP[y as usize], &[]);
                e[0] - t * (e[1] + e[2] * sh) + e[3] * na
            };
            if p.variants <= 64.0 {
                let all = p.all();
                let g: Vec<f64> = all.iter().map(|s| {
                    let back = complement(s).into_iter().rev().collect();
                    sum(s.windows(2).map(|w| step(w[0], w[1]))) + sum([self.fold(p, s.clone()).penalty(50.0), self.fold(p, back).penalty(50.0)].into_iter())
                }).collect();
                let pick = |better: fn(f64, f64) -> bool| (1..g.len()).fold(0, |m, q| if better(g[q], g[m]) { q } else { m });
                return (all[pick(|a, b| a > b)].clone(), all[pick(|a, b| a < b)].clone());
            }
            // 段の和が最大・最小になる並びを、5' 側から1塩基ずつ決める
            let find = |sign: f64| {
                let less = |a: &(f64, Vec<u8>), b: &(f64, Vec<u8>)| a.0 < b.0 || a.0 == b.0 && a.1 < b.1;
                let mut best: Vec<(f64, Vec<u8>)> = options(p.sets[0]).map(|b| (0.0, vec![b])).collect();
                for &c in &p.sets[1..] {
                    best = options(c).map(|y| {
                        best.iter().map(|(g, s)| (g + sign * step(s[s.len() - 1], y), [&s[..], &[y]].concat())).reduce(|a, b| if less(&b, &a) { b } else { a }).unwrap()
                    }).collect();
                }
                best.into_iter().reduce(|a, b| if less(&b, &a) { b } else { a }).unwrap().1
            };
            (find(-1.0), find(1.0))
        })
    }

    /// 完全に合う鋳型に対する Tm の (最低, 最高)
    pub fn perfect(&self, p: &Primer) -> (f64, f64) {
        *p.perfect.get_or_init(|| {
            let (a, b) = self.extremes(p);
            let (a, b) = (self.product(p, a).tm(&self.cond), self.product(p, b).tm(&self.cond));
            (a.min(b), a.max(b))
        })
    }

    /// ヘアピンの Tm。混合塩基は最初の候補で代表する
    pub fn hairpin_tm(&self, p: &Primer) -> f64 {
        self.fold(p, p.sets.iter().map(|&x| first_base(x)).collect()).fold_tm()
    }

    // ------------------------------------------------------------------ 探すための基準
    /// 塩補正が最も小さい (結合が最も強くなる) 場合の値。混合塩基があるときは GC 含量が決まらないので、幅の端を使う
    pub fn strongest(&self, p: &Primer) -> f64 {
        let f = |ok: fn(u8) -> bool| self.cond.shift(p.sets.iter().filter(|&&x| ok(x)).count() as f64 / p.len() as f64);
        f(|x| x & 9 == 0).min(f(|x| x & 6 != 0))
    }

    /// プライマーの折りたたみのために結合が弱まる分の、最小値。混ざっている配列が多すぎるときは 0 とする
    pub fn least_fold(&self, p: &Primer, tc: f64) -> f64 {
        if p.variants > 64.0 { 0.0 } else { p.all().into_iter().map(|s| self.fold(p, s).penalty(tc)).fold(f64::INFINITY, f64::min) }
    }

    // ------------------------------------------------------------------ アニーリング温度
    /// メーカーの規則 (なければ Taq での実測の平均) で決めた、完全に合う鋳型を増やすときのアニーリング温度
    pub fn rule_ta(&self, p: &Primer) -> f64 {
        let r = &self.set;
        if !r.fixed.is_nan() {
            return r.fixed;
        }
        if !r.count[0].is_nan() {
            let n = p.sets.iter().map(|x| if x & 9 != 0 { 2.0 } else { 4.0 }).sum::<f64>() - 5.0;
            return if n > r.count[0] { r.count[1] } else { r.count[2] };
        }
        let limit = if r.limit.is_nan() { 72.0 } else { r.limit };
        limit.min(self.perfect(p).0 + if r.offset.is_nan() { self.t.rules.taq_offset } else { r.offset })
    }

    /// 完全に合う鋳型を増やすときの推奨アニーリング温度。プライマー対なら、2本の低いほう
    pub fn standard_ta(&self, p: &Primer) -> f64 {
        self.rule_ta(p).min(self.perfect_ta_max(p) - 1.0)
    }

    /// 完全に合う鋳型でも増幅が1サイクル遅れる温度
    pub fn perfect_ta_max(&self, p: &Primer) -> f64 {
        *p.hot.get_or_init(|| {
            let b = self.product(p, &self.extremes(p).0);
            self.find_ta_max(&b, &b)
        })
    }

    /// 結合の弱さによる遅れが1サイクルになる温度。own = その部位が増やした産物への結合
    fn find_ta_max(&self, b: &Binding, own: &Binding) -> f64 {
        let tm = b.tm(&self.cond);
        falling(|t| {
            let y = self.own_loss(own, t);
            1.0 - ((self.loss(b.dg(t), t) - y).max(0.0) + self.cycle_loss(y, 0.0))
        }, if tm.is_finite() { tm.max(0.0) } else { 0.0 }, -60.0, 1e-3)
    }

    // ------------------------------------------------------------------ 増幅の遅れ
    /// 鋳型の最初の1本が写し取られるまでに余分にかかるサイクル数 (結合の弱さによる分)
    fn loss(&self, dg: f64, ta: f64) -> f64 {
        let (c, rt) = (&self.t.rules, R * (ta + T0));
        let g = dg - rt * (self.cond.primer / 0.4e-6).ln();
        let x = (-c.h * (g - self.g50) / rt).clamp(-60.0, 60.0); // アニーリングは 30 秒とする
        (-(-(-x.exp() * std::f64::consts::LN_2).exp_m1()).log2()).min(c.cap)
    }

    /// 産物に付いて写し取るときの損。尾部つきのプライマーは、産物には尾部ごと付くので損をしない
    fn own_loss(&self, own: &Binding, ta: f64) -> f64 {
        if self.set.tailed { 0.0 } else { self.loss(own.dg(ta), ta) }
    }

    /// 2サイクル目以降の遅れ
    pub fn cycle_loss(&self, loss1: f64, loss2: f64) -> f64 {
        let g = 2f64.powf(-0.5 * (loss1 + loss2)).ln_1p();
        (self.t.rules.cycles * (std::f64::consts::LN_2 / g - 1.0)).min(self.cap())
    }

    // ------------------------------------------------------------------ 1か所の評価
    /// 整列。欠陥の塩基数が最も少なくなるように塩基対を補ったもの
    pub fn shape(&self, d: &Duplex) -> Shape {
        let n = d.p.len();
        let s = &d.show(self.t.rules.show).pairs;
        let pairs = simplest(&d.p, &d.b, s);
        let closed = |i: usize, k: isize| k >= 0 && pairs.binary_search(&(i, k as usize)).is_ok();
        let ((i0, k0), (i1, k1)) = (s[0], s[s.len() - 1]);
        let (mut defects, mut mismatch, mut gap) = (vec![], 0, 0);
        if i0 > 0 {
            defects.push((0, 0));
            mismatch += (0..i0).filter(|&i| !closed(i, k0 as isize - i0 as isize + i as isize)).count();
        }
        for w in s.windows(2) {
            let ((i, k), (i2, k2)) = (w[0], w[1]);
            if i2 - i == 1 && k2 - k == 1 {
                continue;
            }
            let (mut m, mut g, mut last) = (0, 0, (i, k));
            for &x in pairs.iter().filter(|x| i < x.0 && x.0 <= i2) {
                let (u, v) = (x.0 - last.0 - 1, x.1 - last.1 - 1);
                (m, g, last) = (m + u.min(v), g + u.abs_diff(v), x);
            }
            defects.push((m, g));
            (mismatch, gap) = (mismatch + m, gap + g);
        }
        if i1 + 1 < n {
            defects.push((0, 0));
            mismatch += (i1 + 1..n).filter(|&i| !closed(i, (k1 + i - i1) as isize)).count();
        }
        Shape { pairs, mismatch, gap, defects }
    }

    /// 部位 b の詳しい計算。ta = 評価するアニーリング温度、std = このプライマーの推奨アニーリング温度
    pub fn hit(&self, p: &Primer, b: &Binding, x: Shape, ta: f64, std: f64) -> Hit {
        let (d, n, own, conc) = (&b.d, p.len(), self.product(p, &b.d.p), self.cond.primer);
        let (tm, rt, y) = (b.tm(&self.cond), R * d.kelvin(ta), self.own_loss(&own, ta));
        let folds = b.folds.as_ref().unwrap();
        let (pool, fold) = (b.pool.dg(ta), folds[1].penalty(ta));
        let dg = pool + folds[0].penalty(ta) + fold;
        let u = if p.variants == 1.0 { -pool / rt } else { d.ln_k(ta, false) };
        let c = conc * (-u - dg / rt).exp();
        let [all, end] = [u, d.ln_k(ta, true)].map(|k| (k + c.ln()).min(600.0).exp());
        let dtm_sd = if tm.is_finite() { self.dtm_sd(d, tm, &x) } else { f64::NAN };
        let (first, last) = (x.pairs[0], x.pairs[x.pairs.len() - 1]);
        let from3 = if last.0 + 1 < n { 1 } else {
            x.pairs.windows(2).rev().find(|w| w[1].0 - w[0].0 > 1 || w[1].1 - w[0].1 > 1).map_or(if first.0 > 0 { n - first.0 + 1 } else { 0 }, |w| n - w[1].0 + (w[1].0 - w[0].0 > 1) as usize)
        };
        let ta_max = self.find_ta_max(b, &own);
        Hit {
            tm, dtm_sd, tm_sd: dtm_sd.hypot(self.t.rules.sd_lab), tm_perfect: own.tm(&self.cond), ta, dg, bound: all / (1.0 + all), bound3: end / (1.0 + all),
            delay_bind: (self.loss(dg, ta) - y).max(0.0), delay_ext: self.end_loss(d, ta, -u * rt), own_loss: y, delay_cycle: self.cycle_loss(y, 0.0), ta_max,
            // 遅れ始める温度より margin 低い温度。ただし、完全に合う鋳型での推奨温度は超えない
            ta_rec: std.min(ta_max - self.t.rules.margin.min((self.perfect_ta_max(p) - std).max(1.0))),
            site_fold: fold, mismatch: x.mismatch, gap: x.gap, from3, pairs: x.pairs, variant: d.p.clone(),
        }
    }

    /// 完全に合う場合との差の標準誤差: パラメータの推定誤差、欠陥の種類ごとの実測とのずれ、データの少ない相互作用
    fn dtm_sd(&self, d: &Duplex, tm: f64, x: &Shape) -> f64 {
        let r = &self.t.rules;
        let (sd, h) = d.spread(&self.t, tm);
        let mut v = sd * sd;
        for &(m, gap) in &x.defects {
            v += if gap > 0 { r.sd_gap.powi(2) } else { 0.0 };
            v += if gap > 0 && m == 0 { 0.0 } else if m >= 3 { r.sd_run.powi(2) } else { r.sd_mismatch.powi(2) };
        }
        if !x.defects.is_empty() {
            let per_kcal = d.kelvin(tm) / h.abs(); // 結合の dG が 1 kcal/mol 変わったときの Tm の変化 (C)
            v += self.expected(d, &x.pairs, tm).iter().zip(&r.inter_sd).map(|(c, sd)| (c * sd * per_kcal).powi(2)).sum::<f64>();
        }
        v.sqrt()
    }

    /// 最近接モデルの足し算では表せない効果 (tables.py の INTERACTIONS) が現れる回数の平均 (pcr.py の Coupling.expected)
    fn expected(&self, d: &Duplex, pairs: &[Pair], tc: f64) -> [f64; 16] {
        let (sh, na, t) = (self.cond.shift(gc(bits(&d.p).into_iter(), d.p.len())), self.cond.ln_na, d.kelvin(tc));
        let (mut sum, mut loops) = (vec![(0.0, 0.0)], vec![]); // 塩基対 0..j までの段の和、欠陥の (手前にある塩基対の数, ミスマッチ数, ギャップの有無)
        for (q, w) in pairs.windows(2).enumerate() {
            let ((i, k), (i2, k2), (h, s)) = (w[0], w[1], sum[q]);
            let e = self.t.energy(d.b[k], &d.p[i + 1..i2], d.b[k2], &d.b[k + 1..k2]);
            sum.push((h + e[0] + e[3] * na, s + e[1] + e[2] * sh));
            let (a, b) = (i2 - i - 1, k2 - k - 1);
            if a + b > 0 {
                loops.push((q + 1, a.min(b), a != b));
            }
        }
        // らせんの切れ目ごとに、その両端がほどけた構造を並べて、それぞれの重みで平均する
        let cut: Vec<usize> = std::iter::once(0).chain(loops.iter().map(|x| x.0)).chain([pairs.len()]).collect();
        let (at, mut rows) = (|q: usize| d.nodes.binary_search(&pairs[q]).unwrap(), vec![]);
        for x in 0..cut.len() - 1 {
            let (a, l) = (cut[x], at(cut[x]));
            for y in x..cut.len() - 1 {
                let (b, r) = (cut[y + 1], at(cut[y + 1] - 1));
                let g = -((d.hl[l] + sum[b - 1].0 - sum[a].0 + d.hr[r]) - t * (d.sl[l] + sum[b - 1].1 - sum[a].1 + d.sr[r])) / (R * t);
                let inside: Vec<_> = loops[x..y].iter().map(|&(q, m, g)| (q - a, m, g)).collect();
                rows.push((g, interactions(&inside, b - a, [pairs[a].0, d.p.len() - 1 - pairs[b - 1].0])));
            }
        }
        let top = rows.iter().fold(f64::NEG_INFINITY, |m, x| m.max(x.0));
        let total: f64 = rows.iter().map(|x| (x.0 - top).exp()).sum();
        let mut out = [0.0; 16];
        for (g, n) in &rows {
            for (o, &n) in out.iter_mut().zip(n) {
                *o += (g - top).exp() / total * n as f64;
            }
        }
        out
    }

    // ------------------------------------------------------------------ 3' 側の欠陥による、伸長の損
    /// 塩基対 (i, k) と、その 3' 側の次の対 (i2, k2) の間の欠陥が、伸長を妨げる度合い (サイクル数)
    fn open_loss(&self, p: &[u8], b: &[u8], (i, k): (isize, isize), (i2, k2): (isize, isize)) -> f64 {
        let (r, n, first, mut loss) = (&self.t.rules, p.len() as isize, self.first(), 0.0);
        for q in (i + 1).max(n - 7)..i2.min(n - first + 1) {
            let j = k + q - i;
            if j < 0 || j >= k2 {
                loss += r.primer_extra((n - q) as usize); // 向かい合う塩基がない (プライマーの塩基が余っている)
            } else if COMP[p[q as usize] as usize] != b[j as usize] {
                loss += r.mismatch((n - q) as usize, p[q as usize], b[j as usize]);
            }
        }
        if i2 == i + 1 && i + 1 < n && k2 - k > 1 && first <= n - i && n - i <= 7 {
            loss += r.template_extra((n - i) as usize); // 鋳型の塩基が余っている (その 3' 側に n-i-1 塩基対)
        }
        loss
    }

    /// 損を数え始める位置 (3' 末端の塩基 = 1)。校正活性のある酵素は、3' 末端から4塩基までの合わない塩基を削って直す
    fn first(&self) -> isize {
        if self.set.proofreading { 5 } else { 1 }
    }

    /// 構造 pairs のとき、プライマー 3' 側の7塩基にある欠陥が、ポリメラーゼの伸長を妨げる度合い (log2 = 失うサイクル数)
    fn extension_loss(&self, p: &[u8], b: &[u8], pairs: &[Pair]) -> f64 {
        let (n, m, int) = (p.len() as isize, b.len() as isize, |x: Pair| (x.0 as isize, x.1 as isize));
        let (i0, k0) = int(pairs[0]);
        let mut x = vec![(-1, k0 - i0 - 1)];
        x.extend(pairs.iter().map(|&x| int(x)));
        x.push((n, m));
        x.windows(2).filter(|w| w[1].0 >= n - 6 && (w[1].0 - w[0].0 > 1 || w[1].1 - w[0].1 > 1)).map(|w| self.open_loss(p, b, w[0], w[1])).sum::<f64>().min(self.cap())
    }

    /// 二重鎖 d の伸長の損。dg は、その温度での d の結合の dG
    fn end_loss(&self, d: &Duplex, ta: f64, dg: f64) -> f64 {
        let s = d.show(self.t.rules.show);
        if self.extension_loss(&d.p, &d.b, &s.pairs) == 0.0 && d.at(s, ta) < dg + self.t.rules.closing - 1e-6 {
            return 0.0;
        }
        self.reachable_loss(d, &d.best(ta).unwrap(), ta)
    }

    /// 作れるすべての構造の中で、伸長の損が最も小さくなるもの (pcr.py の reachable_loss)。最安定構造 s から end_closing_dG 以内で作れる構造は、
    /// そのまま使えるとみなし、それより不安定なものは、できにくい分を損に足す
    fn reachable_loss(&self, d: &Duplex, s: &Structure, tc: f64) -> f64 {
        let (p, b, nd, n, m, cap, close) = (&d.p, &d.b, &d.nodes, d.p.len() as isize, d.b.len() as isize, self.cap(), self.t.rules.closing);
        let mut worst = self.extension_loss(p, b, &s.pairs);
        if worst == 0.0 {
            return 0.0;
        }
        let (z, rt) = (d.show(self.t.rules.show), R * d.kelvin(tc) * std::f64::consts::LN_2);
        let near = nd.partition_point(|x| (x.0 as isize) < n - 6); // これより手前の対までは、損になる欠陥がない
        let (c, free) = d.prefix(tc);
        let free = free + close;
        // s と z の値より損の大きい構造は、調べなくてよい (1e-4 は丸めの分)
        worst = worst.min(self.extension_loss(p, b, &z.pairs) + (d.at(z, tc) - s.dg - close).max(0.0) / rt) + 1e-4;
        let x = d.near(tc, close + worst * rt, near);
        let int = |q: usize| (nd[q].0 as isize, nd[q].1 as isize);
        let key = |x: f64| (x * 1e6).round_ties_even() as i64;
        let real = |x: i64| x as f64 / 1e6;
        let mut st: BTreeMap<usize, BTreeMap<i64, f64>> = BTreeMap::new(); // 各塩基対までの {損: そうなる構造の中で最も低い dG}
        let upto = |st: &BTreeMap<usize, BTreeMap<i64, f64>>, q: usize| if q >= near { st.get(&q).cloned().unwrap_or_default() } else { BTreeMap::from([(0, c[q])]) };
        for &(q, g) in &x.start {
            let (i, k) = int(q);
            st.insert(q, BTreeMap::from([(key(self.open_loss(p, b, (-1, k - i - 1), (i, k))), g)]));
        }
        for &(from, q, g, _) in &x.loops {
            let (u, v) = (int(from), int(q));
            let loss = if v.0 - u.0 > 1 || v.1 - u.1 > 1 { self.open_loss(p, b, u, v) } else { 0.0 };
            if loss < worst {
                let old = upto(&st, from);
                let to = st.entry(q).or_default();
                for (y, v) in old {
                    let y = key(real(y) + loss);
                    if real(y) < worst && v + g < to.get(&y).copied().unwrap_or(f64::INFINITY) {
                        to.insert(y, v + g);
                    }
                }
            }
        }
        let mut best = cap;
        for &(q, h, e) in &x.ends {
            let t = self.open_loss(p, b, int(q), (n, m));
            if t < worst {
                for (y, v) in upto(&st, q) {
                    best = best.min((real(y) + t).min(cap) + (v + (h - e) - free).max(0.0) / rt);
                }
            }
        }
        best
    }
}

/// pcr.py の _interactions のうち、tables.py の INTERACTIONS にあるもの。size = 塩基対の数、ends = 両端の対合していない塩基の数
fn interactions(loops: &[(usize, usize, bool)], size: usize, ends: [usize; 2]) -> [u8; 16] {
    let mut out = [0; 16];
    for &(q, m, gap) in loops {
        let o = q.min(size - q);
        if o < 6 {
            out[o] += 1; // end:k
        }
        if gap && m == 0 {
            let r = loops.iter().filter(|x| x.1 > 0).map(|x| x.0.abs_diff(q)).min().unwrap_or(99);
            if r <= 9 {
                let near = [1usize, 2, 3, 4, 6, 8].iter().enumerate().min_by_key(|x| x.1.abs_diff(r)).unwrap().0;
                out[6 + near] += 1; // gapmm:k
            }
        }
    }
    out[0] += ends.iter().filter(|&&x| x == 1).count() as u8;
    for w in loops.windows(2) {
        let ((q, m, g), (q2, m2, g2)) = (w[0], w[1]);
        if m > 0 && m2 > 0 && !g && !g2 && q2 - q <= 4 {
            out[11 + q2 - q] += 1; // mmmm:k
        }
    }
    out
}

/// 向かい合う対合していない区間 a, b (b は 3'->5') の中で、欠陥の塩基数が最も少なくなる塩基対
fn fill(a: &[u8], b: &[u8]) -> Vec<Pair> {
    let w = b.len() + 1;
    let mut best: Vec<(usize, Vec<Pair>)> = vec![(0, vec![]); (a.len() + 1) * w];
    for x in (0..=a.len()).rev() {
        for y in (0..=b.len()).rev() {
            if x == a.len() || y == b.len() {
                best[x * w + y].0 = a.len() - x + b.len() - y;
                continue;
            }
            let wc = COMP[a[x] as usize] == b[y] && b[y] != N;
            let (d, r, l) = (&best[(x + 1) * w + y + 1], &best[x * w + y + 1], &best[(x + 1) * w + y]);
            let mut c = (d.0 + !wc as usize, if wc { [&[(x, y)], &d.1[..]].concat() } else { d.1.clone() });
            for o in [r, l] {
                if (o.0 + 1, o.1.len()) < (c.0, c.1.len()) {
                    c = (o.0 + 1, o.1.clone());
                }
            }
            best[x * w + y] = c;
        }
    }
    best.swap_remove(0).1
}

/// 構造 pairs の位置関係のまま、欠陥の塩基数が最も少なくなるように塩基対を補った整列
pub fn simplest(p: &[u8], b: &[u8], pairs: &[Pair]) -> Vec<Pair> {
    let ((i0, k0), (i1, k1)) = (pairs[0], pairs[pairs.len() - 1]);
    let wc = |i: usize, k: usize| k < b.len() && COMP[p[i] as usize] == b[k] && b[k] != N;
    let mut out: Vec<Pair> = (0..i0).filter(|&i| k0 + i >= i0 && wc(i, k0 + i - i0)).map(|i| (i, k0 + i - i0)).collect();
    for w in pairs.windows(2) {
        let ((i, k), (i2, k2)) = (w[0], w[1]);
        out.push((i, k));
        if i2 - i > 1 && k2 - k > 1 {
            out.extend(fill(&p[i + 1..i2], &b[k + 1..k2]).into_iter().map(|(x, y)| (i + 1 + x, k + 1 + y)));
        }
    }
    out.push((i1, k1));
    out.extend((i1 + 1..p.len()).filter(|&i| wc(i, k1 + i - i1)).map(|i| (i, k1 + i - i1)));
    out
}
