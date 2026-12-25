//! ブラウザーから呼ぶ入口。文字や配列は input() の場所に書いて渡し、結果は out() の場所から読む。
//!
//! 使う順番: setup (条件) -> primer (本数だけ) のあと、
//! - プライマーどうしの二量体を調べるとき: dimer
//! - 部位を探すとき: aim (基準) -> { forget -> text (鋳型の数だけ) -> find (プライマーの本数だけ) } を繰り返す
//! - 部位を1つずつ計算するとき: site

mod cond;
mod dimer;
mod duplex;
mod math;
mod pcr;
mod scan;
mod search;
mod tables;

use cond::Cond;
use pcr::{Eval, Primer, Settings};
use scan::Strand;
use search::Finder;
use std::cell::RefCell;

const FINDERS: usize = 16; // 作っておく Finder の数 (1つで数 MB 使う)

#[derive(Default)]
struct State {
    input: Vec<u8>,
    out: Vec<f64>,
    ev: Option<Eval>,
    primers: Vec<Primer>,
    last: usize,                   // 最後に使ったプライマー
    texts: Vec<[Strand; 2]>,       // 鋳型ごとの + 鎖と - 鎖
    aim: (f64, f64),               // 探す部位の Tm と一致率の下限
    finders: Vec<(usize, Finder)>, // 最近使ったプライマーのもの。新しい順
}

thread_local! {
    static STATE: RefCell<State> = RefCell::default();
}

impl State {
    /// これから使うプライマー。替わるときに、前のプライマーの途中の結果を捨てる
    fn turn(&mut self, primer: usize) {
        if self.last != primer {
            self.primers[self.last].forget();
            self.last = primer;
        }
    }

    /// プライマー primer の Finder を finders の先頭に置く
    fn ready(&mut self, primer: usize) {
        let x = if let Some(q) = self.finders.iter().position(|x| x.0 == primer) {
            self.finders.remove(q)
        } else {
            self.finders.truncate(FINDERS - 1);
            (primer, Finder::new(self.ev.as_ref().unwrap(), &self.primers[primer], self.aim.0, self.aim.1))
        };
        self.finders.insert(0, x);
    }
}

/// len バイトの入力を書く場所。メモリーが増えることがあるので、memory.buffer はこの後で読むこと
#[no_mangle]
extern "C" fn input(len: usize) -> *mut u8 {
    STATE.with_borrow_mut(|s| {
        s.input.resize(len, 0);
        s.input.as_mut_ptr()
    })
}

/// 結果の場所
#[no_mangle]
extern "C" fn out() -> *const f64 {
    STATE.with_borrow(|s| s.out.as_ptr())
}

/// 溶液の条件 (濃度は M、tm_shift は変性剤による Tm の低下) と、試薬の規則 (NaN = 指定なし)。前のプライマーと鋳型は忘れる
#[no_mangle]
extern "C" fn setup(mono: f64, mg: f64, dntp: f64, primer: f64, tm_shift: f64, offset: f64, limit: f64, fixed: f64, above: f64, high: f64, low: f64, proofreading: bool, tailed: bool) {
    let t = tables::Tables::load();
    let g50 = if proofreading { t.rules.g50_proofreading } else { t.rules.g50 };
    let ev = Eval { cond: Cond::new(mono, mg, dntp, primer, tm_shift), set: Settings { offset, limit, fixed, count: [above, high, low], proofreading, tailed }, g50, t };
    STATE.with_borrow_mut(|s| *s = State { ev: Some(ev), ..State::default() });
}

/// input() にプライマーの各位置に入りうる塩基の集合 (A C G T = 1 2 4 8) を書いてから呼ぶ -> プライマーの番号。
/// out = [完全に合うときの Tm の最低, 最高, メーカーの規則などによる Ta, 完全に合うときの Ta_max, 推奨 Ta, ヘアピンの Tm]
#[no_mangle]
extern "C" fn primer() -> usize {
    STATE.with_borrow_mut(|s| {
        let ev = s.ev.as_ref().unwrap();
        let p = Primer::new(ev, &s.input);
        let (lo, hi) = ev.perfect(&p);
        s.out = vec![lo, hi, ev.rule_ta(&p), ev.perfect_ta_max(&p), ev.standard_ta(&p), ev.hairpin_tm(&p)];
        p.forget();
        s.primers.push(p);
        s.primers.len() - 1
    })
}

/// 2本のプライマー a と b (同じものでもよい) が、たがいに結合する強さ -> out の数。
/// out = [どちらかの 3' 末端の塩基が対合した構造だけの dG, 全体の dG (どちらも 37 C、1 M NaCl), 溶液の条件での Tm, 次の構造の塩基対の数,
///        3' 末端の塩基が対合した最も安定な構造の (a の番号, b の番号) x 塩基対の数, 全体で最も安定な構造の (a の番号, b の番号) x 塩基対の数]。
/// 混合塩基があるときは、混ざっている配列のすべての組についての平均と、それに最も大きく効く構造
#[no_mangle]
extern "C" fn dimer(a: usize, b: usize) -> usize {
    STATE.with_borrow_mut(|s| {
        let (ev, x, y) = (s.ev.as_ref().unwrap(), &s.primers[a], &s.primers[b]);
        let d = dimer::dimer(&ev.t, &ev.cond, &x.sets, &y.sets, a == b);
        s.out = vec![d.end, d.all, d.tm, d.shapes[0].len() as f64];
        s.out.extend(d.shapes.iter().flatten().flat_map(|x| [x.0 as f64, x.1 as f64]));
        s.out.len()
    })
}

/// 探す部位の基準: Tm が min_tm (C) 以上、一致率が min_id (0-1) 以上
#[no_mangle]
extern "C" fn aim(min_tm: f64, min_id: f64) {
    STATE.with_borrow_mut(|s| {
        s.aim = (min_tm, min_id);
        s.finders.clear();
    })
}

/// 鋳型をすべて忘れる
#[no_mangle]
extern "C" fn forget() {
    STATE.with_borrow_mut(|s| s.texts.clear())
}

/// input() に鋳型 (5'->3') の文字を書いてから呼ぶ -> 鋳型の番号
#[no_mangle]
extern "C" fn text() -> usize {
    STATE.with_borrow_mut(|s| {
        let sets: Vec<u8> = s.input.iter().map(|&c| scan::letter_set(c)).collect();
        let back = sets.iter().rev().map(|&x| scan::comp_known(x)).collect();
        s.texts.push([Strand::new(sets), Strand::new(back)]);
        s.texts.len() - 1
    })
}

/// すべての鋳型から、部位を探す -> 部位の数。
/// out = [鋳型の番号, 鎖 (0 = +、1 = -), プライマーの 5' 端が向かい合う位置 (その鎖の 5' 端から 0, 1, ...。負にもなる), min_tm での結合の dG] x 数
#[no_mangle]
extern "C" fn find(primer: usize) -> usize {
    STATE.with_borrow_mut(|s| {
        s.turn(primer);
        s.ready(primer);
        let (f, ev, p, mut v) = (&mut s.finders[0].1, s.ev.as_ref().unwrap(), &s.primers[primer], vec![]);
        s.out.clear();
        for (q, text) in s.texts.iter().enumerate() {
            for (side, t) in text.iter().enumerate() {
                v.clear();
                f.find(ev, p, t, &mut v);
                s.out.extend(v.iter().flat_map(|x| [q as f64, side as f64, x.off as f64, x.dg]));
            }
        }
        s.out.len() / 4
    })
}

/// 部位を1つ計算する。input() に鋳型の一部 (プライマーと同じ向きの文字) を書いてから呼ぶ。off = その中での、プライマーの 5' 端が向かい合う位置。
/// 部位の両側に 8 塩基ずつか、鋳型の端まで渡すこと -> out の数。結合しなければ 0。
/// out = [数値 18 個, プライマーのうち実際に結合する配列の塩基の番号 (プライマーの長さの数), (プライマーの番号, 渡した文字の番号) x 塩基対の数]
#[no_mangle]
extern "C" fn site(primer: usize, off: isize, ta: f64) -> usize {
    STATE.with_borrow_mut(|s| {
        s.turn(primer);
        let (ev, p) = (s.ev.as_ref().unwrap(), &s.primers[primer]);
        let sets: Vec<u8> = s.input.iter().map(|&c| scan::letter_set(c)).collect();
        let (from, left, b) = scan::window(&sets, off, p.len());
        let b = ev.binding(p, &b);
        s.out.clear();
        if b.binds() {
            let h = ev.hit(p, &b, ev.shape(&b.d), ta, ev.standard_ta(p));
            let (start, first, last) = (from as isize - left as isize, h.pairs[0], h.pairs[h.pairs.len() - 1]);
            // 繰り返しの中では、同じ構造がいくつかの位置にできる。off の位置にもできるなら、それを答える
            let d = off - (start + last.1 as isize - last.0 as isize);
            let start = start + if search::again(&sets, (start + first.1 as isize, start + last.1 as isize), d) { d } else { 0 };
            s.out.extend([h.tm, h.tm_sd, h.dtm_sd, h.tm_perfect, h.ta, h.dg, h.bound, h.bound3, h.delay_bind, h.delay_ext, h.delay_cycle, h.ta_max, h.ta_rec, h.site_fold, h.own_loss,
                h.mismatch as f64, h.gap as f64, h.from3 as f64]);
            s.out.extend(h.variant.iter().map(|&x| x as f64));
            s.out.extend(h.pairs.iter().flat_map(|x| [x.0 as f64, x.1 as f64 + start as f64]));
        }
        s.out.len()
    })
}

/// 検査用: input() = [左の対の下の塩基, 右の対の下の塩基, 上の鎖の塩基の数, 塩基...] -> ループのエネルギー。quick でも同じ値か
#[no_mangle]
extern "C" fn energy() -> bool {
    STATE.with_borrow_mut(|s| {
        let (t, x) = (&s.ev.as_ref().unwrap().t, &s.input);
        let (l1, l2) = x[3..].split_at(x[2] as usize);
        let e = t.energy(x[0], l1, x[1], l2);
        s.out = e.to_vec();
        e.map(f64::to_bits) == t.quick(x[0], l1, x[1], l2).map(f64::to_bits)
    })
}
