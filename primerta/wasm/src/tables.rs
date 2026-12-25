//! 表 (tables.bin。tables.py が Python 版のモデルとデータから作る) と、ループのエネルギー (energy.py と features.py)。
//!
//! 塩基は番号 (A C G N T = 0-4。文字の順なので、向きを決める大小の比較にそのまま使える) で表す。

pub const N: u8 = 3; // 塩基はあるが、種類が分からない
pub const NONE: u8 = 6; // 塩基なし (鎖の端)
pub const COMP: [u8; 7] = [4, 2, 1, 3, 0, 5, 6]; // 番号 -> 対になる塩基の番号
pub const BIT: [u8; 7] = [1, 2, 4, 16, 8, 32, 0]; // 番号 -> 塩基の集合 (A C G T = 1 2 4 8)
pub const WANT: [u8; 7] = [8, 4, 2, 0, 1, 0, 0]; // 番号 -> 対になる塩基の集合
pub const BASES: [u8; 4] = [0, 1, 2, 4]; // 集合のビットの番号 -> 塩基の番号

pub const MAX_LOOP: usize = 10; // 計算の対象にする内部ループの塩基数 (両側の和) の上限
pub const MAX_BULGE: usize = 6;

/// ループの (dH, dS [kcal/mol/K], 塩補正に使う実効 dH, ln[Na+] あたりの追加の dG)
pub type E = [f64; 4];

pub struct Tables {
    theta: Vec<[f64; 2]>, // 特徴量の (55 C の dG, dH)
    col: Vec<[i16; 2]>,   // 特徴量の (dG, dH) の、推定誤差の表の行
    wc: Vec<[f64; 2]>,    // Watson-Crick スタックの文献値
    st: Vec<i16>,         // 以下、塩基で引く特徴量の番号
    wm: Vec<i16>,
    mm: Vec<i16>,
    c1: Vec<i16>,
    c2: Vec<i16>,
    k: Vec<i16>, // k1 k2 k3 mm0 as b1 b1a b2 bn
    b1x: Vec<i16>,
    b1l: Vec<i16>,
    b1r: Vec<i16>,
    b2l: Vec<i16>,
    b2r: Vec<i16>,
    b1c: Vec<i16>,
    b2s: Vec<i16>,
    b2c: Vec<i16>,
    sym0: Vec<f64>, // 大きさだけで決まる項
    asym0: Vec<f64>,
    bulge0: Vec<f64>,
    salt: Vec<f64>, // sym bulge asym
    pub init: [f64; 2],
    hbar: f64,
    pub tref: f64,
    ends: Vec<[f64; 2]>,
    pub hairpin: Vec<f64>,
    pub scan: Vec<E>,
    pub rules: Rules,
    pub samples: usize,
    scale: Vec<f32>,
    delta: Vec<i16>,
    // 上の表から、始めに計算しておくもの
    e_st: Vec<E>,
    e_b1: Vec<E>,
    e_b2: Vec<E>,
    e_bn: Vec<E>,
    e_11: Vec<E>,
    e_22: Vec<E>,
    wm_gh: Vec<[f64; 2]>,
    mm_gh: Vec<[f64; 2]>,
}

pub struct Rules {
    pub taq_offset: f64,
    pub cap: f64,
    pub h: f64,
    pub g50: f64,
    pub g50_proofreading: f64,
    pub margin: f64,
    pub closing: f64,
    pub cycles: f64,
    pub show: f64,
    pub sd_lab: f64,
    pub sd_mismatch: f64,
    pub sd_run: f64,
    pub sd_gap: f64,
    terminal: Vec<f64>,
    internal: Vec<f64>,
    extra: Vec<f64>,
    pub inter_sd: Vec<f64>,
}

struct Reader<'a>(&'a [u8]);

impl Reader<'_> {
    fn u32(&mut self) -> u32 {
        let (x, rest) = self.0.split_at(4);
        self.0 = rest;
        u32::from_le_bytes(x.try_into().unwrap())
    }

    fn take<T, const W: usize>(&mut self, f: impl Fn([u8; W]) -> T) -> Vec<T> {
        let n = self.u32() as usize;
        let (x, rest) = self.0.split_at(n * W);
        self.0 = rest;
        x.chunks_exact(W).map(|c| f(c.try_into().unwrap())).collect()
    }

    fn f64s(&mut self) -> Vec<f64> {
        self.take(f64::from_le_bytes)
    }

    fn i16s(&mut self) -> Vec<i16> {
        self.take(i16::from_le_bytes)
    }

    fn pairs(&mut self) -> Vec<[f64; 2]> {
        self.f64s().chunks_exact(2).map(|x| [x[0], x[1]]).collect()
    }
}

/// ループを表す特徴量 (番号、dG の係数、dH の係数) と、固定の値
pub struct Features {
    pub n: usize,
    pub f: [(i16, f64, f64); 8],
    base: [f64; 2],
}

impl Features {
    fn add(&mut self, id: i16, g: f64, h: f64) {
        self.f[self.n] = (id, g, h);
        self.n += 1;
    }
}

fn at(x: &[u8]) -> usize {
    x.iter().fold(0, |s, &b| s * 5 + b as usize)
}

fn reversed(x: &[u8]) -> ([u8; 80], usize) {
    let mut out = [0; 80];
    for (o, &b) in out.iter_mut().zip(x.iter().rev()) {
        *o = b;
    }
    (out, x.len())
}

/// 180度回した書き方のほうが、文字の順で先になるか。足し算の順番 (最後の1ビット) まで Python 版と合わせるために見る
#[inline]
fn turned(bl: u8, l1: &[u8], br: u8, l2: &[u8]) -> bool {
    let first = COMP[bl as usize];
    if br != first {
        return br < first; // ほとんどは、ここで決まる
    }
    let top = l1.iter().copied().chain(std::iter::once(COMP[br as usize]));
    let bottom = l2.iter().rev().copied().chain(std::iter::once(bl));
    bottom.lt(top)
}

impl Tables {
    pub fn load() -> Tables {
        let mut r = Reader(include_bytes!("tables.bin"));
        assert!(r.u32() == 0x50524D31);
        let theta = r.pairs();
        let col = r.i16s().chunks_exact(2).map(|x| [x[0], x[1]]).collect();
        let wc = r.pairs();
        let mut i = || r.i16s();
        let (st, wm, mm, c1, c2, k) = (i(), i(), i(), i(), i(), i());
        let (b1x, b1l, b1r, b2l, b2r, b1c, b2s, b2c) = (i(), i(), i(), i(), i(), i(), i(), i());
        let (sym0, asym0, bulge0, salt, c) = (r.f64s(), r.f64s(), r.f64s(), r.f64s(), r.f64s());
        let (ends, hairpin) = (r.pairs(), r.f64s());
        let scan = r.f64s().chunks_exact(4).map(|x| [x[0], x[1], x[2], x[3]]).collect();
        let v = r.f64s();
        let rules = Rules {
            taq_offset: v[0], cap: v[1], h: v[2], g50: v[3], g50_proofreading: v[4], margin: v[5], closing: v[6], cycles: v[7], show: v[8], sd_lab: v[9], sd_mismatch: v[10],
            sd_run: v[11], sd_gap: v[12],
            terminal: r.f64s(), internal: r.f64s(), extra: r.f64s(), inter_sd: r.f64s(),
        };
        let samples = r.take(u32::from_le_bytes)[0] as usize;
        let (scale, delta) = (r.take(f32::from_le_bytes), r.i16s());
        assert!(r.0.is_empty());
        let mut t = Tables {
            theta, col, wc, st, wm, mm, c1, c2, k, b1x, b1l, b1r, b2l, b2r, b1c, b2s, b2c, sym0, asym0, bulge0, salt,
            init: [c[0], c[1]], hbar: c[2], tref: c[3], ends, hairpin, scan, rules, samples, scale, delta,
            e_st: vec![], e_b1: vec![], e_b2: vec![], e_bn: vec![], e_11: vec![], e_22: vec![], wm_gh: vec![], mm_gh: vec![],
        };
        let all = |size: u32| (0..5usize.pow(size)).map(move |q| -> [u8; 6] { std::array::from_fn(|j| if j < size as usize { (q / 5usize.pow(size - 1 - j as u32) % 5) as u8 } else { 0 }) });
        let paired = |x: u8| x != N;
        t.e_st = all(2).map(|x| t.energy(x[0], &[], x[1], &[])).collect();
        // バルジの表は、バルジのある鎖を上に書いて引く (手前の塩基, バルジの塩基, 先の塩基)
        t.e_b1 = all(3).map(|x| t.energy(COMP[x[0] as usize], &x[1..2], COMP[x[2] as usize], &[])).collect();
        t.e_b2 = all(4).map(|x| t.energy(COMP[x[0] as usize], &x[1..3], COMP[x[3] as usize], &[])).collect();
        t.e_bn = (3..=MAX_BULGE).flat_map(|n| all(2).map(move |x| (n, x))).map(|(n, x)| t.energy(COMP[x[0] as usize], &[0; MAX_BULGE][..n], COMP[x[1] as usize], &[])).collect();
        t.e_11 = all(4).map(|x| if paired(x[0]) && paired(x[3]) { t.energy(x[0], &x[1..2], x[3], &x[2..3]) } else { [0.0; 4] }).collect();
        t.e_22 = all(6).map(|x| if paired(x[0]) && paired(x[5]) { t.energy(x[0], &[x[1], x[3]], x[5], &[x[2], x[4]]) } else { [0.0; 4] }).collect();
        t.wm_gh = t.wm.iter().map(|&q| t.value(q)).collect();
        t.mm_gh = t.mm.iter().map(|&q| t.value(q)).collect();
        t
    }

    fn value(&self, id: i16) -> [f64; 2] {
        if id < 0 { [0.0; 2] } else { self.theta[id as usize] }
    }

    /// ループを特徴量に分ける。bl, br = 左と右の対の、下の鎖の塩基。l1, l2 = 上と下の鎖の、対合しない塩基 (左から右へ)
    pub fn features(&self, bl: u8, l1: &[u8], br: u8, l2: &[u8]) -> Features {
        let (mut f, comp) = (Features { n: 0, f: [(-1, 0.0, 0.0); 8], base: [0.0; 2] }, |x: u8| COMP[x as usize]);
        let [k1, k2, k3, mm0, asym, b1, b1a, b2, bn] = self.k[..] else { unreachable!() };
        let (n1, n2) = (l1.len(), l2.len());
        if n1 + n2 == 0 {
            f.base = self.wc[at(&[bl, br])];
            f.add(self.st[at(&[bl, br])], 1.0, 1.0);
        } else if n1 == 0 || n2 == 0 {
            let (back, n) = reversed(l2);
            let (l, n) = if n2 == 0 { (l1, n1) } else { (&back[..n], n) };
            let (x, y) = if n2 == 0 { (comp(bl), comp(br)) } else { (br, bl) };
            if n == 1 {
                let s = self.wc[at(&[comp(x), comp(y)])];
                f.add(b1, 1.0, 1.0);
                f.add(b1a, s[0], s[1]);
                f.add(self.b1x[l[0] as usize], 1.0, 1.0);
                f.add(self.b1l[x as usize], 1.0, 1.0);
                f.add(self.b1r[y as usize], 1.0, 1.0);
                f.add(self.b1c[at(&[x, l[0], y])], 1.0, 1.0);
            } else {
                f.add(b2, 1.0, 1.0);
                f.add(self.b2l[x as usize], 1.0, 1.0);
                f.add(self.b2r[y as usize], 1.0, 1.0);
                if n == 2 {
                    f.add(self.b2s[at(&l[..2])], 1.0, 1.0);
                    f.add(self.b2c[at(&[x, l[0], l[1], y])], 1.0, 1.0);
                } else {
                    f.add(bn, 1.0, 1.0);
                    f.base[0] = self.bulge0[n];
                }
            }
        } else {
            if turned(bl, l1, br, l2) {
                let ((a, _), (b, _)) = (reversed(l2), reversed(l1));
                return self.internal(f, comp(br), &a[..n2], comp(bl), &b[..n1], [k1, k2, k3, mm0, asym]);
            }
            return self.internal(f, bl, l1, br, l2, [k1, k2, k3, mm0, asym]);
        }
        f
    }

    fn internal(&self, mut f: Features, bl: u8, l1: &[u8], br: u8, l2: &[u8], [k1, k2, k3, mm0, asym]: [i16; 5]) -> Features {
        let (n1, n2) = (l1.len(), l2.len());
        f.add(self.wm[at(&[bl, l1[0], l2[0]])], 1.0, 1.0);
        f.add(self.wm[at(&[COMP[br as usize], l2[n2 - 1], l1[n1 - 1]])], 1.0, 1.0);
        if n1 != n2 {
            f.add(asym, 1.0, 1.0);
            f.base[0] = self.asym0[n1.min(n2) * 11 + n1.max(n2)];
            return f;
        }
        if n1 > 3 {
            f.add(mm0, 2.0, 2.0);
            f.base[0] = self.sym0[n1];
        } else {
            for j in 1..n1 {
                f.add(mm0, 1.0, 1.0);
                f.add(self.mm[at(&[l1[j - 1], l2[j - 1], l1[j], l2[j]])], 1.0, 1.0);
            }
        }
        f.add([k1, k2, k3][n1.min(3) - 1], 1.0, 1.0);
        if n1 == 1 {
            f.add(self.c1[at(&[bl, l1[0], l2[0], br])], 1.0, 1.0);
        } else if n1 == 2 {
            f.add(self.c2[at(&[bl, l1[0], l2[0], l1[1], l2[1], br])], 1.0, 1.0);
        }
        f
    }

    /// Model.loop() と同じ値
    pub fn energy(&self, bl: u8, l1: &[u8], br: u8, l2: &[u8]) -> E {
        let f = self.features(bl, l1, br, l2);
        let [mut g, mut h] = f.base;
        for &(id, cg, ch) in &f.f[..f.n] {
            let v = self.value(id);
            g += cg * v[0];
            h += ch * v[1];
        }
        self.pack(g, h, l1.len(), l2.len())
    }

    #[inline(always)]
    fn pack(&self, g: f64, h: f64, n1: usize, n2: usize) -> E {
        let s = (h - g) / self.tref;
        if n1 + n2 == 0 {
            return [h, s, h, 0.0];
        }
        [h, s, self.hbar * (0.5 * (n1 + n2) as f64 + 1.0), self.salt[if n1 == n2 { 0 } else if n1 == 0 || n2 == 0 { 1 } else { 2 }]]
    }

    /// energy() と同じ値を、できるだけ表から引く
    #[inline]
    pub fn quick(&self, bl: u8, l1: &[u8], br: u8, l2: &[u8]) -> E {
        let comp = |x: u8| COMP[x as usize];
        match (l1.len(), l2.len()) {
            (0, 0) => self.e_st[at(&[bl, br])],
            (1, 0) => self.e_b1[at(&[comp(bl), l1[0], comp(br)])],
            (0, 1) => self.e_b1[at(&[br, l2[0], bl])],
            (2, 0) => self.e_b2[at(&[comp(bl), l1[0], l1[1], comp(br)])],
            (0, 2) => self.e_b2[at(&[br, l2[1], l2[0], bl])],
            (n, 0) => self.e_bn[(n - 3) * 25 + at(&[comp(bl), comp(br)])],
            (0, n) => self.e_bn[(n - 3) * 25 + at(&[br, bl])],
            (1, 1) => self.e_11[at(&[bl, l1[0], l2[0], br])],
            (2, 2) => self.e_22[at(&[bl, l1[0], l2[0], l1[1], l2[1], br])],
            (n1, n2) => {
                let turn = turned(bl, l1, br, l2);
                let (a, b) = (self.wm_gh[at(&[bl, l1[0], l2[0]])], self.wm_gh[at(&[comp(br), l2[n2 - 1], l1[n1 - 1]])]);
                let (a, b) = if turn { (b, a) } else { (a, b) };
                let ([.., k3, mm0, asym], add) = ([self.k[2], self.k[3], self.k[4]].map(|q| self.value(q)), |x: [f64; 2], y: [f64; 2]| [x[0] + y[0], x[1] + y[1]]);
                let v = if n1 == 3 && n2 == 3 {
                    let m = |j: usize| self.mm_gh[at(&[l1[j], l2[j], l1[j + 1], l2[j + 1]])];
                    let (x, y) = if turn { (m(1), m(0)) } else { (m(0), m(1)) };
                    [a, b, mm0, x, mm0, y, k3].into_iter().fold([0.0; 2], add)
                } else if n1 == n2 {
                    [a, b, [2.0 * mm0[0], 2.0 * mm0[1]], k3].into_iter().fold([self.sym0[n1], 0.0], add)
                } else {
                    [a, b, asym].into_iter().fold([self.asym0[n1.min(n2) * 11 + n1.max(n2)], 0.0], add)
                };
                self.pack(v[0], v[1], n1, n2)
            }
        }
    }

    /// 内部ループの端の段。b = 対の下の塩基、x と y = その隣の、上と下の鎖の塩基 (右端なら 180 度回して、b = 上の塩基、x = 下、y = 上)
    pub fn step(&self, b: u8, x: u8, y: u8) -> E {
        let [g, h] = self.wm_gh[at(&[b, x, y])];
        [h, (h - g) / self.tref, 0.0, 0.0]
    }

    /// 1x1・2x2・3x3 より大きい内部ループの、大きさだけで決まる分。両端の段 (step) を足すと energy() になる
    pub fn wide(&self, n1: usize, n2: usize) -> E {
        let ([.., k3, mm0, asym], (a, b)) = ([self.k[2], self.k[3], self.k[4]].map(|q| self.value(q)), (n1.min(n2), n1.max(n2)));
        let v = if n1 == n2 { [self.sym0[n1] + 2.0 * mm0[0] + k3[0], 2.0 * mm0[1] + k3[1]] } else { [self.asym0[a * 11 + b] + asym[0], asym[1]] };
        self.pack(v[0], v[1], n1, n2)
    }

    /// 端の対の外側の寄与 (dH, dS)。side = 0 左端、1 右端。bot = 対の下の塩基、a, b = 上と下の鎖の隣の塩基
    #[inline]
    pub fn end(&self, side: usize, bot: u8, a: u8, b: u8) -> [f64; 2] {
        self.ends[((side * 6 + bot as usize) * 7 + a as usize) * 7 + b as usize]
    }

    pub fn spread(&self) -> Spread<'_> {
        Spread { t: self, coef: vec![0.0; self.scale.len()], used: vec![] }
    }
}

/// パラメータの推定誤差による、ある値のばらつき。ループごとの係数を、パラメータごとに足し合わせる
pub struct Spread<'a> {
    t: &'a Tables,
    coef: Vec<f64>,
    used: Vec<usize>,
}

impl Spread<'_> {
    /// ループの 55 C の dG が 1 変わると x、dH が 1 変わると y だけ変わる
    pub fn add(&mut self, f: &Features, x: f64, y: f64) {
        for &(id, cg, ch) in f.f[..f.n].iter().filter(|x| x.0 >= 0) {
            for (c, row) in [(cg * x, self.t.col[id as usize][0]), (ch * y, self.t.col[id as usize][1])] {
                if row >= 0 {
                    if self.coef[row as usize] == 0.0 {
                        self.used.push(row as usize);
                    }
                    self.coef[row as usize] += c;
                }
            }
        }
    }

    /// 標準誤差
    pub fn sd(mut self) -> f64 {
        let n = self.t.samples;
        let mut v = vec![0f32; n];
        for &row in &self.used {
            let c = std::mem::take(&mut self.coef[row]) as f32 * self.t.scale[row];     // 同じ番号が2度入っていても、2度目は 0
            for (v, &d) in v.iter_mut().zip(&self.t.delta[row * n..][..n]) {
                *v += c * d as f32;
            }
        }
        let mean = v.iter().map(|&x| x as f64).sum::<f64>() / n as f64;
        (v.iter().map(|&x| (x as f64 - mean).powi(2)).sum::<f64>() / n as f64).sqrt()
    }
}

impl Rules {
    /// 3' 末端から pos 塩基目で、プライマーの塩基 p に、合わない塩基 b が向かい合うときの伸長の損。b が N なら、合わない3種類の平均
    pub fn mismatch(&self, pos: usize, p: u8, b: u8) -> f64 {
        if b == N {
            return BASES.iter().filter(|&&x| x != COMP[p as usize]).map(|&x| self.mismatch(pos, p, x)).sum::<f64>() / 3.0;
        }
        let ix = |x: u8| BASES.iter().position(|&y| y == x).unwrap();
        let (p, b) = (ix(p), ix(b));
        if pos == 1 {
            return self.terminal[p * 4 + b];
        }
        let purine = |x: usize| x == 0 || x == 2;
        let kind = match (p, b) {
            (0, 1) | (1, 0) | (2, 3) | (3, 2) => 0,
            (2, 2) => 1,
            (1, 1) => 2,
            _ if purine(p) && purine(b) => 3,
            _ => 4,
        };
        self.internal[(pos - 2) * 5 + kind]
    }

    /// 鋳型の塩基が余っているときの損。pos = その 5' 側の対の、3' 末端からの位置
    pub fn template_extra(&self, pos: usize) -> f64 {
        self.extra[pos - 1]
    }

    /// プライマーの、3' 末端から pos 番目の塩基が余っているときの損
    pub fn primer_extra(&self, pos: usize) -> f64 {
        self.extra[7 + pos - 1]
    }
}
