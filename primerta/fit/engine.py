"""当てはめの計算エンジン (ベクトル化)。

学習に使う構造は、設計した塩基対の連続した一部 (= 両端からのほつれ) と、同じ塩基が並ぶ所での
バルジの位置ずれ。1分子 = 1本以上の「鎖状の段の列」(row) で表し、全分子をまとめて計算する。
残差は Tm (C) で測る。(dG で測ると、温度依存を弱めるだけで残差が消える誤った解に落ちる)
"""
import os
import sys

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from primerta.energy import HBAR, INIT, TERMINAL_AT, wc_gh   # noqa: E402
from primerta.features import TREF, all_features, loop_features   # noqa: E402
from primerta.motifs import is_wc, loop_key   # noqa: E402

R = 1.987204e-3


def delta_na(fgc, na):
    """Owczarzy 2004: 1/Tm(Na) - 1/Tm(1 M)"""
    L = np.log(na)
    return (4.29 * fgc - 3.95) * 1e-5 * L + 9.40e-6 * L * L


HAIRPIN_LEN = {3: 3.5, 4: 3.5, 5: 3.3, 6: 4.0, 7: 4.2, 8: 4.3, 9: 4.5, 10: 4.6, 12: 5.0, 14: 5.1, 16: 5.3, 18: 5.5, 20: 5.7, 25: 6.1, 30: 6.3}


def hairpin_len(n):
    """SantaLucia & Hicks 2004 のヘアピンループ長の項 (37 C, 1 M)"""
    k = sorted(HAIRPIN_LEN)
    return float(np.interp(n, k, [HAIRPIN_LEN[x] for x in k]))


def family(kind):
    for f in ("sym", "bulge", "asym"):
        if kind.startswith(f):
            return f
    return None


def alternatives(top, bot, pairs):
    """バルジが1つだけある構造で、同じ長さのバルジを別の位置に置ける構造を列挙する。
    -> [(対のリスト, バルジの段の番号)]。最初が元の構造。"""
    gaps = [(q, i2 - i - 1, k2 - k - 1) for q, ((i, k), (i2, k2)) in enumerate(zip(pairs, pairs[1:])) if (i2 - i) != (k2 - k)]
    if len(gaps) != 1 or min(gaps[0][1:]) > 0:
        return [(pairs, None)]
    q, a, b = gaps[0]
    n = len(pairs)
    i0, k0 = pairs[0]
    out = [(pairs, q)]
    for step in (-1, 1):
        p = q + step
        while 0 <= p < n - 1:
            alt = [(i0 + j + (a if j > p else 0), k0 + j + (b if j > p else 0)) for j in range(n)]
            if alt[-1] != pairs[-1] or not all(is_wc(top[i], bot[k]) for i, k in alt):
                break
            out.append((alt, p))
            p += step
    return out


class Data:
    """分子の集まり。add() で足し、build() で配列にする。"""

    def __init__(self):
        self.items, self.motif_idx, self.motifs = [], {}, []
        self.omega = 0.5
        self.rows = []

    def _motif(self, k):
        kind, key = loop_key(*k)
        q = self.motif_idx.get((kind, key))
        if q is None:
            q = self.motif_idx[kind, key] = len(self.motifs)
            self.motifs.append((kind, key))
        return q, 0.5 * (len(k[1]) + len(k[4])) + 1.0

    def add(self, top, bot, pairs, T, na, ds, cls, sig, c_eff=None, sym=0.0, scale=1.0, nuis=(), id="", grp="", hairpin=False, p_design=1.0, self_pen=0.0):
        """c_eff: 有効濃度 (M)。hairpin=True なら最後の対で必ず閉じ、濃度の項はない。"""
        it = len(self.items)
        for alt, q in alternatives(top, bot, pairs):
            steps, sl = [], []
            for (i, k), (i2, k2) in zip(alt, alt[1:]):
                m, s = self._motif((top[i], top[i + 1:i2], top[i2], bot[k], bot[k + 1:k2], bot[k2]))
                steps.append(m)
                sl.append(s)
            at = [top[i] in "AT" for i, k in alt]
            self.rows.append((it, steps, sl, at, -1 if alt is pairs or alt == pairs else q))
        self.items.append(dict(T=T, na=na, ds=ds, cls=cls, sig=sig, lnC=0.0 if hairpin else np.log(c_eff), sym=sym, scale=scale,
                               nuis=list(nuis), id=id, grp=grp, hp=hairpin, gc=sum(c in "GC" for c in top) / len(top),
                               alt=R * T * np.log(p_design) + self_pen))    # 設計外の構造と一本鎖の折りたたみの補正 (別に計算した定数)
        return it

    def build(self, prior):
        """prior(feat) -> (g の平均, SD), (h の平均, SD) or None"""
        n, nr = len(self.items), len(self.rows)
        L = max(len(r[3]) for r in self.rows)
        self.L = L
        g = lambda k, t=float: np.array([it[k] for it in self.items], t)
        self.T, self.na, self.sig, self.lnC, self.sym, self.scale, self.gc, self.alt = (g(k) for k in "T na sig lnC sym scale gc alt".split())
        self.ds, self.cls, self.grp, self.hp = g("ds", object), g("cls", object), g("grp", object), g("hp", bool)
        self.d = delta_na(self.gc, self.na) * self.scale
        self.ri = np.array([r[0] for r in self.rows])
        self.mid = np.full((nr, L - 1), -1)
        self.st = np.zeros((nr, L - 1))
        self.at = np.zeros((nr, L))
        self.ok_start = np.zeros((nr, L), bool)         # ここから始まる連なりを許す
        self.ok_end = np.zeros((nr, L), bool)
        self.is_hp = self.hp[self.ri]
        self.dloop = np.full((nr, L), np.inf)           # ヘアピン: 右端が対 j のときのループ項の増加 (kcal/mol, 37 C)
        for q, (it, steps, sl, at, bq) in enumerate(self.rows):
            m = len(at)
            self.mid[q, :m - 1] = steps
            self.st[q, :m - 1] = sl
            self.at[q, :m] = at
            self.ok_start[q, :(m if bq < 0 else bq + 1)] = True
            if self.hp[it]:
                self.ok_end[q, :m] = True
                if bq >= 0:
                    self.ok_end[q, :bq + 1] = False
                self.dloop[q, m - 1] = 0.0
                nl = 4.0
                for j in range(m - 2, -1, -1):
                    nl += 2 * sl[j]                      # 段 j が開くと、その段の塩基がループに加わる
                    self.dloop[q, j] = hairpin_len(nl) - hairpin_len(4)
            else:
                self.ok_end[q, (0 if bq < 0 else bq + 1):m] = True
        self.mask = self.mid >= 0
        # パラメータ
        self.names, mu, sd = [], [], []
        used = {}
        self.feat = []
        for kind, key in self.motifs:
            f, base = loop_features(kind, key, wc_gh)
            self.feat.append((f, base, family(kind)))
            for name, _, _ in f:
                used[name] = True
        for f in all_features():
            if f not in used:
                continue
            pg, ph = prior(f)
            self.names.append("g|" + f)
            mu.append(pg[0]), sd.append(pg[1])
            if ph is not None:
                self.names.append("h|" + f)
                mu.append(ph[0]), sd.append(ph[1])
        for fam in ("sym", "bulge"):
            if any(x[2] == fam for x in self.feat):
                self.names.append("c|" + fam)
                p = prior("c:" + fam)[0]
                mu.append(p[0]), sd.append(p[1])
        nn = sorted({x[0] for it in self.items for x in it["nuis"]})
        st = [m for m, (k, _) in enumerate(self.motifs) if k == "stack"]
        arr = sorted({it["ds"] for it in self.items if it.get("hp")})
        for a in arr:                                   # ヘアピンのデータには専用のスタックのずれを置く
            nn += [f"{a}:st_g:{self.motifs[m][1]}" for m in st] + [f"{a}:st_h:{self.motifs[m][1]}" for m in st] + [f"{a}:end_g", f"{a}:open"]
        for x in nn:
            self.names.append("n|" + x)
            p = prior("n:" + x)[0]
            mu.append(p[0]), sd.append(p[1])
        self.mu, self.sd = np.array(mu, float), np.array(sd, float)
        self.ix = {x: i for i, x in enumerate(self.names)}
        self.cap = np.array([4.0 if x.startswith("h|") or ":st_h" in x or x.endswith("_h") else 0.8 for x in self.names])
        M, P = len(self.motifs), len(self.names)
        gr, hr, cr = ([], [], []), ([], [], []), ([], [], [])
        self.g0, self.h0 = np.zeros(M), np.zeros(M)
        for m, (f, base, fam) in enumerate(self.feat):
            self.g0[m], self.h0[m] = base
            for name, cg, ch in f:
                gr[0].append(m), gr[1].append(self.ix["g|" + name]), gr[2].append(cg)
                if "h|" + name in self.ix:
                    hr[0].append(m), hr[1].append(self.ix["h|" + name]), hr[2].append(ch)
            if fam and "c|" + fam in self.ix:
                cr[0].append(m), cr[1].append(self.ix["c|" + fam]), cr[2].append(1.0)
        mk = lambda x: sp.csr_matrix((x[2], (x[0], x[1])), shape=(M, P))
        self.Pg, self.Ph, self.Pc = mk(gr), mk(hr), mk(cr)
        self.stack = np.array([k == "stack" for k, _ in self.motifs])
        # ヘアピン専用のスタックのずれ
        z = ([], [], []), ([], [], [])
        if arr:
            a = arr[0]
            for m in st:
                key = self.motifs[m][1]
                z[0][0].append(m), z[0][1].append(self.ix[f"n|{a}:st_g:{key}"]), z[0][2].append(1.0)
                z[1][0].append(m), z[1][1].append(self.ix[f"n|{a}:st_h:{key}"]), z[1][2].append(1.0)
            self.iend, self.iopen = self.ix[f"n|{a}:end_g"], self.ix[f"n|{a}:open"]
        else:
            self.iend = self.iopen = None
        self.Ag, self.Ah = mk(z[0]), mk(z[1])
        # 補助変数: 1 = 定数、g = t に比例、h = 1-t に比例 (t = T/Tref)。c, ch = 設計構造だけにかかる定数・1-t に比例
        r, c, v, w = [], [], [], []
        for i, it in enumerate(self.items):
            for x in it["nuis"]:
                r.append(i), c.append(self.ix["n|" + x[0]]), v.append(x[1]), w.append(x[2] if len(x) > 2 else "1")
        w = np.array(w)
        self.N = {k: sp.csr_matrix((np.array(v)[w == k], (np.array(r)[w == k], np.array(c)[w == k])), shape=(n, P)) if len(r) else sp.csr_matrix((n, P))
                  for k in ("1", "g", "h", "c", "ch")}
        self.Nc, self.Nch = self.N.pop("c"), self.N.pop("ch")
        return self

    # ------------------------------------------------------------------ F(T) - y(T)
    def eval(self, th, T, grad=False, sel=None):
        """各分子の D(T) = F(T) - RT lnC、dD/dT、(grad なら dD/dtheta の疎行列)"""
        t = T / TREF
        g = self.g0 + self.Pg @ th
        h = self.h0 + self.Ph @ th
        c = self.Pc @ th
        ri, mid, mk = self.ri, self.mid, self.mask
        Tr, tr, dr, lr = T[ri][:, None], t[ri][:, None], self.d[ri][:, None], np.log(self.na)[ri][:, None]
        hm, gm, cm = h[mid], g[mid], c[mid]
        hs = np.where(self.stack[mid], hm, HBAR * self.st)
        if self.iend is not None:
            ag, ah = (self.Ag @ th)[mid], (self.Ah @ th)[mid]
            a = self.is_hp[:, None]
            hm = hm + a * ah
            gm = gm + a * ag
        G = np.where(mk, hm * (1 - tr) + gm * tr - Tr * dr * hs + cm * lr, 0.0)
        dG = np.where(mk, (gm - hm) / TREF - dr * hs, 0.0)
        ge = self.at * (TERMINAL_AT[0] - Tr * TERMINAL_AT[1] / 1000)
        dge = -self.at * TERMINAL_AT[1] / 1000
        if self.iend is not None:
            ge = ge + self.at * self.is_hp[:, None] * th[self.iend]
        rt = R * Tr
        w = np.where(mk, np.exp(-G / rt), 0.0)
        e = np.exp(-ge / rt)
        hpr = self.is_hp[:, None]
        # 右端の項: 二重鎖は末端の項、ヘアピンはループの増加分 (閉じ対が全部できていれば 0)
        with np.errstate(invalid="ignore"):
            xo = np.where(np.isfinite(self.dloop) & (self.dloop > 0), 1.0, 0.0)
            gl = np.where(np.isfinite(self.dloop), self.dloop * Tr / 310.15 + xo * (th[self.iopen] if self.iopen is not None else 0.0), 0.0)
            dgl = np.where(np.isfinite(self.dloop), self.dloop / 310.15, 0.0)
        gr_, dgr = np.where(hpr, gl, ge), np.where(hpr, dgl, dge)
        ee = np.where(self.ok_end, np.exp(-gr_ / rt), 0.0)
        nL, nI = self.L, len(T)

        def part(start):
            es = np.where(self.ok_start & start, e, 0.0)
            f = np.empty_like(e)
            f[:, 0] = es[:, 0]
            for j in range(1, nL):
                f[:, j] = es[:, j] + f[:, j - 1] * w[:, j - 1]
            b = np.empty_like(e)
            b[:, -1] = ee[:, -1]
            for j in range(nL - 2, -1, -1):
                b[:, j] = ee[:, j] + b[:, j + 1] * w[:, j]
            Z = np.bincount(ri, (f * ee).sum(1), minlength=nI)
            zi = np.maximum(Z, 1e-300)[ri][:, None]
            cnt = f[:, :-1] * w * b[:, 1:] / zi
            ps, pe = es * b / zi, f * ee / zi
            Em = np.bincount(ri, (cnt * G).sum(1) + (ps * ge).sum(1) + (pe * gr_).sum(1), minlength=nI)
            dE = np.bincount(ri, (cnt * dG).sum(1) + (ps * dge).sum(1) + (pe * dgr).sum(1), minlength=nI)
            return Z, cnt, ps, pe, Em, dE

        idx = np.arange(nL)[None, :]
        Z, cnt, ps, pe, Em, dE = part(np.where(hpr, idx <= 1, True))
        init = np.where(self.hp, 0.0, 1.0)
        Na = {k: self.N[k] @ th for k in "1gh"}          # 分子全体にかかる項
        nch = self.Nch @ th
        Nc = self.Nc @ th + self.alt + (1 - t) * nch      # 設計構造 (外側も閉) だけにかかる項
        off = init * (INIT[0] - T * INIT[1] / 1000 + self.sym * T) + Na["1"] + t * Na["g"] + (1 - t) * Na["h"] - R * T * self.lnC
        doff = init * (-INIT[1] / 1000 + self.sym) + (Na["g"] - Na["h"]) / TREF - R * self.lnC
        rT = R * T
        gC, hC = -rT * np.log(Z) + off + Nc, (Em + off + Nc) - T * (dE + doff - nch / TREF)
        ac, ap = np.ones(nI), np.zeros(nI)
        D, hP = gC, np.zeros(nI)
        if self.hp.any():
            # 蛍光は外側の端が閉じると消える。内側だけ閉じた状態 I の消光の度合いを omega とすると、
            # 信号が半分になる条件は [C] + a [I] = [U]、a = 2 omega - 1
            Zp, cp, psp, pep, Ep, dEp = part(np.where(hpr, idx >= 2, False))
            gP, hP = -rT * np.log(np.maximum(Zp, 1e-300)) + off, (Ep + off) - T * (dEp + doff)
            a = 2 * self.omega - 1
            if a < 0:
                q = np.where(self.hp, -a * np.exp(np.clip(-gP / rT, -200, 200)), 0.0)
                D, ap = gC + rT * np.log1p(q), -q / (1 + q)
            else:
                q = np.where(self.hp, a * np.exp(np.clip((gC - gP) / rT, -200, 200)), 0.0)
                D, ac, ap = gC - rT * np.log1p(q), 1 / (1 + q), q / (1 + q)
        dD = (D - ac * hC - ap * hP) / T
        if not grad:
            return D, dD
        nM = len(self.motifs)
        rr = np.repeat(ri, nL - 1).reshape(-1, nL - 1)[mk]
        mm = mid[mk]
        hashp = self.hp.any()
        Ac, Ap = ac[ri][:, None], ap[ri][:, None]
        cc = cnt[mk] if not hashp else (Ac * cnt + Ap * cp)[mk]
        C = sp.csr_matrix((cc, (rr, mm)), shape=(nI, nM))
        dg = lambda v: sp.diags(v)
        Cs = C @ dg(self.stack.astype(float))
        J = dg(t) @ C @ self.Pg + dg(1 - t) @ C @ self.Ph - dg(T * self.d) @ Cs @ self.Ph + dg(np.log(self.na)) @ C @ self.Pc
        if self.iend is not None:
            Ca = dg(self.hp.astype(float)) @ C
            J = J + dg(t) @ Ca @ self.Ag + dg(1 - t) @ Ca @ self.Ah
            v = np.bincount(ri, ((Ac * ps + Ap * psp) * self.at).sum(1) * self.is_hp, minlength=nI)
            J = J + sp.csr_matrix((v, (np.arange(nI), np.full(nI, self.iend))), shape=J.shape)
            v = np.bincount(ri, ((Ac * pe + Ap * pep) * xo).sum(1) * self.is_hp, minlength=nI)
            J = J + sp.csr_matrix((v, (np.arange(nI), np.full(nI, self.iopen))), shape=J.shape)
        k = dg(ac + ap)
        J = J + k @ self.N["1"] + k @ dg(t) @ self.N["g"] + k @ dg(1 - t) @ self.N["h"] + dg(ac) @ (self.Nc + dg(1 - t) @ self.Nch)
        return D, dD, sp.csr_matrix(J)

    def solve_tm(self, th, T0=None, it=30, full=False):
        """予測 Tm。解がない分子は実測 Tm での1次近似で置きかえる (full=True なら微分を評価する温度も返す)。"""
        T = (self.T if T0 is None else T0).copy()
        for k in range(it):
            D, dD = self.eval(th, T)
            step = np.clip(-D / np.maximum(dD, 0.01), -12, 12)
            T = np.clip(T + step, 235, 390)
            if np.abs(step).max() < 2e-3:
                break
        D, dD = self.eval(th, T)
        bad = (np.abs(D) > 0.02) | (np.abs(T - self.T) > 40)
        Te = T.copy()
        if bad.any():
            D, dD = self.eval(th, self.T)
            Te[bad] = self.T[bad]
            T[bad] = (self.T + np.clip(-D / np.maximum(dD, 0.01), -40, 40))[bad]
        self.nbad = int(bad.sum())
        return (T, Te) if full else T

    # ------------------------------------------------------------------ 当てはめ
    def fit(self, train=None, extra=None, robust=4.0, iters=30, verbose=False, th0=None, tol=1.0):
        """train: 使う分子の bool 配列。extra=(B, y, w): 疑似データ。-> dict"""
        train = np.ones(len(self.T), bool) if train is None else train
        th = self.mu.copy() if th0 is None else th0.copy()
        P0 = 1 / self.sd ** 2
        tr = train.astype(float)

        def obj(th, T):
            e = (T - self.T) / self.sig
            v = (tr * 0.5 * (robust + 1) * np.log1p(e ** 2 / robust)).sum() + 0.5 * (P0 * (th - self.mu) ** 2).sum()
            if extra is not None:
                v += 0.5 * (extra[2] * (extra[1] - extra[0] @ th) ** 2).sum()
            return v

        T, Te = self.solve_tm(th, full=True)
        o, lam = obj(th, T), 1e-4
        for it in range(iters):
            D, dD, J = self.eval(th, Te, grad=True)
            J = sp.diags(-1 / np.maximum(dD, 0.01)) @ J                   # dTm/dtheta
            e = T - self.T
            w = tr * (robust + 1) / (robust + (e / self.sig) ** 2) / self.sig ** 2
            Jw = sp.diags(w) @ J
            M = (J.T @ Jw).toarray() + np.diag(P0)
            gvec = -(Jw.T @ e) - P0 * (th - self.mu)
            if extra is not None:
                B, y, wb = extra
                M += (B * wb[:, None]).T @ B
                gvec += (B * wb[:, None]).T @ (y - B @ th)
            for tries in range(12):
                s = np.linalg.solve(M + lam * np.diag(np.diag(M)), gvec)
                s = s / max(1.0, np.abs(s / self.cap).max())        # 歩幅の上限 (g 0.8, h 4 kcal/mol)
                T2, Te2 = self.solve_tm(th + s, Te, it=8, full=True)
                o2 = obj(th + s, T2)
                if o2 < o:
                    break
                lam = max(lam * 10, 1e-4)
            gain = o - o2
            if gain > 0:
                th, T, Te, o = th + s, T2, Te2, o2
                lam = lam / 10
            if verbose:
                print(f"  iter {it} lam {lam:.0e} max step {np.abs(s).max():.2f} obj {o:.1f} noroot {self.nbad} "
                      + " ".join(f"{k}:{(T - self.T)[(self.ds == k) & train].std():.2f}" for k in np.unique(self.ds)), flush=True)
            if gain < tol:
                break
        # 事後共分散と周辺尤度 (Laplace 近似)
        L = np.linalg.cholesky(M)
        logev = -o + 0.5 * np.log(P0).sum() - np.log(np.diag(L)).sum() - (tr * np.log(self.sig)).sum()
        return dict(th=th, T=T, M=M, L=L, w=w, obj=o, logev=logev)
