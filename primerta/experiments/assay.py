"""実験計画 (design_oligos.py、make_plates.py) と解析 (analyze.py) が共通で使う計算。"""
import math
import os
import sys

import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)
from primerta.conditions import Conditions   # noqa: E402
from primerta.features import TREF, loop_features   # noqa: E402
from primerta.hybrid import Duplex, Hairpin, R   # noqa: E402
from primerta.motifs import COMP   # noqa: E402
from primerta.pcr import RULES, Coupling, conditions, presets, priming_loss, shown   # noqa: E402
from primerta.scan import revcomp   # noqa: E402

# 測るプライマー。1つ目が順方向、2つ目が逆方向。別のプライマーで設計するときは、ここを書き換える
PRIMERS = {"16Sar": "CGCCTGTTTATCAAAAACAT", "16Sbr": "CCGGTCTGAACTCAGATCACGT"}
# すべての鋳型に共通の配列。標識オリゴを注文したあとは変えないこと (選び直しは design_oligos.py --new-common)
# つなぎ (spacer) に G と C が多いのは、qPCR の産物をプライマー二量体より 3 C ほど高い温度で融解させ、融解曲線で見分けるため
COMMON = {"R": "ACCGCAGCCAGTGTCTCTCCTC", "spacer": "GGCACCAG", "tail": "GTTGCACACGTCACAGCACACAACGGACCA"}
# 足し算では表せない効果 (多くは実測がない) の不確かさ (55 C の dG、kcal/mol)。値は調査結果をもとに著者が置いた仮定
# 名前の意味は primerta/pcr.py の interactions()
EXTRA = dict(RULES["interaction_sd"])
SCATTER = 0.35      # 欠陥1か所ごとの、説明しきれない文脈によるずれ (kcal/mol)。TEEM の 1 塩基ギャップでは 0.16、文献の寄せ集めでは 1 弱
CONC = 0.25e-6      # 蛍光融解の実効濃度 (M): 鋳型 0.3 uM - 標識プライマー 0.1 uM / 2
LOWEST = 40         # 温度勾配 qPCR の下限 (C)
CQ_MIN, CQ_MAX = 0.5, 9.0       # 測定に使える遅れの範囲 (サイクル)。9 を超える遅れは、完全な鋳型の混入 (0.1 % で約 10 サイクル) と区別できない


# ---------------------------------------------------------------------- 溶液の条件
def reagent(name):
    p = presets()
    if name not in p:
        raise SystemExit(f"--buffer {name} は登録がありません。一覧: {', '.join(p)}")
    return p[name]


def buffer(name, conc=None, **kw):
    """1M = 1 M NaCl、それ以外は primerta の試薬名。conc = プライマー濃度 (M)、kw = 試薬の既定値と違うもの (na, mg, dntp は M、dmso は %)"""
    if name in ("1M", "NaCl"):
        return Conditions(na=1.0, primer=conc or CONC)
    reagent(name)
    return conditions(name, primer=conc, **kw)


def proofreading(name):
    """3'末端の合わない塩基を削って直す活性 (校正活性) のある酵素か"""
    return bool(reagent(name).get("proofreading"))


def default_g50(name):
    """実験で求める前に使う、試薬の定数 G50"""
    return RULES["priming"]["G50_proofreading" if proofreading(name) else "G50"]


# 実際の反応条件の引数: (コマンドの引数、buffer() の引数、単位、換算、説明)。名前と単位は python -m primerta と同じ
OPTIONS = (("primer", "conc", "uM", 1e-6, "プライマー1本の濃度"), ("mg", "mg", "mM", 1e-3, "Mg2+ の総濃度"), ("mono", "na", "mM", 1e-3, "1価イオン (K+ + Na+ + NH4+ + Tris/2)"),
           ("dntp", "dntp", "mM", 1e-3, "dNTP の合計 (各 0.2 mM なら 0.8)"), ("dmso", "dmso", "%", 1.0, "DMSO (v/v)"))


def add_options(p):
    for k, _, unit, _, text in OPTIONS:
        p.add_argument("--" + k, type=float, metavar=unit, help=text)


def options(a):
    """-> (buffer() に渡す引数, 同じ条件をコマンドに書くときの文字列)。指定のないものは試薬の既定値を使う"""
    v = [(k, key, getattr(a, k), f) for k, key, _, f, _ in OPTIONS if getattr(a, k, None) is not None]
    return {key: x * f for _, key, x, f in v}, "".join(f" --{k} {x:g}" for k, _, x, _ in v)


# ---------------------------------------------------------------------- 鋳型
def build(site, common=None):
    """鋳型 (5'->3') = [R と同じ配列] + [つなぎ] + [プライマーの相補配列] + [尾部]。長さは 80 塩基にそろえる (部位が 28 塩基より長いと 80 を超える)"""
    c = common or COMMON
    pad = 80 - len(c["R"]) - len(c["tail"]) - len(site)
    return c["R"] + (c["spacer"] * 3)[:max(0, pad)] + revcomp(site) + c["tail"]


def count_defects(ap, as_):
    return sum(a != b for a, b in zip(ap, as_))


def load_cov(path=None):
    """パラメータの共分散に EXTRA を足したもの -> ({名前: 番号}, 共分散)"""
    z = np.load(path or os.path.join(ROOT, "fit", "posterior_cov.npz"))
    names, n = [str(x) for x in z["names"]], len(z["names"])
    C = np.zeros((n + len(EXTRA),) * 2)
    C[:n, :n] = z["cov"]
    C[range(n, len(C)), range(n, len(C))] = [v ** 2 for v in EXTRA.values()]
    return {k: q for q, k in enumerate(names + ["x|" + k for k in EXTRA])}, C


class Assay:
    """鋳型オリゴ1本と、プライマー1本の組。鋳型自身の折りたたみも計算に入れる。"""

    def __init__(self, primer, site, model, cond, melt=False, inter=None, proofreading=False):
        """inter: 最近接の足し算で表せない効果 {名前: 55 C の dG}。None なら計算しない。proofreading: 酵素に校正活性があるか"""
        self.P, self.site, self.model, self.cond, self.proofreading = primer, site, model, cond, proofreading
        t = build(site)
        k = len(t) - len(COMMON["tail"]) - len(site)
        tail = "N" * len(COMMON["tail"]) if melt else COMMON["tail"]            # 融解では尾部は消光オリゴで二本鎖になっている
        self.full = Hairpin(t[:k + len(site)] + tail, model, cond)
        self.open = Hairpin(t[:k] + "N" * len(site) + tail, model, cond)        # 部位をふさがない折りたたみは結合を妨げない
        self.d = Duplex(primer, "N" + "".join(COMP[c] for c in site) + "N", model, cond)
        self.fold = Hairpin(primer, model, cond)
        self.coupling = Coupling(self.d, inter) if inter is not None else None
        self._terms, self._penalty = {}, {}

    def site_penalty(self, T):
        """鋳型の折りたたみのために結合が弱まる量 (kcal/mol)"""
        return self.full.penalty(T) - self.open.penalty(T)

    def penalty(self, T):
        """折りたたみと、足し算で表せない効果のために、結合が弱まる量 (kcal/mol)"""
        if T not in self._penalty:
            self._penalty[T] = self.site_penalty(T) + self.fold.penalty(T) + (self.coupling(T) if self.coupling else 0.0)
        return self._penalty[T]

    def tm(self, extra=0.0):
        """Tm (C)。extra = 結合の dG に足す値 (kcal/mol)"""
        c, t, old = self.cond.conc_eff, 50.0, None
        for _ in range(40):
            t2 = self.d.tm(c * math.exp(-(self.penalty(t) + extra) / (R * self.d._T(t))))
            x = t2 - t                                  # 温度 t での折りたたみから求めた Tm と、t とのずれ。0 になる t を探す
            if not math.isfinite(t2) or abs(x) < 1e-3:
                break
            k = (t - old[0]) / (old[1] - x) if old and old[1] != x else 0.5          # 割線法。行き過ぎないように、進む量を制限する
            old = t, x
            t += x * (min(k, 3.0) if k > 0.5 else 0.5)
        return t2

    def slope(self, T, h=0.5):
        """結合の dG を 1 kcal/mol 弱めたときの Tm の低下 (C)。折りたたみが温度とともにほどける分も含む"""
        G = lambda t: self.d.dG(t) + self.penalty(t)
        return 1.0 / ((G(T + h) - G(T - h)) / (2 * h) - G(T) / self.d._T(T))

    def gradient(self, T):
        """Tm の、各パラメータに対する微分 {(特徴量名, 'g' または 'h'): C per kcal/mol}。鋳型とプライマーの折りたたみを通した分も含む"""
        G, H, Tk = self.d.dG(T), self.d.enthalpy(T), self.d._T(T)
        slope, t = self.slope(T), Tk / TREF
        ratio = slope * ((G - H) / Tk - G / Tk)         # tm_gradient は、折りたたみのない場合の傾きを使っている
        out = {k: v * ratio for k, v in self.d.tm_gradient(T).items()}
        for h, sign in ((self.full, 1.0), (self.open, -1.0), (self.fold, 1.0)):
            s = h.best(T) if h.nodes and np.any(getattr(h, "ok", True)) else None
            if s is None or s.dG > 3.0:
                continue
            p = 1.0 / (1.0 + math.exp(s.dG / (R * Tk)))         # 折りたたんでいる割合
            for kind, key, *_ in s.loops:
                for name, cg, ch in loop_features(kind, key, self.model.wc)[0]:
                    for w, x in (("g", cg * t), ("h", ch * (1.0 - t))):
                        out[name, w] = out.get((name, w), 0.0) + slope * sign * p * x
        return out

    def terms(self, Ta):
        """-> (結合の dG。折りたたみのぶんを含む, 3' 側の欠陥で失うサイクル数)"""
        if Ta not in self._terms:
            s = self.d.best(Ta)
            self._terms[Ta] = self.d.dG(Ta) + self.penalty(Ta), shown(self.d, s, Ta, self.proofreading)[1] if s else 0.0
        return self._terms[Ta]

    def loss(self, Ta, G50, extra=0.0, sec=30.0):
        """1回目の写し取りで失うサイクル数 (結合の弱さ + 3' 側の欠陥)"""
        g, e = self.terms(Ta)
        return priming_loss(g + extra, Ta, self.cond.conc_eff, G50, sec) + e

    def losses(self, T, G50):
        """温度の列 T での loss()。結合の dG を 4 C おきに計算し、間は直線で補う (誤差は 0.5 サイクル以内)"""
        t = np.arange(T[0], T[-1] + 4.0, 4.0)
        g, e = (np.interp(T, t, x) for x in np.array([self.terms(float(x)) for x in t]).T)
        return np.array([priming_loss(a, x, self.cond.conc_eff, G50) + b for a, b, x in zip(g, e, T)])
