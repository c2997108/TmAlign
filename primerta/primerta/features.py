"""モチーフを、当てはめに使う「特徴量」の和で表す。

エネルギー = 固定値 (文献) + sum_j 係数_j * パラメータ_j
パラメータは1つにつき2個: g = 55 C・1 M NaCl での dG (kcal/mol)、h = dH (kcal/mol)。
当てはめ (fit/) と予測 (energy.py) の両方がこのファイルを使うので、定義がずれない。

特徴量の名前
  st:KEY    Watson-Crick スタック (文献値からのずれ)
  wm:KEY    正しい対の隣にミスマッチがある段 (WC|mm)
  mm:KEY    ミスマッチどうしが隣り合う段 (mm|mm)、mm0 = その平均
  c1:KEY    1x1 ループの、足し合わせで説明できない文脈の残差
  c2:KEY    2x2 ループの同じ残差
  k1,k2,k3  1x1, 2x2, 3x3 以上のループの全体のずれ
  b1        1塩基バルジの平均、b1a = 両隣の対のスタックが残る割合
  b1X:x     バルジ塩基、b1L:/b1R: 5'側/3'側の隣の塩基 (バルジのある鎖で)、b1c:KEY 文脈の残差
  b2, b2S:xy, b2L:, b2R:, b2c:KEY  2塩基バルジ
  bn        3塩基以上のバルジのずれ
  as        非対称ループ (1x2 など) のずれ
"""
from __future__ import annotations

from .motifs import BASES, canonical, is_wc, nn_steps

TREF = 328.15      # K (55 C)
T37 = 310.15

# ループの長さの項 (SantaLucia & Hicks 2004, 37 C・1 M NaCl の dG。dH = 0)
BULGE_LEN = {1: 4.0, 2: 2.9, 3: 3.1, 4: 3.2, 5: 3.3, 6: 3.5, 7: 3.7, 8: 3.9, 9: 4.1, 10: 4.3}
INTERNAL_LEN = {3: 3.2, 4: 3.6, 5: 4.0, 6: 4.4, 7: 4.6, 8: 4.8, 9: 4.9, 10: 4.9, 12: 5.2, 14: 5.4, 16: 5.6, 18: 5.8, 20: 5.9}
ASYM_PER_NT = 0.3


def _interp(tab, n):
    if n in tab:
        return tab[n]
    ks = sorted(tab)
    if n > ks[-1]:
        import math
        return tab[ks[-1]] + 2.44 * 1.987204e-3 * T37 * math.log(n / ks[-1])
    lo = max(k for k in ks if k < n)
    hi = min(k for k in ks if k > n)
    return tab[lo] + (tab[hi] - tab[lo]) * (n - lo) / (hi - lo)


def bulge_len(n):
    """長さの項 (55 C に換算: dH=0 なので dG は絶対温度に比例)。"""
    return _interp(BULGE_LEN, n) * TREF / T37


def internal_len(n):
    return _interp(INTERNAL_LEN, n) * TREF / T37


def _mm_step(step):
    """nn_steps の1段を特徴量に直す。段の中の対がどれも WC でなければ mm。"""
    a, b = step.split("/")
    w1, w2 = is_wc(a[0], b[0]), is_wc(a[1], b[1])
    if w1 and w2:
        return "ww", step
    if w1 or w2:
        return "wm", step
    return "mm", step


def loop_features(kind: str, key: str, stack_gh=None):
    """-> (特徴量のリスト [(名前, g の係数, h の係数)], 固定値 (g55, h))

    stack_gh(key) は Watson-Crick スタックの文献値 (g55, h) を返す関数。
    """
    top, bot = key.split("/")
    if kind == "stack":
        return [("st:" + key, 1.0, 1.0)], stack_gh(key)
    if kind.startswith("sym"):
        n = int(kind[3:])
        steps = nn_steps(key)
        f, g0 = [], 0.0
        # ループの中に Watson-Crick になれる対が開いたまま残る状態は、種類ごとの値がないので平均で表す
        specific = not any(is_wc(a, b) for a, b in zip(top[1:-1], bot[1:-1]))
        # 端の2段
        for s in (steps[0], steps[-1]):
            t, s = _mm_step(s)
            f.append(("wm:" + s if t == "wm" else "wm?", 1.0, 1.0))
        if n == 1:
            return f + [("k1", 1.0, 1.0)] + ([("c1:" + key, 1.0, 1.0)] if specific else []), (0.0, 0.0)
        inner = steps[1:-1]
        for s in inner[:2] if n <= 3 else []:
            t, s = _mm_step(s)
            f.append(("mm0", 1.0, 1.0))
            if t == "mm":
                f.append(("mm:" + s, 1.0, 1.0))
        if n == 2:
            return f + [("k2", 1.0, 1.0)] + ([("c2:" + key, 1.0, 1.0)] if specific else []), (0.0, 0.0)
        if n > 3:
            f.append(("mm0", 2.0, 2.0))
            g0 = internal_len(2 * n) - internal_len(6)
        return f + [("k3", 1.0, 1.0)], (g0, 0.0)
    if kind.startswith("bulge"):
        n = int(kind[5:])
        x, l, y = top[0], top[1:-1], top[-1]
        if n == 1:
            sg, sh = stack_gh(canonical(x + y + "/" + bot[0] + bot[-1]))
            return [("b1", 1.0, 1.0), ("b1a", sg, sh), ("b1X:" + l, 1.0, 1.0), ("b1L:" + x, 1.0, 1.0),
                    ("b1R:" + y, 1.0, 1.0), ("b1c:" + x + l + y, 1.0, 1.0)], (0.0, 0.0)
        f = [("b2", 1.0, 1.0), ("b2L:" + x, 1.0, 1.0), ("b2R:" + y, 1.0, 1.0)]
        if n == 2:
            return f + [("b2S:" + l, 1.0, 1.0), ("b2c:" + x + l + y, 1.0, 1.0)], (0.0, 0.0)
        return f + [("bn", 1.0, 1.0)], (bulge_len(n) - bulge_len(2), 0.0)
    if kind.startswith("asym"):
        a, b = map(int, kind[4:].split("x"))
        # 左端・右端の段は 1x1 ループと同じ wm 段で表す
        f = []
        for s in (canonical(top[0] + top[1] + "/" + bot[0] + bot[1]), canonical(top[-2] + top[-1] + "/" + bot[-2] + bot[-1])):
            t, s = _mm_step(s)
            f.append(("wm:" + s if t == "wm" else "wm?", 1.0, 1.0))
        g0 = internal_len(a + b) - internal_len(3) + ASYM_PER_NT * (b - a - 1) * TREF / T37
        return f + [("as", 1.0, 1.0)], (g0, 0.0)
    raise ValueError(kind)


def all_features():
    """すべての特徴量名 (数え上げ順は固定)。"""
    out = []
    wc = [(a, b) for a in BASES for b in BASES if is_wc(a, b)]
    nw = [(a, b) for a in BASES for b in BASES if not is_wc(a, b)]
    st = sorted({canonical(f"{a}{c}/{b}{d}") for a, b in wc for c, d in wc})
    wm = sorted({canonical(f"{a}{c}/{b}{d}") for a, b in wc for c, d in nw})
    mm = sorted({canonical(f"{a}{c}/{b}{d}") for a, b in nw for c, d in nw})
    c1 = sorted({canonical(f"{a}{x}{c}/{b}{y}{d}") for a, b in wc for x, y in nw for c, d in wc})
    c2 = sorted({canonical(f"{a}{x}{u}{c}/{b}{y}{v}{d}") for a, b in wc for x, y in nw for u, v in nw for c, d in wc})
    out += ["st:" + s for s in st] + ["wm:" + s for s in wm] + ["wm?", "mm0"] + ["mm:" + s for s in mm]
    out += ["k1", "k2", "k3"] + ["c1:" + s for s in c1] + ["c2:" + s for s in c2]
    out += ["b1", "b1a"] + ["b1X:" + x for x in BASES] + ["b1L:" + x for x in BASES] + ["b1R:" + x for x in BASES]
    out += ["b1c:" + x + l + y for x in BASES for l in BASES for y in BASES]
    out += ["b2"] + ["b2L:" + x for x in BASES] + ["b2R:" + x for x in BASES]
    out += ["b2S:" + x + y for x in BASES for y in BASES]
    out += ["b2c:" + a + b + c + d for a in BASES for b in BASES for c in BASES for d in BASES]
    out += ["bn", "as"]
    return out
