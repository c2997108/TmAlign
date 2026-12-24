"""検証のスクリプトが共通に使う部品: 二重鎖の見分け方、primer3 での計算、誤差の表、結果のファイルへの保存。"""
from unicodedata import east_asian_width

import numpy as np
import pandas as pd

KIND = dict(perfect="完全対", mm1="ミスマッチ1個", mm_tandem="ミスマッチ2個以上", mm_multi="ミスマッチ2個以上", internal_loop="ミスマッチ2個以上", bulge="ギャップ",
            dangle="突出端", terminal_mm="末端ミスマッチ")
ORDER = ["完全対", "ミスマッチ1個", "ミスマッチ2個以上", "ギャップ", "突出端", "末端ミスマッチ"]
LEGEND = """誤差 = 予測 - 実測 (Tm、C)。偏り = 誤差の平均、RMSE = 誤差の二乗平均平方根、中央値 = 誤差の大きさ (絶対値) の中央値。
測定 = 測定の数、二重鎖 = その中の違う二重鎖の数 (同じ二重鎖を何通りもの塩濃度で測った論文があるため、測定より少ない)。
primer3 は同じ塩濃度・鎖濃度で計算した値。短い二重鎖では一部だけの構造を答えて大きく外すことがあり、RMSE はその数本で大きくなる。"""
OUT = []


def say(s=""):
    print(s, flush=True)
    OUT.append(s)


def save(path):
    """画面に出した内容を残す。画面からのリダイレクトだと、Windows では文字コードが UTF-8 にならない"""
    open(path, "w", encoding="utf8").write("\n".join(OUT) + "\n")


def width(s):
    return sum(1 + (east_asian_width(c) in "WF") for c in s)


def pad(s, w):
    """全角を2文字ぶんと数えて、幅 w になるまで空白を足す"""
    return s + " " * (w - width(s))


def duplex(top, bottom):
    """二重鎖の名前。2本のどちらを上に書いても同じになる"""
    return min(f"{top}/{bottom}", f"{bottom[::-1]}/{top[::-1]}")


def paper(src):
    return "owczarzy2004" if src.startswith("owczarzy2004") else src


def primer3_tm(r):
    try:
        import primer3
    except ImportError:
        return np.nan
    f = 1.0 if str(r.sym) == "True" else 4.0
    try:
        return primer3.calc_heterodimer(r.top, r.bottom[::-1], mv_conc=max(r.na, 1e-3) * 1000, dv_conc=r.mg * 1000, dntp_conc=0, dna_conc=r.c_eff * f * 1e9, temp_c=37).tm
    except Exception:       # primer3 が扱えない長さや塩濃度
        return np.nan


def annotate(t):
    """予測 (pred) のある表に、誤差と集計用の列を足す。n は短いほうの鎖の長さ (ギャップの余分な塩基は数えない)"""
    for c in ("pred", "T_K", "c_eff", "na", "mg"):
        t[c] = pd.to_numeric(t[c], errors="coerce")
    t["obs"], t["kind"], t["n"] = t.T_K - 273.15, t.motif_class.map(KIND), np.minimum(t.top.str.len(), t.bottom.str.len())
    t["dup"], t["paper"] = [duplex(x, y) for x, y in zip(t.top, t.bottom)], t.src.map(paper)
    t["p3"] = [primer3_tm(r) for r in t.itertuples()]
    t["e"], t["e3"] = t.pred - t.obs, t.p3 - t.obs
    return t


def stat(e):
    e = e[np.isfinite(e)]
    return f"{e.mean():+6.2f} {np.sqrt((e ** 2).mean()):6.2f} {e.abs().median():6.2f}" if len(e) else "     -      -      -"


def table(title, rows, e="e", e3="e3"):
    """rows: [(行の名前, 表)]"""
    w = max(18, *(width(k) for k, q in rows)) + 2
    say(f"\n[{title}]\n" + pad("", w) + "測定 二重鎖 | 本プログラム         | primer3\n" + pad("", w) + "            |  偏り   RMSE 中央値  |  偏り   RMSE 中央値")
    for k, q in rows:
        if len(q):
            say(f"{pad(k, w)}{len(q):4d}   {q.dup.nunique():4d} | {stat(q[e])} | {stat(q[e3])}")


def kinds(x):
    return [(k, x[x.kind == k]) for k in ORDER]
