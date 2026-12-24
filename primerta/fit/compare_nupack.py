"""公開されている最近接パラメータ (NUPACK 形式の表) で同じ二重鎖の Tm を計算し、本プログラムの交差検証の予測と比べる。

  python fit/compare_nupack.py JSON_DIR [CV.csv]

JSON_DIR は dna04.json (SantaLucia 2004 の値) と dna24.json (Array Melt の著者が2025年に出した値) のあるフォルダー。
Zenodo 10.5281/zenodo.15299579 の SuppMaterials.zip の中の NNModelParameterFiles にある。結果は画面と fit/results/nupack.txt に出す。約30秒。
"""
import json
import os
import sys

import numpy as np
import pandas as pd

from report import annotate, kinds, pad, save, say
from summarize_cv import own_control

HERE = os.path.dirname(os.path.abspath(__file__))
R, T37, WC, MAX_LOOP = 1.987204e-3, 310.15, {"AT", "TA", "GC", "CG"}, 30


class Table:
    """NUPACK 形式の表。値はどれも (dH, dG37)。鎖の片はどちらも 5'->3' で渡す"""

    def __init__(self, path):
        d = json.load(open(path, encoding="utf8"))
        self.d = d["dH"], d["dG"]

    def get(self, name, key):
        return np.array([p[name][key] for p in self.d])

    def loop(self, u, v):
        """u と v の両端がそれぞれ対合し、間の塩基が対合していない部分"""
        a, b = len(u) - 2, len(v) - 2
        if a == b == 0:
            return self.get("stack", u + v)
        if a == 0 or b == 0:
            e = self.get("bulge_size", a + b - 1)
            if a + b == 1:
                return e + self.get("stack", u[0] + u[-1] + v[0] + v[-1])
            return e + self.get("terminal_penalty", u[0] + v[-1]) + self.get("terminal_penalty", v[0] + u[-1])
        if a == b == 1:         # dna24 の表は2本の鎖を入れ替えると少し違うので、平均する (NUPACK は u, v の順だけを使う)
            return (self.get("interior_1_1", u + v) + self.get("interior_1_1", v + u)) / 2
        if a + b == 3:
            return self.get("interior_1_2", u + v if a == 1 else v + u)
        if a == b == 2:
            return self.get("interior_2_2", u + v)
        n = self.get("asymmetry_ninio", 4), self.get("asymmetry_ninio", min(4, a, b) - 1)
        return (self.get("interior_size", a + b - 1) + np.minimum(n[0], abs(a - b) * n[1])
                + self.get("interior_mismatch", v[-2:] + u[:2]) + self.get("interior_mismatch", u[-2:] + v[:2]))

    def end(self, x, b, a, y):
        """二重鎖の端の対 a-b。x は b の 5' 側、y は a の 3' 側に続く塩基 (なければ空)。[端の補正, 積み重なり...]
        端の補正をこの向きで読むと、dna24 の著者が NUPACK 4.0.0.27 で計算した値と合う (逆向きでは合わない)"""
        e = [self.get("terminal_penalty", a + b)]
        if x:
            e.append(self.get("dangle_3", x + b + a))
        if y:
            e.append(self.get("dangle_5", b + a + y))
        if x and y:
            e.append(self.get("terminal_mismatch", x + b + a + y))
        return e


def melt(t, r):
    """Tm (C) を2通り返す。設計した塩基対のどの組み合わせができた形も数え、2つ目では端の外側の塩基の積み重なりも数える"""
    top, bot = r.top, r.bottom
    pr = [p for p in (tuple(map(int, x.split("-"))) for x in r.pairs.split(";") if x) if top[p[0]] + bot[p[1]] in WC]
    n = len(pr)
    if n < 3:
        return np.nan, np.nan
    at = lambda s, i: s[i] if 0 <= i < len(s) else ""
    left = [t.end(at(top, i - 1), top[i], bot[j], at(bot, j - 1)) for i, j in pr]
    right = [t.end(at(bot, j + 1), bot[j], top[i], at(top, i + 1)) for i, j in pr]
    loops = [[(k, t.loop(top[pr[k][0]:i + 1], bot[pr[k][1]:j + 1][::-1])) for k in range(m)
              if i - pr[k][0] + j - pr[k][1] - 2 <= MAX_LOOP] for m, (i, j) in enumerate(pr)]
    join = np.array([p["join_penalty"] for p in t.d])
    lnc = np.log(r.c_eff) - (np.log(2) if str(r.sym) == "True" else 0)
    gc, na, out = sum(c in "GC" for c in top + bot) / len(top + bot), np.log(max(r.na, 1e-3)), []
    for stacking in (False, True):
        def bound(T):
            g = lambda e: -(e[0] - T * (e[0] - e[1]) / T37) / (R * T)
            tip = lambda e: g(e[0]) + (np.logaddexp.reduce([0.] + [g(x) for x in e[1:]]) if stacking else 0.)
            z = np.zeros(n)
            for m in range(n):
                z[m] = np.logaddexp.reduce([tip(left[m])] + [z[k] + g(e) for k, e in loops[m]])
            return np.logaddexp.reduce(z + [tip(e) for e in right]) + g(join) + lnc
        lo, hi = 230., 400.
        for _ in range(16):         # 0.003 C まで
            m = (lo + hi) / 2
            lo, hi = (m, hi) if bound(m) > 0 else (lo, m)
        # 塩の補正 (Owczarzy 2004)。dna24 の論文と同じ式
        out.append(1 / (2 / (lo + hi) + (4.29 * gc - 3.95) * 1e-5 * na + 9.4e-6 * na * na) - 273.15)
    return out


if __name__ == "__main__":
    folder = sys.argv[1]
    t = annotate(pd.read_csv(sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "results", "cv_by_paper.csv"), keep_default_na=False))
    t = t[np.isfinite(t.e) & (t.role != "mg") & (t.how != "dG37")]
    say("""公開されている最近接パラメータ (NUPACK 形式の表) との比較。
本プログラムの列は cv_by_paper.csv、つまりその論文を推定から外して予測した値。誤差 = 予測 - 実測 (Tm、C)。
dna04 は2020年の版 (ほぼ SantaLucia 2004 の値。今の NUPACK は、G・T のミスマッチや端の値を直した dna04.2 以降を使う)。
dna24 は Array Melt の著者が2025年に出した値 (doi:10.1038/s41467-025-60455-4)。新しくなったのはミスマッチと端の対の値で、ギャップと塩基対の積み重なりの値は dna04 と同じ。
NUPACK そのものではなく、表の値を使って compare_nupack.py で計算した。設計した塩基対のどの組み合わせができた形も数え、ずれた位置の対合とヘアピンは数えない。
dna24 の1塩基どうしのミスマッチの値は、2本の鎖を入れ替えた2通りの平均 (NUPACK は片方だけを使う)。塩の補正は Owczarzy 2004 (dna24 の論文と同じ式)。
「端」の付いた列では、二重鎖の端の外側にある塩基の積み重なりも数える (NUPACK 4 の標準の設定にならった)。
dna04 の表では、G・T が1つだけのミスマッチは、どの配列でも同じ仮の値 (+2.0 kcal/mol) なので、完全対からの差が大きく外れる (15塩基以上では6測定)。""")
    cols = {"本プログラム": "e", "primer3": "e3"}
    for name in ("dna04", "dna24"):
        table = Table(os.path.join(folder, name + ".json"))
        v = np.array([melt(table, r) for r in t.itertuples()])
        for k, tail in enumerate(("", " 端")):
            t = t.assign(**{name + tail: v[:, k] - t.obs})
            cols[name + tail] = name + tail
    t = t[np.isfinite(t.dna04 + t.dna24)]
    c = own_control(t)
    for k in cols:
        c[k] = own_control(t.assign(e=t[cols[k]])).d
    f = lambda e: f"{e.mean():+6.2f} {np.sqrt((e ** 2).mean()):5.2f} {e.abs().median():5.2f}" if len(e) else " " * 18
    for part, m in (("短いほうの鎖が15塩基以上", lambda q: q.n >= 15), ("15塩基以上で Na+ が 0.2 M 以下", lambda q: (q.n >= 15) & (q.na <= 0.2)), ("15塩基未満", lambda q: q.n < 15)):
        say(f"\n======== {part}。各列は 偏り、RMSE、誤差の大きさの中央値")
        for title, q, name in (("Tm", t, cols), ("完全対からの Tm の差 (同じ論文・同じ塩濃度で測った、同じ配列の完全対と比べる)", c, {k: k for k in cols})):
            say(f"[{title}]\n" + pad("", 20) + "測定 | " + " | ".join(pad(k, 18) for k in cols))
            for k, z in kinds(q[m(q)]):
                if len(z):
                    say(f"{pad(k, 20)}{len(z):4d} | " + " | ".join(f(z[x][np.isfinite(z[x])]) for x in name.values()))
    save(os.path.join(HERE, "results", "nupack.txt"))
