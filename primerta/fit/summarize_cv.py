"""交差検証の結果を集計する。primer3-py が入っていれば、同じ行を primer3 でも計算して並べる。

  python fit/summarize_cv.py CV.csv [CV2.csv ...]

結果は画面と、最初の CSV と同じフォルダーの summary.txt に出す。
誤差はどれも Tm (C)。dG37 しか載っていない論文の行は「dG37 がその値になる濃度での Tm = 37 C」と読みかえてある (数学的に同じ)。
この行は濃度が架空の値で、Tm を測った行 (how = Tm, dHdS) と誤差の意味が少し違うので、分けて集計する。
"""
import os
import sys

import numpy as np
import pandas as pd

from report import LEGEND, annotate, kinds, save, say, table

def own_control(x):
    """欠陥のある二重鎖の誤差から、同じ論文・同じ塩濃度で測った、片方の鎖が同じ完全対の誤差を引く (d, d3)。その完全対がない行は除く"""
    key = lambda r: [(r.src, r.na, r.mg, s) for s in {r.top, r.bottom[::-1]}]
    ref = {}
    for r in x[x.kind == "完全対"].itertuples():
        for k in key(r):
            ref.setdefault(k, {})[r.Index] = r.e, r.e3
    v, rows = x[x.kind != "完全対"], []
    for r in v.itertuples():
        c = {q: e for k in key(r) for q, e in ref.get(k, {}).items()}
        rows.append(np.mean(list(c.values()), axis=0) if c else (np.nan, np.nan))
    v = v.assign(d=v.e - np.array([a for a, _ in rows]), d3=v.e3 - np.array([b for _, b in rows]))
    return v[v.d.notna()]


if __name__ == "__main__":
    say("交差検証の結果。cv_by_sequence.csv は配列ごとに、cv_by_paper.csv は論文ごとに、学習から外して予測した値 (論文ごとのほうが厳しい)。\n")
    say(LEGEND)
    for path in sys.argv[1:]:
        t = annotate(pd.read_csv(path, keep_default_na=False))
        ok = t[np.isfinite(t.e)]
        x, g, m = ok[(ok.role != "mg") & (ok.how != "dG37")], ok[ok.how == "dG37"], ok[ok.role == "mg"]
        say(f"\n======== {os.path.basename(path)}: {len(t)} 測定 (Tm を測ったもの {len(x)}、dG37 だけのもの {len(g)}、Mg2+ のある溶液の Tm {len(m)}、"
            f"計算できなかったもの {len(t) - len(ok)})")
        table("Tm、全部の長さ", kinds(x))
        table("Tm、短いほうの鎖が15塩基以上", kinds(x[x.n >= 15]))
        table("Tm、短いほうの鎖が15塩基以上で Na+ が 0.2 M 以下", kinds(x[(x.n >= 15) & (x.na <= 0.2)]))
        # 欠陥で Tm が何度下がるかの誤差。同じ配列の完全対がある測定だけ
        c = own_control(x)
        table("完全対からの Tm の差、短いほうの鎖が15塩基以上 (同じ論文・同じ塩濃度で測った、同じ配列の完全対と比べる)", kinds(c[c.n >= 15]), "d", "d3")
        table("同じ差、Na+ が 0.2 M 以下", kinds(c[(c.n >= 15) & (c.na <= 0.2)]), "d", "d3")
        # 同じ配列の完全対がない測定も含めるため、同じ論文・同じ塩濃度の完全対すべての平均の誤差を引いたもの (論文ごとの系統的なずれを除く)
        ref = x[x.kind == "完全対"].groupby(["src", "na", "mg"])[["e", "e3"]].mean().add_suffix("0")
        v = x[x.kind != "完全対"].join(ref, on=["src", "na", "mg"])
        v = v[v.e0.notna()].assign(d=lambda q: q.e - q.e0, d3=lambda q: q.e3 - q.e30)
        table("完全対からの Tm の差、全部の長さ (同じ論文・同じ塩濃度の完全対すべての平均と比べる)", kinds(v), "d", "d3")
        table("完全対からの Tm の差、短いほうの鎖が15塩基以上 (同上)", kinds(v[v.n >= 15]), "d", "d3")
        b = x[x.kind == "ギャップ"]
        table("ギャップの内訳 (Tm)", [(k, q) for k, q in b.groupby("paper")] + [("piao2008 を除く全部", b[b.paper != "piao2008"])]
              + [(k, b[m]) for k, m in (("1塩基", b.cls == "bulge1"), ("2塩基", b.cls == "bulge2"), ("3〜5塩基", ~b.cls.isin(["bulge1", "bulge2"])))])
        table("dG37 だけの論文 (Tm に読みかえた誤差)", kinds(g))
        if len(m):
            table("Mg2+ のある溶液の Tm (学習には使っていない。完全対の大部分は、補正式を作った著者自身の測定)", kinds(m))
    save(os.path.join(os.path.dirname(sys.argv[1]), "summary.txt"))
