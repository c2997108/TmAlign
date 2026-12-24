"""「1サイクルで鋳型が写し取られる確率」の定数を qPCR の実測で決め、別の実験で確かめる。

  python fit/calibrate_pcr.py FEATURES.csv [primerta/data/pcr_rules.json に書き込むなら --write]

FEATURES.csv は fit/pcr_features.py の出力。較正には 5' 末端に付加配列のある、完全に合うプライマーの Cq
(Weng 2026、55〜63 C、30/120 秒) だけを使う。画面に出す内容は fit/results/pcr.txt にも書く。
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from report import save, say

try:
    import primer3
except ImportError:
    primer3 = None          # 比較を省く

R = 1.987204e-3
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from primerta.conditions import Conditions   # noqa: E402
from primerta.energy import default_model   # noqa: E402
from primerta.pcr import Evaluator   # noqa: E402

RULE = os.path.join(HERE, "..", "primerta", "data", "pcr_rules.json")
TABLE3 = ["Stadhouders2010", "Bru2008_primer", "Bru2008_template", "Boyle2009", "Green2015", "Gohl2021", "Weng2026_mismatch"]     # 3'側のミスマッチの表のもと
MIXED, ENDPOINT = ["Kahsen2024", "Gohl2021"], ["HuangK2024", "Kwok1990"]     # 混ぜて競わせた実験 / 最後の産物の量だけを測った実験

t = pd.read_csv(sys.argv[1], low_memory=False)
rules = json.load(open(RULE, encoding="utf8"))
CAP = rules["loss_cap"]


def loss(p, dG, Ta, conc, sec, cap=CAP):
    rt = R * (np.asarray(Ta) + 273.15)
    g = np.asarray(dG) - rt * np.log(np.asarray(conc) / 0.4e-6)
    z = np.exp(np.clip(-p[0] * (g - p[1]) / rt, -60, 60)) * (np.asarray(sec) / 30.0) ** p[2]
    return np.minimum(-np.log2(np.maximum(-np.expm1(-z * np.log(2)), 1e-12)), cap)


def equilibrium(dG, Ta, conc):
    """平衡で付いている割合を、そのまま写し取りの確率とみなした場合の損 (比較用。DECIPHER の CalculateEfficiencyPCR と同じ考え方)"""
    x = np.asarray(dG) / (R * (np.asarray(Ta) + 273.15)) - np.log(np.asarray(conc))
    return np.minimum(np.log2(1 + np.exp(np.minimum(x, 60))), CAP)


def auc(x, y):
    """増えた組のほうが x が大きい確率 (0.5 = 区別できない、1 = 完全に分けられる)"""
    r = pd.Series(np.asarray(x, float)).rank().to_numpy()
    n1 = y.sum()
    return (r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * (~y).sum())


def auc_diff(x, base, y, *groups, n=1000):
    """AUC の差 (x - base) の 95% 範囲。同じプライマーや鋳型を使う組は独立でないので、組ではなくプライマーと鋳型 (groups) を引き直す"""
    rng, x, base = np.random.default_rng(0), np.asarray(x, float), np.asarray(base, float)
    ix = [pd.factorize(g)[0] for g in groups]
    d = []
    for _ in range(n):
        w = np.ones(len(y), int)
        for i in ix:
            w = w * np.bincount(rng.integers(0, i.max() + 1, i.max() + 1), minlength=i.max() + 1)[i]
        q = np.repeat(np.arange(len(y)), w)
        if 0 < y[q].sum() < len(q):
            d.append(auc(x[q], y[q]) - auc(base[q], y[q]))
    return "{:+.3f}〜{:+.3f}".format(*np.percentile(d, [2.5, 97.5]))


def primer3_tm(r):
    """プライマーと鋳型の部位の、primer3 での Tm。混合塩基は N にする"""
    if primer3 is None:
        return np.nan
    p = "".join(c if c in "ACGT" else "N" for c in r.primer_5to3)
    t = r.template_site_5to3_same_sense.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    return primer3.calc_heterodimer(p, t, mv_conc=50, dv_conc=r.Mg_mM, dntp_conc=0.8, dna_conc=r.conc_M * 4e9, temp_c=r.Ta).tm


w = t[(t.dataset == "Weng2026_matched") & t.dG.notna()].copy()
w = w[w.tail_5p.fillna("").str.len() > 0]
w["site"] = w.template_id
base = w[w.Ta < w.Tm].groupby("site").outcome.median()
w = w[w.site.isin(base.index)]
y, cap = (w.outcome - w.site.map(base)).to_numpy(), (50 - w.site.map(base)).to_numpy()
y = np.minimum(y, cap)
a = [w.dG.to_numpy(), w.Ta.to_numpy(), w.conc_M.to_numpy(), w.anneal_s.to_numpy()]
f = lambda p, i: np.minimum(p[3] + loss(p, *(x[i] for x in a), cap=99), cap[i])
fit = lambda i: least_squares(lambda p: f(p, i) - y[i], [1.8, -8, 1.2, 0.3], loss="soft_l1", f_scale=1.5).x
allr = np.arange(len(y))
p = fit(allr)
S = w.site.to_numpy()
out = np.zeros(len(y))
for s in np.unique(S):
    out[S == s] = f(fit(allr[S != s]), allr[S == s])
rng = np.random.default_rng(0)
B = np.array([fit(np.concatenate([allr[S == s] for s in rng.choice(np.unique(S), len(np.unique(S)))])) for _ in range(60)])
e = out - y
say(f"較正 (Weng 2026、付加配列つき {len(y)} 点、{len(np.unique(S))} 部位): h {p[0]:.2f}  G50 {p[1]:.2f}  a {p[2]:.2f}")
say("  95% 範囲 h {:.2f}〜{:.2f}  G50 {:.2f}〜{:.2f}  a {:.2f}〜{:.2f}".format(*np.percentile(B[:, :3], [2.5, 97.5], axis=0).T.ravel()))
say(f"  部位を1つずつ外した予測: 中央絶対誤差 {np.median(abs(e)):.2f} サイクル、RMSE {np.sqrt((e ** 2).mean()):.2f}、R2 {1 - (e ** 2).sum() / ((y - y.mean()) ** 2).sum():.2f}")
z = np.minimum(equilibrium(*a[:3]), cap) - y
say(f"  比較用の平衡の式 (下の説明を参照): 中央絶対誤差 {np.median(abs(z)):.2f} サイクル、RMSE {np.sqrt((z ** 2).mean()):.2f}")

# ---------------------------------------------------------------- 遅れ始める温度 (同じ論文の、付加配列のないプライマー。較正には使っていない)
ev = Evaluator(default_model(), Conditions(na=0.05, mg=0.003, dntp=0.0008, primer=0.4e-6), uncertainty=False)
w = t[(t.dataset == "Weng2026_matched") & t.dG.notna() & t.tail_5p.isna() & (t.anneal_s == 30)]
span, few = [], 0         # (予測、実測の下限、実測の上限、部位、比べる値3つ)。測った範囲で遅れ始めなければ、下限か上限しか分からない
for site, g in w.groupby("template_id"):
    g = g.groupby(["Ta", "primer_5to3"]).agg(cq=("outcome", "median"), Tm=("Tm", "median")).reset_index()
    base = g.sort_values("Tm").groupby("Ta").cq.apply(lambda c: c.iloc[-3:].median())       # 基準: 同じ部位に最も強く結合する3本
    for seq, k in g.groupby("primer_5to3"):
        T, late = k.Ta.to_numpy(), (k.cq - k.Ta.map(base)).to_numpy()
        if len(T) < 3:
            few += 1
            continue
        i = next((i for i in range(len(T) - 1) if late[i] <= 1 < late[i + 1]), None)
        lo, hi = [T[i] + (1 - late[i]) / (late[i + 1] - late[i]) * (T[i + 1] - T[i])] * 2 if i is not None else (-np.inf, T[0]) if late[0] > 1 else (T[-1], np.inf)
        p3 = primer3.calc_tm(seq, mv_conc=50, dv_conc=3, dntp_conc=0.8, dna_conc=400) if primer3 else np.nan
        span.append((ev.perfect_ta_max(ev.primer(seq)), lo, hi, site, k.Tm.median(), p3, sum(2 if c in "AT" else 4 for c in seq)))
v, lo, hi = np.array([x[:3] for x in span]).T
k = lo == hi
e = (v - lo)[k]
first = [(i, j) for i in range(len(v)) for j in range(len(v)) if hi[i] < lo[j]]          # i のほうが先に遅れ始めたと分かる組
right = lambda x: np.mean([(x[i] < x[j]) + (x[i] == x[j]) / 2 for i, j in first])
say("\n遅れが1サイクルになる温度 (Weng 2026、付加配列のない完全に合うプライマー、30秒。較正には使っていない)")
say(f"  {len(e)} 本、{len({x[3] for x, y in zip(span, k) if y})} 部位: 予測 - 実測の平均 {e.mean():+.1f} C、中央絶対誤差 {np.median(abs(e)):.1f} C、RMSE {np.sqrt((e ** 2).mean()):.1f} C、最大 {abs(e).max():.1f} C")
say(f"  測った温度は 55〜63 C だけなので、実測は {lo[k].min():.1f}〜{lo[k].max():.1f} C に限られる。全部に実測の平均を答えた場合の RMSE は {lo[k].std():.1f} C")
for n, i in (("平衡で半分に付く温度 (このプログラムの Tm) ", 4), ("primer3 の Tm (プライマー 0.4 uM、1価イオン 50 mM、Mg2+ 3 mM、dNTP 0.8 mM) ", 5)):
    d = (np.array([x[i] for x in span]) - lo)[k]
    if np.isfinite(d).all():
        say(f"  比較: {n}を答えた場合、平均 {d.mean():+.1f} C、RMSE {np.sqrt((d ** 2).mean()):.1f} C、平均のずれを除くと {d.std():.1f} C (このプログラムは {e.std():.1f} C)")
say(f"  ほかに、測った最高の温度でも遅れない {np.isinf(hi).sum()} 本、最低の温度 (55 C) でもう遅れている {np.isinf(lo).sum()} 本、測った温度が3点未満の {few} 本は、温度が決まらないので除いた")
say(f"  温度が3点以上ある {len(v)} 本の、どちらが先に遅れ始めたか分かる {len(first)} 組のうち、予測が当たった割合 {right(v):.0%} (でたらめなら 50%)")
say("  比較: 同じ組で、次の値の低いほうが先に遅れると答えた場合の、当たった割合")
for n, i in (("このプログラムの Tm", 4), ("primer3 の Tm", 5), ("2 x (A+T の数) + 4 x (G+C の数)", 6)):
    x = np.array([q[i] for q in span], float)
    if np.isfinite(x).all():
        say(f"    {n} {right(x):.0%}")

# ---------------------------------------------------------------- 別の実験での確認
t["exo"] = t.polymerase.fillna("").str.contains("KAPA|Phusion|SuperFi|Q5|repliQa|Ex Taq", case=False)
pe = [p[0], np.where(t.exo, rules["priming"]["G50_proofreading"], p[1]), p[2]]       # 校正活性のある酵素は、プログラム本体と同じ定数で
for k in ("", "2", "_ref", "_ref2"):
    t["hyb" + k] = loss(pe, t["dG" + k], t.Ta, t.conc_M, t.anneal_s.fillna(30))
    t["eq" + k] = equilibrium(t["dG" + k], t.Ta, t.conc_M)
q = t[t.log2_rel_efficiency.notna() & t.hyb.notna()].copy()
exo = q.exo
two = q.dataset.str.startswith("Shaffer")
for n, h in (("pred", "hyb"), ("pred_eq", "eq")):
    q[n] = -((q[h] - q[h + "_ref"].fillna(0)) + np.where(exo, 0, q.ext - q.ext_ref.fillna(0)))
    q.loc[two, n] -= ((q[h + "2"] - q[h + "_ref2"].fillna(0)) + np.where(exo, 0, q.ext2 - q.ext_ref2.fillna(0)))[two]
q["obs"] = q.log2_rel_efficiency
pool = q.reference == "geomean of pool"                 # 混ぜたプライマーの幾何平均と比べた実測は、予測も同じ基準に直す
q.loc[pool, "pred"] -= q[pool].groupby(["polymerase", "template_id", "Ta"]).pred.transform("mean")
q["set"] = q.dataset + " / " + q.polymerase.fillna("").str[:22]
say(f"\n欠陥のあるプライマーの増幅の遅れ (log2、予測と実測)。校正活性のある酵素は、プログラム本体と同じ G50 ({rules['priming']['G50_proofreading']}) で計算した。"
    "\nPhusion と SuperFi II の測定は、その値を決めるのに使ったので、独立した確認ではない")
for k, g in q.groupby("set"):
    d = g.pred - g.obs
    r = np.corrcoef(g.pred, g.obs)[0, 1] if len(g) > 4 and g.pred.std() > 0 else np.nan
    say(f"  {k:46s} n={len(g):4d}  r {r:5.2f}  中央絶対誤差 {np.median(abs(d)):5.2f}  偏り {d.mean():6.2f}  実測の平均 {g.obs.mean():6.2f}")
# 部位もプライマーも基準とまったく同じ組は、予測が必ず 0 になるので除く
same = (q.template_site_5to3_same_sense == q.reference_site_5to3) & (q.primer_5to3 == q.reference_primer_5to3.fillna(q.primer_5to3)) & (
    q.primer2_5to3.isna() | q.reference_site2_5to3.isna() | (q.template_site2_5to3_same_sense == q.reference_site2_5to3))
x = q[~exo & ~q.dataset.isin(MIXED + ENDPOINT) & ~same]
say(f"\n遅れの誤差 (サイクル)。Taq 系の酵素で、プライマーどうしを競わせず、増え方の遅れを測った {x.dataset.nunique()} 種類の実験のうち、基準と配列の違う組")
late = x[x.obs < -1]
new = lambda g: g[~g.dataset.isin(TABLE3)]
for k, g in (("全部", x), ("実測の遅れが1サイクルを超える組", late), ("定数を決めるのに使っていない実験だけ", new(x)), ("  そのうち実測の遅れが1サイクルを超える組", new(late))):
    d, z = g.pred - g.obs, g.pred_eq - g.obs
    say(f"  {k}: n={len(g)}  中央絶対誤差 {np.median(abs(d)):.1f}  RMSE {np.sqrt((d ** 2).mean()):.1f}  (比較用の平衡の式: {np.median(abs(z)):.1f}、{np.sqrt((z ** 2).mean()):.1f})")
say(f"  定数を決めるのに使っていない実験: {'、'.join(sorted(set(new(x).dataset)))}")
say("  比較用の平衡の式: 同じ dG から、平衡で付いている割合 x 伸長の効率 で遅れを出したもの (DECIPHER の CalculateEfficiencyPCR と同じ考え方)")

d = t[(t.dataset == "Doering2019") & t.hyb.notna()].copy()
d["L"], d["mm"], d["p3"] = d.hyb + d.ext, d.n_mm + 2 * d.n_gap, [primer3_tm(r) for r in d.itertuples()]
lab = d.binary_label.astype(float).to_numpy() > 0.5
say(f"\nゲルのバンドの有無 (Doering 2019、Taq、25サイクル、{d.primer_5to3.nunique()} プライマー x {d.template_id.nunique()} 鋳型 = {len(d)} 組、増えたのは {lab.sum()} 組)")
say("  AUC と、ミスマッチの数だけで決めた場合との差 (かっこ内はプライマーと鋳型を引き直した 95% 範囲)")
for k, v in (("遅れの予測", -d.L), ("このプログラムの Tm", d.Tm), ("このプログラムの dG", -d.dG), ("primer3 の Tm", d.p3)):
    if v.notna().all():
        say(f"  {k}: {auc(v, lab):.3f}  差 {auc(v, lab) - auc(-d.mm, lab):+.3f} ({auc_diff(v, -d.mm, lab, d.primer_5to3, d.template_id)})")
say(f"  ミスマッチの数: {auc(-d.mm, lab):.3f}")
b = pd.cut(d.L, [-1, 0.5, 1, 2, 3, 5, 7, 10, 14, 19, 22, 25, 28, np.inf],
           labels=["0.5 まで", "0.5〜1", "1〜2", "2〜3", "3〜5", "5〜7", "7〜10", "10〜14", "14〜19", "19〜22", "22〜25", "25〜28", "28 より上"])
say("  予測した遅れ (サイクル) ごとの、増えた組の割合")
for k in b.cat.categories:
    g = lab[(b == k).to_numpy()]
    if len(g):
        say(f"    {k:10s} {g.mean():4.0%}  ({g.sum()} / {len(g)})")
near, few = (d.L <= 14).to_numpy(), (d.mm <= 3).to_numpy()
say(f"  14サイクル以内は {near.sum()} 組中 {lab[near].sum()} 組が増えた。ただし {(near & few).sum()} 組はミスマッチが3個以下で、3個以下なら遅れによらず {few.sum()} 組中 {lab[few].sum()} 組が増えている")

s = t[(t.dataset == "Sommer1989") & t.hyb.notna()]
lab = s.binary_label.astype(float).to_numpy() > 0.5
say(f"\nゲルのバンドの有無 (Sommer 1989、Taq、37 C、25サイクル、{len(s)} 組、増えたのは {lab.sum()} 組): AUC {auc(-(s.hyb + s.ext), lab):.2f}、ミスマッチの数 {auc(-s.n_mm, lab):.2f}")

k = t[(t.dataset == "Kayama2021") & t.hyb.notna() & t.hyb2.notna()].copy()
k["L"], k["mm"] = k.hyb + k.ext + k.hyb2 + k.ext2, k.n_mm + 2 * k.n_gap + k.n_mm2.fillna(0) + 2 * k.n_gap2.fillna(0)
lab = k.binary_label.astype(float).to_numpy() > 0.5
pair = k.primer_5to3 + "/" + k.primer2_5to3
say(f"\n増えたかどうか (Kayama 2021、{pair.nunique()} プライマー対、{len(k)} 組、2本の遅れの合計): AUC {auc(-k.L, lab):.3f}、ミスマッチの数 {auc(-k.mm, lab):.3f}、"
    f"差 {auc(-k.L, lab) - auc(-k.mm, lab):+.3f} (95% 範囲 {auc_diff(-k.L, -k.mm, lab, pair)})")
if "--write" in sys.argv:
    rules["priming"].update(h=round(float(p[0]), 3), G50=round(float(p[1]), 3), a=round(float(p[2]), 3))
    json.dump(rules, open(RULE, "w", encoding="utf8"), ensure_ascii=False, indent=1)
    print("書き込みました")
t.to_csv(sys.argv[1].replace(".csv", "_pred.csv"), index=False)
save(os.path.join(HERE, "results", "pcr.txt"))
