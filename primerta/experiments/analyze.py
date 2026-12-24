"""合成鋳型の実験 (蛍光融解と温度勾配 qPCR) の解析。

  python experiments/analyze.py simulate DIR                           模擬データを作る。入力の書き方の見本にもなる
  python experiments/analyze.py curves RAW.csv PLATE.csv -o MELT.csv   融解曲線から Tm を求める
  python experiments/analyze.py melt MELT.csv ... -o DIR               Tm の実測値でパラメータを更新し、DIR に書く
  python experiments/analyze.py qpcr QPCR.csv ... --buffer ID          使っている試薬の定数 G50 を求める

入力は CSV か TSV。文字コード (UTF-8、UTF-16、Shift_JIS) と区切り (コンマ、タブ、セミコロン) は自動で見分け、表の前にある装置の説明の行は飛ばす。
melt と qpcr には、くり返しやプレートごとのファイルをいくつ並べてもよい (結果/*.csv のようにも書ける)。

RAW.csv        実機の書き出し。Temperature, A1, A2, ... の横長の表か、Well Position, Temperature, Fluorescence の縦長の表。
               降温と昇温を続けて測ったデータは、温度の向きが変わる所で分ける
PLATE.csv      plates/ の配置表 (well, name, buffer, plate, quencher, primer)
MELT.csv の列: name, buffer, Tm  (あれば plate, sd)。name は oligos.csv の名前、buffer は 1M または試薬名 (takara_taq など)、
               Tm は「色素の半分が鋳型から離れる温度」(C)。同じ name・buffer・plate の行は中央値にまとめる。Tm が空欄の行は使わない
               oligos.csv にない配列は、name の代わりに primer と site (プライマーと同じ向きの鋳型) の列を書く
QPCR.csv の列: name, Ta, Cq  (あれば plate)。各 plate に、完全に合う鋳型 (T01 など) を必ず入れる
               Cq が数値でない行 (空欄、Undetermined、N/A など) は「増えなかった」とみなす。完全に合う鋳型では失敗とみなして除く
               name が T01_1/10、T01_1/100 の行は、完全な鋳型の希釈系列として増幅効率の計算に使う。NTC の行は使わない
               name が T02_tail の行 (プライマーを tail に替えて測ったもの) があれば、鋳型の量の違いを補正する

反応条件が試薬の既定値と違うときは --primer --mg --mono --dntp --dmso で指定する (python -m primerta と同じ名前と単位)。
更新後のパラメータは  python -m primerta ... --params DIR  で使える。qPCR で求めた定数は  --g50  で渡す。
"""
import argparse
import csv
import glob
import json
import math
import os
import re
import sys

import numpy as np
from assay import CONC, CQ_MAX, EXTRA, PRIMERS, SCATTER, Assay, add_options, buffer, count_defects, default_g50, load_cov, options, proofreading
from primerta.energy import DATA, Model, default_model
from primerta.hybrid import T0, R
from primerta.pcr import RULES, priming_loss

HERE = os.path.dirname(os.path.abspath(__file__))
GOOD, GOOD_CQ = 1.5, 2.0        # 判定の目安: Tm の予測誤差 (C、二乗平均平方根) と、遅れの予測誤差 (サイクル、平均絶対値)
MIN_DEF = 5         # 判定に必要な、欠陥のある鋳型の本数
EFF = 0.85, 1.1     # 増幅効率の正しい範囲。外れたら、希釈の誤りとみなして 0.95 を使う
SD_DYE = 2.5        # プライマーと緩衝液ごとの Tm のずれ (色素・消光基・隣の二本鎖の効果) の事前の幅 (C)
SD_PLATE = 0.5      # プレートごとの Tm のずれ (温度計の誤差) の事前の幅 (C)
SD_WELL = 0.4       # Tm の1回の測定誤差 (C)。sd の列がないときに使う
NEAR, SD_NEAR = 5, 2.5          # プライマーの 5' 端からこの塩基数以内の欠陥は、隣の色素と消光基の影響を受ける。その分として加える誤差 (C)
SD_G50 = 0.8        # 試薬の定数 G50 の、試薬によるばらつき (kcal/mol)。模擬データに使う
HYSTERESIS = 0.5    # 降温と昇温の Tm の差の限度 (C)。これを超えるときは平衡になっていない
WHY_MAIN = "ギャップのパラメータを良くしたい場合だけ、本実験へ進んでください。アニーリング温度を決めるだけなら必要ありません"
ROUGH = "  {} 本での判定は大まかな目安です。測っていない種類の部位でも同じ精度になる、という保証ではありません"


# ---------------------------------------------------------------------- 表の読み書き
def number(x):
    """数値。空欄や NA、Undetermined など、数値でないものは None"""
    try:
        v = float(str(x).replace(",", ""))
    except ValueError:
        return None
    return v if math.isfinite(v) else None


HEAD = re.compile(r"name|site|primer|buffer|plate|tm|ta|cq|well( ?position)?|temp.*|fluorescence|[A-H]\d\d?", re.I)       # 見出しに使われる列名


def read(path, need=()):
    """表 -> [{列名: 値}]。文字コードと区切りは自動で見分け、見出しより前の行と空の行は飛ばす。need = なければならない列"""
    with open(path, "rb") as f:
        b = f.read()
    for code in ("utf-16",) if b[:2] in (b"\xff\xfe", b"\xfe\xff") else ("utf-16-le",) if b[1:2] == b"\0" else ("utf-8-sig", "cp932"):
        try:
            text = b.decode(code)
            break
        except UnicodeDecodeError:
            continue
    else:
        raise SystemExit(f"{path}: 文字コードが分かりません。CSV UTF-8 で保存し直してください")
    lines = text.splitlines()
    for q, line in enumerate(lines):                    # 見出し = 知っている列名が2つ以上ある最初の行
        sep = max("\t,;", key=line.count)
        head = [x.strip() for x in next(csv.reader([line], delimiter=sep), [])]
        if sum(bool(HEAD.fullmatch(x)) for x in head) > 1:
            break
    else:
        raise SystemExit(f"{path}: 見出しの行 (name と Tm、Temperature と A1 など) が見つかりません")
    lost = [k for k in need if k not in head]
    if lost:
        raise SystemExit(f"{path}: {'、'.join(lost)} の列がありません (見出しは {'、'.join(x for x in head if x)[:200]})")
    rows = [[x.strip() for x in r] for r in csv.reader(lines[q + 1:], delimiter=sep)]
    if sep != "," and not any(re.fullmatch(r"-?[\d,]*\.\d+", x) for r in rows for x in r):       # 小数点がコンマの表
        rows = [[re.sub(r"^(-?\d+),(\d+)$", r"\1.\2", x) for x in r] for r in rows]
    return [{k: x for k, x in zip(head, r + [""] * len(head)) if k} for r in rows if any(r)]


def write(path, rows):
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def read_all(paths, need):
    """いくつかの表をまとめて読む。plate の列がなければファイル名を使う。ファイルが違えば、同じ plate 名でも別のプレートとして扱う"""
    out, paths = [], [x for p in paths for x in sorted(glob.glob(p)) or [p]]                # PowerShell は *.csv を展開しない
    for p in paths:
        stem = os.path.splitext(os.path.basename(p))[0]
        for r in read(p, need):
            x = r.get("plate", "")
            out.append({**r, "plate": x if x and len(paths) == 1 else f"{stem}/{x}" if x else stem})
    return out


def oligos():
    return {r["name"]: r for r in read(os.path.join(HERE, "oligos.csv"))}


def well_name(x):
    """A01 や a1 -> A1。ウェルの名前でなければ None"""
    return x[0].upper() + str(int(x[1:])) if re.fullmatch(r"[A-Ha-h](0?[1-9]|1[0-2])", x) else None


def known(rows, book):
    """oligos.csv にある名前 (と、配列を直接書いた行) だけを残し、残りの名前を表示する"""
    base = lambda r: re.sub(r"_(1/\d+|tail)$", "", r.get("name", ""))
    ok = [r for r in rows if base(r) in book or r.get("primer") and r.get("site")]
    lost = sorted({r.get("name", "") or "(空欄)" for r in rows if r not in ok and not r.get("name", "").upper().startswith("NTC")})
    if lost:
        print("注意: oligos.csv にない名前の行は使いません: " + "、".join(lost))
    return ok


class Row:
    """測定1点 (同じ条件のウェルをまとめたもの)。kw = 反応条件 (buffer() の引数)"""

    def __init__(self, r, book, **kw):
        if r.get("name") in book:
            o = book[r["name"]]
            self.name, self.primer, self.ap, self.as_ = r["name"], PRIMERS[o["primer"]], o["primer_aligned"], o["site_aligned_same_sense"]
            self.kind = o["category"]
        elif r.get("primer") and r.get("site"):
            self.primer, self.as_ = r["primer"].upper(), r["site"].upper()
            self.ap, self.kind, self.name = self.primer, "そのほか", r.get("name") or r["site"]
        else:
            raise SystemExit(f"oligos.csv にない名前です: {r}")
        self.site, self.buffer, self.plate = self.as_.replace("-", ""), r.get("buffer", ""), r.get("plate") or "1"
        self.cond = buffer(self.buffer, **{"conc": CONC, **kw}) if "buffer" in r else None
        self.n_def = count_defects(self.ap, self.as_) if len(self.ap) == len(self.as_) else 2
        self.near = near_dye(self.ap, self.as_)


def near_dye(ap, as_):
    """プライマーの 5' 端から NEAR 塩基以内に欠陥があるか"""
    n = 0
    for a, b in zip(ap, as_):
        n += a != "-"
        if n > NEAR:
            return False
        if a != b:
            return True
    return False


# ---------------------------------------------------------------------- 融解曲線 -> Tm
def bound_fraction(T, Tm, dH, dye=0.1, template=0.3):
    """標識プライマーのうち鋳型に付いている割合。濃度 (uM) は dye < template"""
    lnKc = -dH / R * (1.0 / (T + T0) - 1.0 / (Tm + T0))         # K x (鋳型 - 色素/2)。Tm で 1 になる
    k = (template - dye / 2) * np.exp(-np.clip(lnKc, -60, 60))   # 解離定数 (uM)
    b = dye + template + k
    return (b - np.sqrt(b * b - 4 * dye * template)) / (2 * dye)


def fit_curve(T, F):
    """二状態の融解 + 直線の基準線2本を当てはめる -> dict(Tm, dH, 振幅, 残差)"""
    from scipy.optimize import least_squares
    x = (T - T.mean()) / 50.0

    def solve(q):
        f = bound_fraction(T, *q)
        A = np.stack([f, f * x, 1 - f, (1 - f) * x], 1)
        c = np.linalg.lstsq(np.vstack([A, np.diag([0, 0.03, 0, 0.03])]), np.concatenate([F, np.zeros(4)]), rcond=None)[0]     # 傾きは弱く 0 に寄せる
        return A @ c - F, c

    best = None
    for tm in np.arange(T.min() + 5, T.max() - 4, 8.0):
        r = least_squares(lambda q: solve(q)[0], [tm, -110.0], bounds=([T.min() - 20, -300.0], [T.max() + 20, -25.0]), x_scale=[5.0, 40.0])
        if best is None or r.cost < best.cost:
            best = r
    e, c = solve(best.x)
    amp = abs((c[2] - c[0]) + (c[3] - c[1]) * (best.x[0] - T.mean()) / 50.0)
    return dict(Tm=float(best.x[0]), dH=float(best.x[1]), amp=float(amp), rmse=float(np.sqrt(np.mean(e ** 2))))


def runs(T, turn=2.0):
    """温度の向きが変わる所で分けた区間 [(昇温か, 番号の並び)]。turn C より小さい逆行は雑音とみなす"""
    out, start, top, up = [], 0, 0, None                # top: 今の向きで最も進んだ所
    for i in range(1, len(T)):
        if up is None:
            if abs(T[i] - T[start]) > turn:
                up, top = T[i] > T[start], i
        elif (T[i] >= T[top]) == up:
            top = i
        elif abs(T[i] - T[top]) > turn:
            out.append((up, np.arange(start, top + 1)))
            start, top, up = top, i, not up
    out.append((up is not False, np.arange(start, len(T))))
    return [(u, i) for u, i in out if abs(T[i[-1]] - T[i[0]]) > 20]


def read_curves(path):
    """-> {ウェル: [(昇温か, 温度 (低い順), 蛍光)]}, 使えないウェル [(名前, 理由)]"""
    rows = read(path)
    low = {k.lower().replace(" ", ""): k for k in rows[0]}
    tcol = next((low[k] for k in low if k.startswith("temp")), None)
    if tcol is None:
        raise SystemExit(f"{path}: Temperature の列がありません")
    raw = {}
    if "fluorescence" in low:
        wcol = low.get("wellposition", low.get("well"))
        for r in rows:
            raw.setdefault(well_name(r[wcol]), []).append((number(r[tcol]), number(r[low["fluorescence"]])))
    else:
        for k in filter(well_name, rows[0]):
            raw[well_name(k)] = [(number(r[tcol]), number(r[k])) for r in rows]
    out, bad = {}, []
    for w, v in raw.items():
        ok = [x for x in v if None not in x]
        if len(ok) < 0.9 * len(v) or not any(f for _, f in ok):                 # 少しの空欄は、その点だけを除く
            bad.append((w, "空欄が多い" if len(ok) < 0.9 * len(v) else "値がすべて 0"))
            continue
        T, F = np.array(ok).T
        v = [(up, T[i][np.argsort(T[i])], F[i][np.argsort(T[i])]) for up, i in runs(T)]
        if v:
            out[w] = v
        else:
            bad.append((w, "温度の範囲が 20 C 以下"))
    return out, bad


def cmd_curves(a):
    F, lost = read_curves(a.RAW)
    book = {well_name(r["well"]): r for r in read(a.PLATE, ("well", "name", "buffer"))}
    lost = [(w, x) for w, x in lost if w in book]
    lost += [(w, "データがない") for w in book if w not in F and w not in dict(lost)]
    if lost:
        print("注意: 次のウェルは使いません: " + "、".join(f"{w} {book[w]['name']} ({x})" for w, x in lost))
    plate = [{"plate": "1", **r, "well": w} for w, r in book.items() if w in F]
    key = lambda r, up: (r["buffer"], r.get("primer", ""), up)
    blank = {}
    for r in plate:
        if r.get("quencher") == "なし":
            for up, T, f in F[r["well"]]:
                blank.setdefault(key(r, up), []).append((T, f / f.mean()))
    out = []
    print(f"  {'ウェル':4s} {'鋳型':8s} {'緩衝液':12s} 向き    Tm      dH   判定")
    for r in plate:
        if r.get("quencher") == "なし":
            continue
        good = {}
        for up, T, y in F[r["well"]]:
            if key(r, up) in blank:                     # 色素そのものの温度依存を割る
                y = y / np.mean([np.interp(T, *b) for b in blank[key(r, up)]], 0)
            f = fit_curve(T, y / y.max())
            bad = [m for m, x in (("融解が小さい", f["amp"] < 8 * f["rmse"] or f["amp"] < 0.1), ("測定範囲の端", not T.min() + 4 < f["Tm"] < T.max() - 4),
                                  ("二状態から外れる", not -260 < f["dH"] < -40)) if x]
            print(f"  {r['well']:4s} {r['name']:8s} {r['buffer']:12s} {'昇温' if up else '降温'} {f['Tm']:6.2f} {f['dH']:7.0f}   {'、'.join(bad) or 'OK'}")
            if not bad:
                good[up] = f
        if good:                                        # 降温と昇温の両方があれば、平均が平衡の値に近い
            mean = lambda k: float(np.mean([f[k] for f in good.values()]))
            out.append({"name": r["name"], "buffer": r["buffer"], "Tm": round(mean("Tm"), 2), "plate": r["plate"], "well": r["well"], "dH": round(mean("dH"), 1),
                        "up_minus_down": round(good[True]["Tm"] - good[False]["Tm"], 2) if len(good) == 2 else ""})
    if not out:
        raise SystemExit("使える曲線がありません")
    write(a.output, out)
    print(f"\n{len(out)} ウェルの Tm を {a.output} に書きました")
    d = [r["up_minus_down"] for r in out if r["up_minus_down"] != ""]
    if d:
        print(f"昇温と降温の Tm の差: 平均 {np.mean(d):+.2f} C ({HYSTERESIS} C 以内が目安)" + ("。平衡になっていません。温度をもっとゆっくり変えて測り直してください" if abs(np.mean(d)) > HYSTERESIS else ""))
    g = group(out, lambda r: (r["name"], r["buffer"]), lambda r: r)
    dev = [(r, r["Tm"] - float(np.median([x["Tm"] for x in v]))) for v in g.values() for r in v]
    far = [(r, x) for r, x in dev if abs(x) > 1.0]
    sd = lambda skip: [np.var(t, ddof=1) for t in ([r["Tm"] for r in v if r not in skip] for v in g.values()) if len(t) > 1]
    if sd([]):
        print(f"くり返しの標準偏差 {math.sqrt(np.mean(sd([]))):.2f} C (0.5 C 以下が目安)")
    if far:
        rest = sd([r for r, _ in far])
        print("同じ鋳型・緩衝液の中央値から 1 C 以上離れたウェル: " + "、".join(f"{r['well']} {r['name']} {r['buffer']} ({x:+.1f} C)" for r, x in far)
              + (f"\n  これらを除いた標準偏差 {math.sqrt(np.mean(rest)):.2f} C。気泡や分注の誤りがないか確かめてください (melt は中央値を使うので、残しておいても影響は小さい)" if rest else ""))


# ---------------------------------------------------------------------- 融解
def group(rows, key, val):
    out = {}
    for r in rows:
        out.setdefault(key(r), []).append(val(r))
    return out


def load_melt(raw, **kw):
    """Tm の表 -> [Row]。くり返しは中央値にまとめる。kw = 1M 以外の緩衝液の条件"""
    book, use = oligos(), [r for r in raw if number(r["Tm"]) is not None]
    if len(use) < len(raw):
        print(f"Tm のない {len(raw) - len(use)} 行は使いません")
    if not use:
        raise SystemExit("使える行がありません")
    rows = []
    for q in group(use, lambda r: tuple(r.get(k, "") for k in ("name", "primer", "site", "buffer", "plate")), lambda r: r).values():
        x = Row(q[0], book, **kw)
        sd = number(q[0].get("sd")) or SD_WELL
        x.obs, x.sd = float(np.median([number(r["Tm"]) for r in q])), max(0.2, sd / math.sqrt(len(q)))
        rows.append(x)
    return rows


def linearize(rows, model, IX, inter):
    """今のパラメータと相互作用の値での予測値と、それぞれに対する微分"""
    pred, A = np.zeros(len(rows)), np.zeros((len(rows), len(IX)))
    slope = np.zeros(len(rows))
    for q, r in enumerate(rows):
        a = Assay(r.primer, r.site, model, r.cond, melt=True, inter=inter)
        pred[q] = t = a.tm()
        slope[q] = a.slope(t)
        for (n, w), x in a.gradient(t).items():
            j = IX.get(f"{w}|{n}")
            if j is not None:
                A[q, j] = x
        for k, c in a.coupling.expected(t).items():
            A[q, IX["x|" + k]] = -c * slope[q]          # 結合が弱まる (dG が増える) と Tm は下がる
    return pred, A, slope


def noise(rows, slope):
    """測定値の誤差の共分散。文脈によるずれと、色素の近くの欠陥のずれは、同じ鋳型なら緩衝液が違っても共通"""
    name = np.array([r.name for r in rows])
    s = SCATTER * slope * np.sqrt([r.n_def for r in rows])
    d = SD_NEAR * np.array([r.near for r in rows], float)
    return np.where(name[:, None] == name, np.outer(s, s) + np.outer(d, d), 0.0) + np.diag([r.sd ** 2 for r in rows])


def updated_model(raw, IX, theta):
    p = {**raw, "theta": {k: list(v) for k, v in raw["theta"].items()}}
    for f, v in p["theta"].items():
        for q, w in enumerate("gh"):
            if f"{w}|{f}" in IX:                        # dH を当てはめていない特徴量もある
                v[q] = float(theta[IX[f"{w}|{f}"]])
    return Model(p)


def fit_melt(rows, model, IX, C):
    """線形化をくり返すベイズ更新 -> 結果の辞書"""
    raw = model.raw
    th0 = np.zeros(len(IX))
    for k, q in IX.items():
        if k[:2] != "x|":
            th0[q] = raw["theta"][k[2:]]["gh".index(k[0])]
    obs = np.array([r.obs for r in rows])
    dye, plates = sorted({(r.primer, r.buffer) for r in rows}), sorted({r.plate for r in rows})
    O = np.array([[SD_DYE * (p == (r.primer, r.buffer)) for p in dye] + [SD_PLATE * (p == r.plate) for p in plates] for r in rows])     # ずれ = O x 標準正規
    th, first = th0.copy(), None
    for _ in range(5):
        pred, A, slope = linearize(rows, updated_model(raw, IX, th), IX, {k: th[IX["x|" + k]] for k in EXTRA})
        N = noise(rows, slope)
        y = obs - (pred + A @ (th0 - th))
        K = A @ C @ A.T + O @ O.T + N
        Ki = np.linalg.inv(K)
        if first is None:
            first = pred, A, N
        new = th0 + C @ A.T @ (Ki @ y)
        move, th = np.abs(A @ (new - th)).max(), new
        if move < 0.05:                                 # 予測の Tm の変化 (C) が、測定誤差よりずっと小さくなれば十分
            break
    off = O.T @ (Ki @ y) * ([SD_DYE] * len(dye) + [SD_PLATE] * len(plates))
    G = C @ A.T @ Ki
    # 鋳型を1本ずつ外したときの予測誤差
    loo, names = np.zeros(len(rows)), np.array([r.name for r in rows])
    v = Ki @ y
    for n in set(names):
        b = np.nonzero(names == n)[0]
        loo[b] = np.linalg.solve(Ki[np.ix_(b, b)], v[b])
    # 更新前の予測 (プレートのずれだけを合わせたもの)
    p0, N0 = first[0], first[2]
    W = np.linalg.inv(N0 + first[1] @ C @ first[1].T)
    o0 = np.linalg.solve(O.T @ W @ O + np.eye(O.shape[1]), O.T @ W @ (obs - p0))
    name = {v: k for k, v in PRIMERS.items()}
    label = [f"{name.get(p, p)}/{b}" for p, b in dye] + [f"プレート {p}" for p in plates]
    return dict(theta=th, th0=th0, C=C - G @ A @ C, G=G, A=A, N=N, O=O, offset=dict(zip(label, off)), loo=loo, before=obs - p0 - O @ o0, pred=pred, y=y)


def updated_params(model, IX, res):
    """更新後のパラメータを params.json の形にしたもの"""
    m = updated_model(model.raw, IX, res["theta"])
    sd = np.sqrt(np.maximum(np.diag(res["C"]), 0.0))
    p = {**m.raw, "updated_with": f"{len(res['y'])} 点の融解データ"}
    s1 = lambda k, old: float(sd[IX[k]]) if k in IX else old
    for f, v in p["theta"].items():
        p["theta"][f] = [round(v[0], 4), round(v[1], 3), round(s1("g|" + f, v[2]), 4), round(s1("h|" + f, v[3]), 3)]
    seen = [k for k in EXTRA if np.any(res["A"][:, IX["x|" + k]])]              # 相互作用の項はプログラム本体がそのまま使う
    p["interaction"] = {k: [round(float(res["theta"][IX["x|" + k]]), 3), round(float(sd[IX["x|" + k]]), 3)] for k in seen}
    return p


def save(out, model, IX, res):
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "params.json"), "w", encoding="utf8") as f:
        json.dump(updated_params(model, IX, res), f, ensure_ascii=False, indent=0)
    # 不確かさの標本も同じ規則で更新する: d' = d + G (e - A d)、e は測定誤差と、色素やプレートのずれ
    z = np.load(os.path.join(DATA, "posterior.npz"))
    rng = np.random.default_rng(3)
    names = [str(x) for x in z["names"]]
    D = np.zeros((len(z["delta"]), len(IX)))
    D[:, [IX[k] for k in names]] = z["delta"]
    D[:, [IX["x|" + k] for k in EXTRA]] = rng.standard_normal((len(D), len(EXTRA))) * list(EXTRA.values())
    e = rng.standard_normal((len(D), len(res["y"]))) @ np.linalg.cholesky(res["N"]).T + rng.standard_normal((len(D), res["O"].shape[1])) @ res["O"].T
    D = D + (e - D @ res["A"].T) @ res["G"].T
    np.savez_compressed(os.path.join(out, "posterior.npz"), names=np.array(names), delta=D[:, [IX[k] for k in names]].astype(np.float32))
    use = [k for k in IX if k[:2] != "x|"]
    j = [IX[k] for k in use]
    np.savez_compressed(os.path.join(out, "posterior_cov.npz"), names=np.array(use), mean=res["theta"][j], cov=res["C"][np.ix_(j, j)].astype(np.float32))


rms = lambda x: float(np.sqrt(np.mean(np.square(x)))) if len(x) else math.nan


def cmd_melt(a):
    kw, text = options(a)
    rows = load_melt(known(read_all(a.INPUT, ("buffer", "Tm")), oligos()), **kw)
    IX, C = load_cov()
    model = default_model()
    res = fit_melt(rows, model, IX, C)
    far = "5'端の近くに欠陥 (判定に使わない)"
    K = np.array([far if r.near else r.kind for r in rows])
    print(f"{len(rows)} 点 ({len({r.name for r in rows})} 本の鋳型)" + (f"。1M 以外の緩衝液の条件:{text}" if text else ""))
    print("\nTm の予測誤差 (C)。更新前 = 今のパラメータで、色素などによるずれだけを合わせたもの、更新後 = その鋳型を除いて更新したときの予測")
    print(f"  {'分類':28s}  点数  更新前: 偏り  RMSE   更新後: 偏り  RMSE")
    for k in sorted(set(K), key=lambda k: (k == far, list(K).index(k))):
        b, l = res["before"][K == k], res["loo"][K == k]
        print(f"  {k:28s} {len(b):4d}      {b.mean():+6.2f} {rms(b):6.2f}          {l.mean():+6.2f} {rms(l):6.2f}")
    if far in K:
        print(f"  プライマーの5'端から {NEAR} 塩基以内に欠陥のある鋳型 ({'、'.join(dict.fromkeys(r.name for r in rows if r.near))}) は、色素と消光基の影響で Tm が数 C ずれうるので、"
              f"誤差を {SD_NEAR} C 広げて使い、判定からは除きます。qPCR の結果で見てください")
    print("\n色素などによるずれ (実測 - 予測、C): " + "、".join(f"{k} {o:+.1f}" for k, o in res["offset"].items()))
    print("\n足し算では表せない効果 (55 C の dG、kcal/mol)。* は 2 標準誤差を超えるもの")
    for k, prior in EXTRA.items():
        j = IX["x|" + k]
        if np.any(res["A"][:, j]):
            m, s = res["theta"][j], math.sqrt(max(res["C"][j, j], 0.0))
            print(f"  {k:10s} {m:+5.2f} ± {s:4.2f} (測る前の幅 {prior:4.2f}){'  *' if abs(m) > 2 * s else ''}")
    q = np.array([r.n_def > 0 and not r.near for r in rows])
    n, e0, e1 = len({r.name for r in rows if r.n_def and not r.near}), rms(res["before"][q]), rms(res["loo"][q])
    if n:
        print(f"\n欠陥のある鋳型 {n} 本の予測誤差 (二乗平均平方根): 更新前 {e0:.2f} C、更新後 {e1:.2f} C")
    if n < MIN_DEF:
        text = f"判定できる欠陥のある鋳型が {n} 本しかないので、判定しません ({MIN_DEF} 本以上で判定)"
    elif e1 <= GOOD:
        text = f"更新後の誤差が目安の {GOOD} C 以内です。更新したパラメータを使って、ここで終了して構いません"
    else:
        text = f"更新後の誤差が目安の {GOOD} C を超えています。{WHY_MAIN}。測るなら、* の付いた効果か、偏りの大きい分類の鋳型を優先します"
    print("判定: " + text)
    if MIN_DEF <= n < 20:
        print(ROUGH.format(n))
    if a.output:
        save(a.output, model, IX, res)
        print(f"更新したパラメータを {a.output} に書きました。使うときは: python -m primerta tm ... --params {a.output}")


# ---------------------------------------------------------------------- qPCR
def efficiency(raw, book):
    """完全に合う鋳型の希釈系列 (名前_1/10 など) から求めた増幅効率 (1 = 毎回2倍)。遅れの出ない低い温度の行だけを使う。
    希釈系列がなければ None、あっても求められなければ inf"""
    x, y, g = [], [], []
    for r in raw:
        n, _, d = r["name"].partition("_1/")
        if n in book and book[n]["tube"] == "1" and number(r["Cq"]):
            x.append(-math.log10(float(d)) if d else 0.0), y.append(number(r["Cq"])), g.append((r.get("plate"), float(r["Ta"])))
    if len(set(x)) < 2:
        return None
    both = [u for u in set(g) if len({x[i] for i in range(len(x)) if g[i] == u}) > 1]      # 2段階以上の濃度がそろっている、プレートと温度
    if not both:
        return math.inf
    low = np.median([t for _, t in both])
    q = [i for i in range(len(x)) if g[i] in both and g[i][1] <= low]
    x, y, k = np.array(x)[q], np.array(y)[q], [g[i] for i in q]
    for u in set(k):                                    # プレートと温度ごとの平均を引いて、傾きだけを求める
        m = np.array([v == u for v in k])
        x[m], y[m] = x[m] - x[m].mean(), y[m] - y[m].mean()
    k = float(x @ y / (x @ x))                           # 濃度が10倍になったときの Cq の変化 (正しければ -3.1 〜 -3.7)
    return 10 ** (-1.0 / k) - 1.0 if k < -0.5 else math.inf        # 薄めても Cq が遅れない = 希釈の誤り


def copy_shift(raw, book):
    """鋳型の量の違いによる Cq のずれ {名前: サイクル数}。名前_tail の行の、同じプレートの完全な鋳型との差"""
    perfect = {o["primer"]: n for n, o in book.items() if o["tube"] == "1"}
    tail = [r for r in raw if r["name"].endswith("_tail") and number(r["Cq"])]
    g = {k: float(np.mean(v)) for k, v in group(tail, lambda r: (r["name"][:-5], r.get("plate")), lambda r: number(r["Cq"])).items()}
    d = [(n, x - g[perfect[book[n]["primer"]], p]) for (n, p), x in g.items() if n in book and (perfect[book[n]["primer"]], p) in g]
    return {n: float(np.mean(v)) for n, v in group(d, lambda x: x[0], lambda x: x[1]).items()}


def fit_qpcr(raw, model, cond, cycles=40.0, boot=20, proof=False):
    """温度勾配 qPCR の Cq から試薬の定数 G50 を求める -> 結果の辞書。proof: 酵素に校正活性があるか"""
    from scipy.optimize import least_squares
    book = oligos()
    eff, shift = efficiency(raw, book), copy_shift(raw, book)
    # 1サイクルで何回倍加するか。遅れは「2倍に増える回数」にそろえる。範囲外の効率は、希釈の誤りとみなして使わない
    per = 1.0 if eff is None else math.log2(1.0 + (eff if EFF[0] < eff < EFF[1] else 0.95))
    raw = [r for r in raw if r["name"] in book]
    lost = [r for r in raw if book[r["name"]]["tube"] == "1" and not number(r["Cq"])]      # 完全な鋳型が増えないのは失敗なので、基準に入れない
    cq = lambda r: (number(r["Cq"]) - shift.get(r["name"], 0.0)) if number(r["Cq"]) else cycles
    g = group([r for r in raw if r not in lost], lambda r: (r["name"], float(r["Ta"]), r.get("plate") or "1"), cq)
    ref = {(book[n]["primer"], t, p): float(np.mean(v)) for (n, t, p), v in g.items() if book[n]["tube"] == "1"}
    # 完全な鋳型自身が遅れ始める温度では、2サイクル目以降の増え方も鈍る。Cq の差が最初の写し取りの差を表さないので使わない
    cool = {k: float(np.median([ref[(k[0], t, k[1])] for t in sorted(v)[:3]])) for k, v in group(ref, lambda k: (k[0], k[2]), lambda k: k[1]).items()}
    hot = sorted({(p, t) for (n, t, p), v in ref.items() if v > cool[n, p] + 2.0})
    names, kinds, Ta, obs, now, base, cache = [], [], [], [], [], [], {}
    inter = {k: v[0] for k, v in model.raw.get("interaction", {}).items()}

    def terms(primer, site, t):
        k = primer, site
        if k not in cache:
            cache[k] = Assay(PRIMERS[primer], site, model, cond, inter=inter, proofreading=proof)
        return cache[k].terms(t)

    for (n, t, p), v in g.items():
        o = book[n]
        if o["tube"] == "1" or (o["primer"], t, p) not in ref or (p, t) in hot:
            continue
        d, e = terms(o["primer"], o["site_aligned_same_sense"].replace("-", ""), t)
        names.append(n), kinds.append(o["category"]), Ta.append(t), obs.append((float(np.mean(v)) - ref[o["primer"], t, p]) * per)
        now.append((d, e)), base.append(terms(o["primer"], PRIMERS[o["primer"]], t))
    if not names:
        raise SystemExit("完全に合う鋳型と同じ plate・同じ温度の測定がありません")
    names, Ta, obs = np.array(names), np.array(Ta), np.minimum(obs, CQ_MAX)
    loss = lambda z, G: np.array([priming_loss(d, t, cond.conc_eff, G) + e for (d, e), t in zip(z, Ta)])
    pred = lambda G: np.minimum(loss(now, G) - loss(base, G), CQ_MAX)
    G0 = RULES["priming"]["G50_proofreading" if proof else "G50"]
    fit = lambda q: float(least_squares(lambda G: (pred(G[0]) - obs)[q], [G0], loss="soft_l1", f_scale=1.5, diff_step=0.02).x[0])
    rng, u = np.random.default_rng(0), np.unique(names)
    B = [fit(np.concatenate([np.nonzero(names == n)[0] for n in rng.choice(u, len(u))])) for _ in range(boot)] if len(u) >= 3 else []
    G = fit(np.arange(len(names)))
    return dict(G50=G, start=G0, eff=eff, shift=shift, lost=lost, hot=hot, se=float(np.std(B)) if B else math.nan, names=names, kinds=kinds, Ta=Ta, obs=obs, pred=pred(G), pred0=pred(G0))


def cmd_qpcr(a):
    kw, text = options(a)
    cond = buffer(a.buffer, **kw)
    model = Model(path=os.path.join(a.params, "params.json")) if a.params else default_model()
    book = oligos()
    raw = known(read_all(a.INPUT, ("name", "Ta", "Cq")), book)
    use = [x for x in raw if number(x["Ta"]) is not None]
    if len(use) < len(raw):
        print(f"注意: Ta のない {len(raw) - len(use)} 行は使いません")
    r = fit_qpcr(use, model, cond, a.cycles, proof=proofreading(a.buffer))
    names, obs, pred = r["names"], r["obs"], r["pred"]
    n = len(np.unique(names))
    if r["lost"]:
        print("注意: 完全に合う鋳型が増えなかった次のウェルは使いません (温度が高すぎるか、分注の失敗): "
              + "、".join(f"{x['name']} ({x['Ta']} C、{x['plate']})" for x in r["lost"]))
    if r["hot"]:
        print("完全に合う鋳型自身が2サイクル以上遅れた温度は、差が正しく出ないので使いません: " + "、".join(f"{t:g} C ({p})" for p, t in r["hot"]))
    print(f"{len(names)} 点 (欠陥のある鋳型 {n} 本)、{a.buffer}{text}")
    if r["eff"] is not None:
        good = EFF[0] < r["eff"] < EFF[1]
        print((f"増幅効率 {100 * r['eff']:.0f} %" if r["eff"] < 10 else "増幅効率を求められません") + ("" if good else "  ※ふつうの範囲 (90〜105 %) にないので、95 % とみなして計算しました。T01_1/10 と T01_1/100 の希釈を確かめてください"))
    if r["shift"]:
        print("鋳型の量の違いを補正しました (完全に合う鋳型との差、サイクル): " + "、".join(f"{k} {x:+.1f}" for k, x in r["shift"].items() if book[k]["tube"] != "1"))
    print(f"試薬の定数 G50 = {r['G50']:.2f}" + (f" ± {r['se']:.2f}" if n >= 3 else "") + f" kcal/mol (既定値 {r['start']})"
          + ("。± は鋳型によるばらつきだけで、エネルギーのパラメータの誤差は含みません" if n >= 3 else "。鋳型が3本に満たないので、誤差は求められません"))
    late = lambda x: (np.maximum(x, obs) > 0.3) & (np.minimum(x, obs) < CQ_MAX - 0.01)          # 差が出ない所と上限を超えた所は、誤差の計算から除く
    mae = lambda x: float(np.mean(np.abs(x - obs)[late(x)])) if late(x).any() else math.nan
    e, m = mae(pred), len(np.unique(names[late(pred)]))
    print(f"遅れの予測誤差 (平均絶対値、サイクル): 既定値 {mae(r['pred0']):.1f} → 較正後 {e:.1f}")
    print("\n鋳型ごとの遅れ (温度:実測/予測、サイクル)。先頭の数字は予測 - 実測の平均。3'末端側の欠陥だけがずれるときは、伸長の損の表 (pcr_rules.json) がこの酵素に合っていない")
    for x in dict.fromkeys(names):
        q = sorted(np.nonzero(names == x)[0], key=lambda i: r["Ta"][i])
        print(f"  {x}  {r['kinds'][q[0]]:28s} {np.mean((pred - obs)[q]):+5.1f}   " + " ".join(f"{r['Ta'][i]:.0f}C:{obs[i]:.1f}/{pred[i]:.1f}" for i in q))
    if m < MIN_DEF:
        print(f"\n判定: 遅れを測れた鋳型が {m} 本しかないので、判定しません ({MIN_DEF} 本以上で判定)")
    elif e <= GOOD_CQ:
        print(f"\n判定: 較正後の誤差が目安の {GOOD_CQ:g} サイクル以内です。アニーリング温度を決めるのが目的なら、下の --g50 を使って、ここで終了して構いません")
    else:
        print(f"\n判定: 較正後の誤差が目安の {GOOD_CQ:g} サイクルを超えています。Cq がそれぞれの well の値になっているか、Ta の列が装置の示す温度になっているか、鋳型の量がそろっているかを確かめ、それでも合わなければ蛍光融解も行ってください。その先は、{WHY_MAIN}")
    if MIN_DEF <= m < 20:
        print(ROUGH.format(m))
    print(f"\n使うときは (試薬と条件も同じものを指定します): python -m primerta tm ... --buffer {a.buffer}{text}" + (f" --params {a.params}" if a.params else "") + f" --g50 {r['G50']:.2f}")


# ---------------------------------------------------------------------- 模擬データ
def truth(seed):
    """「本当の値」を、今のパラメータの不確かさの範囲で1組作る -> (モデル, EXTRA の値, 乱数)"""
    rng = np.random.default_rng(seed)
    z = np.load(os.path.join(DATA, "posterior.npz"))
    m = default_model()
    d = dict(zip([str(n) for n in z["names"]], z["delta"][seed % len(z["delta"])]))
    raw = {**m.raw, "theta": {f: [v[0] + float(d.get("g|" + f, 0.0)), v[1] + float(d.get("h|" + f, 0.0))] + v[2:] for f, v in m.raw["theta"].items()}}
    return Model(raw), {k: rng.normal(0, s) for k, s in EXTRA.items()}, rng


def simulated(names, seed, buf):
    """融解の模擬データ (1M と試薬 buf で各3ウェル) と、欠陥ごとの本当のずれ"""
    book, buffers = oligos(), ("1M", buf)
    model, ex, rng = truth(seed)
    off = {(p, b): rng.normal(0, 2.0) for p in PRIMERS.values() for b in buffers}       # 色素によるずれ
    rows, dev = [], {}
    for n in names:
        r = Row({"name": n}, book)
        dev[n], near = rng.normal(0, SCATTER) * math.sqrt(r.n_def), rng.normal(0, SD_NEAR) * r.near
        for b in buffers:
            t = Assay(r.primer, r.site, model, buffer(b, CONC), melt=True, inter=ex).tm(dev[n]) + off[r.primer, b] + near
            rows += [{"name": n, "buffer": b, "Tm": round(t + rng.normal(0, SD_WELL), 2), "plate": "1"} for _ in range(3)]
    return rows, dev, model, ex, rng


def layout(step, kind="qpcr"):
    """plates/ にある配置 (kind = qpcr か melt) のうち、step までの分"""
    f = [x for k in range(1, step + 1) for x in sorted(glob.glob(os.path.join(HERE, "plates", f"step{k}_{kind}_*.csv")))]
    v = [r for x in f for r in read(x)]
    if not {n for n, r in oligos().items() if int(r["step"]) <= step} <= {r["name"] for r in v}:
        raise SystemExit("plates/ に oligos.csv と合う配置表がありません。先に python experiments/make_plates.py を実行してください")
    return v


def plate_buffer():
    """plates/ の配置が想定している PCR 試薬 (make_plates.py の --buffer)"""
    return next(r["buffer"] for r in layout(1, "melt") if r["buffer"] != "1M")


def simulated_qpcr(wells, dev, model, ex, rng, G50, buf):
    """qPCR の配置表に、試薬 buf での模擬の Cq を書き込む。鋳型の量は、鋳型ごとに 0.5 サイクルほどばらつくとする"""
    book, cond, proof, copy, cache, out = oligos(), buffer(buf), proofreading(buf), {}, {}, []
    slow = lambda x: 18.0 * (math.log(2.0) / math.log1p(2.0 ** (-x / 2)) - 1.0)         # 産物へのプライマーの付きにくさによる遅れ (18 サイクル分)

    def loss(primer, site, t, extra):
        if (primer, site) not in cache:
            cache[primer, site] = Assay(primer, site, model, cond, inter=ex, proofreading=proof)
        return cache[primer, site].loss(t, G50, extra)

    for w in wells:
        n, _, d = re.sub("_tail$", "", w["name"]).partition("_1/")
        y = math.inf
        if n in book:
            r, t = Row({"name": n}, book), float(w["Ta"])
            y = 17.0 + copy.setdefault(n, rng.normal(0, 0.5)) + rng.normal(0, 0.2) + (math.log(float(d)) / math.log(1.96) if d else 0.0)
            if not w["name"].endswith("_tail"):
                b = loss(r.primer, r.primer, t, 0.0)
                y += 1.0 + slow(b) + min(loss(r.primer, r.site, t, dev[n]), b + 10.0)       # 完全な鋳型が 0.1 % 混ざっているとする
        out.append({**w, "Cq": round(y, 2) if y < 40 else "Undetermined"})
    return out


def cmd_simulate(a):
    os.makedirs(a.OUT, exist_ok=True)
    names, buf = [n for n, r in oligos().items() if int(r["step"]) <= a.step], plate_buffer()
    rows, dev, model, ex, rng = simulated(names, a.seed, buf)
    write(os.path.join(a.OUT, "melt.csv"), rows)
    if a.step == 1:                                     # 融解曲線の見本 (横長の表。降温のあとに昇温)
        up, tm = np.arange(20.0, 95.1, 0.5), {(r["name"], r["buffer"]): r["Tm"] for r in rows}
        T = np.concatenate([up[::-1], up])
        table = [{"Temperature": t} for t in T]
        for w in layout(1, "melt"):
            dye = 1000 * (1 - 0.004 * (T - 20))         # 色素の蛍光は温度とともに下がる
            f = bound_fraction(T, tm[w["name"], w["buffer"]] + rng.normal(0, 0.15), -130.0) if w["quencher"] == "あり" else 0.0
            for r, v in zip(table, dye * (1 - 0.85 * f) + rng.normal(0, 4.0, len(T))):
                r[w["well"]] = round(float(v), 1)
        write(os.path.join(a.OUT, "curves.csv"), table)
    G50 = default_g50(buf) + rng.normal(0, SD_G50)
    write(os.path.join(a.OUT, "qpcr.csv"), simulated_qpcr(layout(a.step), dev, model, ex, rng, G50, buf))
    print(f"{a.OUT} に melt.csv、qpcr.csv{'、curves.csv' if a.step == 1 else ''} を書きました (鋳型 {len(names)} 本、試薬 {buf} の模擬データ。本当の G50 は {G50:.2f})。数値は架空のものです")


def main(argv=None):
    for f in (sys.stdout, sys.stderr):
        if hasattr(f, "reconfigure"):
            f.reconfigure(errors="replace", **({} if os.name == "nt" else {"encoding": "utf-8"}))     # Windows で UTF-8 にすると、PowerShell で文字化けする (primerta/cli.py と同じ)
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("curves", help="融解曲線の生データから Tm を求める")
    p.add_argument("RAW")
    p.add_argument("PLATE")
    p.add_argument("-o", "--output", metavar="MELT.csv", required=True)
    p.set_defaults(f=cmd_curves)
    p = sub.add_parser("melt", help="蛍光融解の Tm でパラメータを更新する")
    p.add_argument("INPUT", nargs="+")
    p.add_argument("-o", "--output", metavar="DIR")
    g = p.add_argument_group("1M 以外の緩衝液の条件 (指定しない項目は試薬の既定値。--primer は鋳型の濃度 - 標識プライマーの濃度の半分で、既定 0.25)")
    add_options(g)
    p.set_defaults(f=cmd_melt)
    p = sub.add_parser("qpcr", help="温度勾配 qPCR から試薬の定数 G50 を求める")
    p.add_argument("INPUT", nargs="+")
    p.add_argument("--buffer", default="takara_taq", metavar="ID", help="PCR 試薬 (一覧は python -m primerta buffers)")
    p.add_argument("--params", metavar="DIR", help="melt で更新したパラメータ")
    p.add_argument("--cycles", type=float, default=40.0, help="増えなかったウェルの Cq として使う値")
    add_options(p.add_argument_group("実際の反応条件 (指定しない項目は --buffer の値)"))
    p.set_defaults(f=cmd_qpcr)
    p = sub.add_parser("simulate", help="模擬データを作る")
    p.add_argument("OUT", metavar="DIR")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--step", type=int, default=1, help="oligos.csv の step がこの値以下の鋳型を使う")
    p.set_defaults(f=cmd_simulate)
    a = ap.parse_args(argv)
    try:
        a.f(a)
    except FileNotFoundError as e:
        raise SystemExit(f"ファイルがありません: {e.filename}")
    except ModuleNotFoundError as e:
        raise SystemExit(f"{e.name} が入っていません。次の行で入れてください: python -m pip install {e.name}")


if __name__ == "__main__":
    main()
