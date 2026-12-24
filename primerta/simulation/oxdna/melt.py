#!/usr/bin/env python
"""oxDNA2 (粗視化モデル) で二重鎖の Tm を直接計算する。

VMMC + アンブレラサンプリング (窓分割 + 窓どうしの配置交換)。
  順序変数 s:  0..4 = 解離状態を鎖間距離で5段に分けたもの、4+n = 正しい塩基対が n 個できた状態
1つの箱に2本の鎖だけを入れて自由エネルギー F(s) を求め、結合/解離の比 Phi(T) を
会合定数 K(T) = Phi*V に直す。任意の鎖濃度での Tm は K(Tm)*C_eff = 1 から求める
(等量なら C_eff = CT/4、プライマー大過剰なら [P])。

  python melt.py run SPEC.json DIR --windows 8 --hours 3
  python melt.py extend DIR --hours 2        続きから計算する (重みは変えない)
  python melt.py reweight DIR --hours 2      重みを前の計算の結果に合わせ直し、本計算をやり直す (延長しても窓の中を行き来しないとき)
  python melt.py merge DIR DIR2              独立な計算を足す。DIR2 は、DIR を写し、--seed0 を変えて extend したもの
  python melt.py analyze DIR

計算の温度 T は、予想される Tm の近く (差 10 °C 以内) にする。離れていると Tm は外挿になり、数 °C ずれる
(半分だけほどけた状態の dH で外挿してしまうため)。result.json の converged と reasons を必ず確認する。

SPEC.json: {"name", "primer": 5'->3', "bottom": 3'->5', "pairs": [[i,k],...] or null, "T": 72, "salt": 1.0}
pairs が null なら、同じ長さの2本を端から対合させ、Watson-Crick 対だけを数える。

注意: oxDNA のミスマッチは「水素結合しない塩基対」で、塩基の種類の違い (G・T と C・C など) は
      隣との重なりの強さを通してしか入らない。ミスマッチの種類ごとの値を出す用途には使えない。
"""
import argparse
import json
import math
import os
import random
import re
import shutil
import subprocess
import sys
import time

import numpy as np

COMP = {"A": "T", "T": "A", "G": "C", "C": "G"}
UNIT_NM = 0.8518                     # oxDNA の長さの単位
NAV = 6.02214e23
R = 1.987204e-3                      # kcal/mol/K
RISE = 0.3897628551303122
DBINS = (1.5, 3.0, 5.0, 8.0)         # 解離状態の鎖間距離 (最近接の正しい対、塩基間) の区切り
ND = len(DBINS)                      # s = ND + n
DT = [x for x in range(-10, 11) if x]
OX = os.environ.get("OXDNA_HOME", os.path.expanduser("~/primer_tm/src/oxDNA"))
BIN = os.environ.get("OXDNA_BIN", os.path.expanduser("~/primer_tm/bin/oxDNA_cpu"))


# ---------------------------------------------------------------- 入力の作成
def strand(n, start, sign, phase):
    """理想らせんの1本鎖。oxDNA の並び (3'->5') で n 個。"""
    out = []
    for j in range(n):
        th = phase + sign * math.radians(35.9) * j
        a1 = np.array([math.cos(th), math.sin(th), 0.0])
        r = np.array(start, float) + np.array([0, 0, sign * RISE * j]) - 0.6 * a1
        out.append((r, a1, np.array([0, 0, float(sign)])))
    return out


def write_conf(path, nts, box):
    with open(path, "w") as f:
        f.write(f"t = 0\nb = {box} {box} {box}\nE = 0 0 0\n")
        for r, a1, a3 in nts:
            f.write(" ".join(f"{x:.6f}" for x in (*r, *a1, *a3)) + " 0 0 0 0 0 0\n")


def setup(spec, d):
    os.makedirs(d, exist_ok=True)
    P, B = spec["primer"], spec["bottom"]
    n, m = len(P), len(B)
    pairs = spec.get("pairs") or [[i, i] for i in range(min(n, m)) if COMP[P[i]] == B[i]]
    for i, k in pairs:
        assert COMP[P[i]] == B[k], (i, k, P[i], B[k])
    box = spec.get("box", 20.0)
    # トポロジー: 各鎖を 3'->5' に並べる。プライマーは逆順、下の鎖はそのまま
    with open(f"{d}/sys.top", "w") as f:
        f.write(f"{n + m} 2\n")
        for sid, s, off in ((1, P[::-1], 0), (2, B, n)):
            for j, c in enumerate(s):
                f.write(f"{sid} {c} {off + j - 1 if j else -1} {off + j + 1 if j < len(s) - 1 else -1}\n")
    write_conf(f"{d}/free.dat", strand(n, (0, 0, 0), 1, 0.0) + strand(m, (4.0, 0, (m - 1) * RISE), -1, math.pi), box)
    idx = [(n - 1 - i, n + k) for i, k in pairs]
    plist = "".join(f"pair{q} = {a}, {b}\n" for q, (a, b) in enumerate(idx, 1))
    open(f"{d}/op.txt", "w").write(
        "{\norder_parameter = bond\nname = native\n" + plist + "}\n"
        "{\norder_parameter = mindistance\nname = dist\n" + plist +
        "interfaces = " + ", ".join(map(str, DBINS)) + "\n}\n")
    open(f"{d}/pull.txt", "w").write("".join(
        "{\ntype = mutual_trap\nparticle = %d\nref_particle = %d\nstiff = 0.8\nr0 = 1.2\nPBC = 1\n}\n" % x
        for a, b in idx for x in ((a, b), (b, a))))
    spec = dict(spec, pairs=[list(map(int, p)) for p in pairs], box=box, N=len(pairs))
    json.dump(spec, open(f"{d}/spec.json", "w"), indent=1)
    return spec


COMMON = """T = {T}C
verlet_skin = {skin}
interaction_type = DNA2
salt_concentration = {salt}
use_average_seq = 0
seq_dep_file = {ox}/oxDNA2_sequence_dependent_parameters.txt
topology = {d}/sys.top
conf_file = {conf}
trajectory_file = {o}/traj.dat
lastconf_file = {o}/last_conf.dat
energy_file = {o}/energy.dat
log_file = {o}/log.txt
restart_step_counter = 1
refresh_vel = 1
no_stdout_energy = 1
time_scale = linear
seed = {seed}
steps = {steps:d}
print_conf_interval = {pc:d}
print_energy_every = {pe:d}
"""


def ox(o, text):
    os.makedirs(o, exist_ok=True)
    open(f"{o}/input", "w").write(text)
    return subprocess.Popen([BIN, "input"], cwd=o, stdout=open(f"{o}/out.txt", "w"), stderr=subprocess.STDOUT)


def make_bound(d, spec):
    """引力をかけた短い MD で、正しい塩基対をすべて作った出発構造を作る。"""
    o = f"{d}/pull"
    c = dict(T=40, skin=0.3, salt=spec.get("salt", 1.0), ox=OX, d=d, conf=f"{d}/free.dat", o=o, seed=1,
             steps=1500000, pc=1500000, pe=100000)
    p = ox(o, "backend = CPU\nsim_type = MD\ndt = 0.003\nthermostat = brownian\nnewtonian_steps = 53\ndiff_coeff = 2.5\n"
              f"external_forces = 1\nexternal_forces_file = {d}/pull.txt\nmax_backbone_force = 10\n" + COMMON.format(**c))
    if p.wait():
        raise SystemExit(f"pull failed: {o}/out.txt")
    return f"{o}/last_conf.dat"


def vmmc(d, sub, spec, steps, seed, lw, conf):
    """重み exp(lw[s]) で VMMC を走らせる。lw = -inf は立ち入り禁止。"""
    o = f"{d}/{sub}"
    os.makedirs(o, exist_ok=True)
    N = spec["N"]
    w = np.exp(np.asarray(lw) - np.max(lw[np.isfinite(lw)]))
    with open(f"{o}/w.txt", "w") as f:
        for b in range(ND + 1):
            for n in range(N + 1):
                f.write(f"{n} {b} {w[ND + n] if n else w[ND - b]:.10g}\n")
    T = spec["T"]
    pe = max(200, int(steps) // 1000)
    steps = max(1, int(steps) // pe) * pe        # energy.dat の最後の行が last_conf.dat と同じ瞬間になるように
    c = dict(T=T, skin=1.0, salt=spec.get("salt", 1.0), ox=OX, d=d, conf=conf, o=o, seed=seed,
             steps=steps, pc=steps, pe=pe)
    return ox(o, "backend = CPU\nsim_type = VMMC\nensemble = NVT\nsmall_system = 1\n"
                 "delta_translation = 0.22\ndelta_rotation = 0.22\numbrella_sampling = 1\n"
                 f"op_file = {d}/op.txt\nweights_file = {o}/w.txt\nlast_hist_file = {o}/last_hist.dat\n"
                 f"traj_hist_file = {o}/traj_hist.dat\n"
                 "extrapolate_hist = " + ", ".join(f"{T + x:g}C" for x in DT) + "\n" + COMMON.format(**c))


def wait_all(ps, names):
    """全部終わるまで待ち、それぞれの所要時間 (秒) を返す。"""
    t0, el = time.time(), [None] * len(ps)
    while None in el:
        for k, p in enumerate(ps):
            if el[k] is None and p.poll() is not None:
                if p.poll():
                    raise SystemExit(f"oxDNA failed: {names[k]}/out.txt")
                el[k] = time.time() - t0
        time.sleep(0.05)
    return el


def read_hist(path, N):
    """-> 配列 [状態 s][biased, unbiased, 外挿温度ごとの unbiased...]"""
    out = np.zeros((ND + N + 1, 2 + len(DT)))
    for l in open(path):
        if l.startswith("#"):
            continue
        x = l.split()
        if len(x) < 4:
            continue
        n, b = int(x[0]), int(x[1])
        s = ND + n if n else ND - b
        out[s] += np.nan_to_num(np.array(x[2:], float), posinf=0.0)
    return out


def last_state(path):
    x = open(path).read().split("\n")
    x = [l for l in x if l.strip()][-1].split()
    n, b = int(float(x[-3])), int(float(x[-2]))
    return ND + n if n else ND - b


def series(path):
    out = []
    for l in open(path):
        x = l.split()
        if len(x) > 4:
            n, b = int(float(x[-3])), int(float(x[-2]))
            out.append(ND + n if n else ND - b)
    return np.array(out, int)


# ---------------------------------------------------------------- 自由エネルギーの結合
def wham(counts, lws, it=100000):
    """counts[r][s], lws[r][s] (対数の重み) から -ln P(s)。重みが 5 kT 以上ずれていると、収束に数千回以上かかる"""
    counts, W = np.asarray(counts, float), np.exp(np.asarray(lws))
    M = counts.sum(1)
    tot = counts.sum(0)
    ok = tot > 0
    p = np.where(ok, 1.0, 0.0)
    lf = np.zeros(len(M))
    for _ in range(it):
        z = (W * p).sum(1)
        new = np.where(ok, tot / np.maximum(1e-300, ((M / z)[:, None] * W).sum(0)), 0)
        new /= new.sum()
        if np.max(abs(np.log(new[ok]) - np.log(np.maximum(p[ok] / p.sum(), 1e-300)))) < 1e-7:
            p = new
            break
        p = new
    with np.errstate(divide="ignore"):
        return -np.log(p)


def windows(N, K):
    """s = 0..ND+N を K 個の重なる窓に分ける (隣どうし2〜3状態を共有)。"""
    S = ND + N
    if K == 1:
        return [(0, S)]
    first = ND + 2                                   # 会合/解離の窓: n = 0..2
    c = np.linspace(first, S, K)
    out = [(0, first)]
    for a, b in zip(c, c[1:]):
        out.append((max(1, int(round(a)) - 2), min(S, int(round(b)))))
    return out


def exchange(conf, st, lws, first, rng, acc):
    """隣の窓と配置を交換する (メトロポリスの規則)。窓の外の配置は渡さない。"""
    for k in range(first, len(conf) - 1, 2):
        x = lws[k][st[k + 1]] + lws[k + 1][st[k]] - lws[k][st[k]] - lws[k + 1][st[k + 1]]
        if np.isfinite(x) and math.log(rng.random() + 1e-300) < x:
            conf[k], conf[k + 1] = conf[k + 1], conf[k]
            st[k], st[k + 1] = st[k + 1], st[k]
            acc[k] += 1


def update_F(F, hist, lw):
    """これまでの巡 (hist[r][k][s]、重み lw[r][k][s]) の後半を合わせて F を推定し直す。

    隣り合う状態の差 d = F[s+1] - F[s] を、2つの状態にいた回数の比から最尤推定する。片側しか訪れなかった巡も
    「この重みでは片側に偏る」という情報として使う。両側を訪れた巡だけを使うと、傷の所の崖 (数 kT) を滑り落ちた
    ときの偏った比がいつまでも残り、窓が崖の片側から出られなくなることがある。1巡で動かすのは 2 kT まで。"""
    r0 = len(hist) // 2
    h, w = np.concatenate(hist[r0:]), np.diff(np.concatenate(lw[r0:]), axis=1)
    n, c1, d0 = h[:, :-1] + h[:, 1:], h[:, 1:].sum(0), np.diff(F)
    lo, hi = d0 - 2.0, d0 + 2.0
    for _ in range(30):                                        # 二分法。d が大きいほど s+1 にいる回数の期待値は減る
        d = (lo + hi) / 2
        many = (n / (1 + np.exp(np.clip(d - w, -500, 500)))).sum(0) > c1
        lo, hi = np.where(many, d, lo), np.where(many, hi, d)
    return np.concatenate([[0], np.cumsum(np.where(n.sum(0) > 0, (lo + hi) / 2, d0))])


def run(spec_file, d, K, hours, adapt_steps, seed0, round_s, adapt_frac):
    t0 = time.time()
    if os.path.isdir(d) and any(re.fullmatch(r"p\d+_\d+", x) for x in os.listdir(d)):
        raise SystemExit(f"{d}: 前の計算が残っています (混ざると Tm がずれます)。別のフォルダーを指定してください")
    spec = setup(json.load(open(spec_file)), d)
    N = spec["N"]
    S = ND + N + 1
    wins = windows(N, K)
    K = len(wins)
    print("N", N, "T", spec["T"], "windows", wins, flush=True)
    bound = make_bound(d, spec)
    # F(s) の初期推定 (kT): 距離の段、1対目の壁、以後 0.6 kT/対 で下がる
    F = np.array([0.0, 0.4, 1.4, 2.4, 3.8] + [8.0 - 0.6 * (n - 1) for n in range(1, N + 1)])
    s_axis = np.arange(S)
    conf, st = [bound] * K, [S - 1] * K
    rng = random.Random(seed0)
    steps = [int(adapt_steps)] * K
    lib = {S - 1: bound}                                       # 状態 -> その状態で終わった配置
    hist, used, acc, it = [], [], np.zeros(K - 1), 0
    while True:                                                # ---- 重みの調整
        lws = []
        for k, (a, b) in enumerate(wins):
            out = np.maximum(a - s_axis, 0) + np.maximum(s_axis - b, 0)
            lws.append(np.where(out > 0, F[np.clip(s_axis, a, b)] - 3.0 * out, F))      # 窓の外は急な坂で窓へ戻す
            if not a <= st[k] <= b:                            # 窓の外にいるなら、窓の中で終わった配置から始める
                c = [s for s in lib if a <= s <= b]
                if c:
                    st[k] = rng.choice(c)
                    conf[k] = lib[st[k]]
        names = [f"{d}/a{it}_{k}" for k in range(K)]
        el = wait_all([vmmc(d, f"a{it}_{k}", spec, steps[k], seed0 + 100 * it + k, lws[k], conf[k]) for k in range(K)], names)
        hist.append(np.array([read_hist(f"{o}/last_hist.dat", N)[:, 0] for o in names]))
        used.append(np.array(lws))
        conf = [f"{o}/last_conf.dat" for o in names]
        st = [last_state(f"{o}/energy.dat") for o in names]
        lib.update(zip(st, conf))
        exchange(conf, st, lws, it % 2, rng, acc)
        F = update_F(F, hist, used)
        steps = [max(2000, int(s * min(4.0, max(0.25, round_s / max(e, 0.01))))) for s, e in zip(steps, el)]
        it += 1
        h = np.sum(hist[-4:], axis=0)
        flat = [h[k][a:b + 1].min() / max(1, h[k][a:b + 1].mean()) for k, (a, b) in enumerate(wins)]
        inside = [a <= s <= b for s, (a, b) in zip(st, wins)]
        if it % 5 == 0 or it < 4:
            print(f"{time.strftime('%H:%M:%S')} adapt {it} inside {sum(inside)}/{K} min/mean {np.round(flat, 2).tolist()} "
                  f"F {np.round(F, 1).tolist()}", flush=True)
        used_t = (time.time() - t0) / (hours * 3600)
        good = min(flat) > 0.25 and all(any(a <= s <= b for s in lib) for a, b in wins)
        if (it >= 12 and good and used_t > adapt_frac / 2) or used_t > adapt_frac:
            break
    for k, (a, b) in enumerate(wins):
        if not a <= st[k] <= b:
            c = [s for s in lib if a <= s <= b]
            if not c:
                raise SystemExit(f"窓 {k} ({a}-{b}) に入る配置が得られませんでした")
            st[k] = rng.choice(c)
            conf[k] = lib[st[k]]
    json.dump({"F": F.tolist(), "wins": wins, "adapt_flat": [round(float(x), 3) for x in flat], "adapt_rounds": it},
              open(f"{d}/weights.json", "w"))
    print(f"{time.strftime('%H:%M:%S')} production  min/mean {np.round(flat, 2).tolist()}  swaps {acc.tolist()}", flush=True)
    produce(d, spec, conf, st, steps, 0, seed0, round_s, t0 + hours * 3600, rng)


def fixed_weights(W):
    """本計算の重み (対数)。窓の外は禁止"""
    lws = np.full((len(W["wins"]), len(W["F"])), -np.inf)
    for k, (a, b) in enumerate(W["wins"]):
        lws[k, a:b + 1] = W["F"][a:b + 1]
    return lws


def produce(d, spec, conf, st, steps, r, seed0, round_s, until, rng):
    """本計算。重みを固定し、1巡ごとに隣の窓と配置を交換する (正しいレプリカ交換)。r 巡目から、時刻 until まで続ける"""
    lws = fixed_weights(json.load(open(f"{d}/weights.json")))
    K = len(lws)
    acc = np.zeros(K - 1)
    while time.time() < until - 0.6 * round_s:
        names = [f"{d}/p{r}_{k}" for k in range(K)]
        el = wait_all([vmmc(d, f"p{r}_{k}", spec, steps[k], seed0 + 100000 + 100 * r + k, lws[k], conf[k]) for k in range(K)], names)
        conf = [f"{o}/last_conf.dat" for o in names]
        st = [last_state(f"{o}/energy.dat") for o in names]
        exchange(conf, st, lws, r % 2, rng, acc)
        steps = [max(2000, int(s * min(2.0, max(0.5, round_s / max(e, 0.01))))) for s, e in zip(steps, el)]
        r += 1
        if r % 20 == 0 or r == 8:
            res = analyze(d)
            json.dump(res, open(f"{d}/result.json", "w"), indent=1)
            print(f"{time.strftime('%H:%M:%S')} round {r} swaps {acc.tolist()} crossings {res['window_crossings']} "
                  f"Tm {res['Tm_CT4_0.25uM']:.2f} +- {res.get('Tm_CT4_0.25uM_se', float('nan')):.2f} halves {res['Tm_halves']} "
                  f"events {res['assoc_dissoc_events']} converged {res['converged']}", flush=True)
    if not r:
        raise SystemExit(f"{d}: 本計算が1巡も終わらないうちに、時間が切れました。--hours を長くしてください")
    json.dump(analyze(d), open(f"{d}/result.json", "w"), indent=1)
    open(f"{d}/DONE", "w").write("ok\n")


def rounds(d, K):
    """本計算の、全部の窓がそろっている巡の数"""
    r = 0
    while all(os.path.exists(f"{d}/p{r}_{k}/last_hist.dat") for k in range(K)):
        r += 1
    return r


def merge(d, other, skip=0.1):
    """同じ重みで独立に計算した other の本計算を、d の本計算の後ろにつなげる。d にもうある巡と、その後の最初の 1 割は除く"""
    W, V, s, t = (json.load(open(f"{x}/{n}.json")) for n in ("weights", "spec") for x in (d, other))
    if W["F"] != V["F"] or W["wins"] != V["wins"] or any(s.get(k, 1.0) != t.get(k, 1.0) for k in ("primer", "bottom", "pairs", "T", "salt", "box")):
        raise SystemExit("系か温度か重みが違うので、つなげられません")
    K = len(W["wins"])
    n, m, read = rounds(d, K), rounds(other, K), lambda x, r: open(f"{x}/p{r}_0/last_hist.dat").read()
    have = {read(d, r) for r in range(n)}                                      # 番号が違っていても、中身が同じなら同じ巡 (前に足した分など)
    m0 = max((r + 1 for r in range(m) if read(other, r) in have), default=0)
    if m - m0 < 10:
        raise SystemExit(f"{other}: 新しい巡が10回に満たないので、足しません")
    for i, r in enumerate(range(m0 + int((m - m0) * skip), m)):
        for k in range(K):
            shutil.copytree(f"{other}/p{r}_{k}", f"{d}/p{n + i}_{k}", dirs_exist_ok=True)         # 途中で止まった巡が残っていれば、上書きする
    json.dump(analyze(d), open(f"{d}/result.json", "w"), indent=1)


def extend(d, hours, seed0, round_s, reweight=False):
    """前の計算 (run) の続きを、同じ重みで hours 時間だけ計算する。途中で止まった計算では、最後の巡からやり直す。
    reweight: 前の本計算で求めた F を新しい重みにし、最後の配置から本計算をやり直す。前の本計算は集計に入れない (DIR/old* に移す)"""
    t0, K = time.time(), len(json.load(open(f"{d}/weights.json"))["wins"])
    r = rounds(d, K)
    if os.path.exists(f"{d}/DONE"):
        os.remove(f"{d}/DONE")
    else:
        r -= 1
    if r < 1:
        old = [x for x in (f"{d}/old{i}" for i in range(99)) if os.path.exists(x)]
        if not old:
            raise SystemExit(f"{d}: 続きから計算できる結果がありません")
        # 重みを合わせ直した直後に止まった計算。前の本計算を元の場所に戻して、合わせ直しからやり直す
        for x in [x for x in os.listdir(d) if re.fullmatch(r"p\d+_\d+", x)]:
            shutil.rmtree(f"{d}/{x}")
        for x in os.listdir(old[-1]):
            os.replace(f"{old[-1]}/{x}", f"{d}/{x}")
        os.rmdir(old[-1])
        return extend(d, hours, seed0, round_s, True)
    src = d
    if reweight:
        W, res = json.load(open(f"{d}/weights.json")), analyze(d)
        F = res["F_kT"]
        if not (np.isfinite(F).all() and res["linked"]):
            raise SystemExit(f"{d}: 一度も訪れていない状態か、隣の窓とつながらない窓があり、重みを決められません。別のフォルダーで、--seed0 を変えて run からやり直してください")
        src = next(x for x in (f"{d}/old{i}" for i in range(99)) if not os.path.exists(x))
        os.makedirs(src)
        for x in [x for x in os.listdir(d) if re.fullmatch(r"p\d+_\d+|(weights|result)\.json", x)]:
            shutil.move(f"{d}/{x}", f"{src}/{x}")
        shutil.copy(f"{d}/spec.json", src)                     # DIR/old* だけでも analyze できるように
        json.dump(dict(W, F=F, reweighted=True), open(f"{d}/weights.json", "w"))
    last = [f"{src}/p{r - 1}_{k}" for k in range(K)]
    steps = [int(re.search(r"^steps = (\d+)", open(f"{o}/input").read(), re.M)[1]) for o in last]
    print(f"{time.strftime('%H:%M:%S')} {'reweight after' if reweight else 'extend from'} round {r}", flush=True)
    if reweight:
        r, seed0 = 0, seed0 + 50000
    produce(d, json.load(open(f"{d}/spec.json")), [f"{o}/last_conf.dat" for o in last], [last_state(f"{o}/energy.dat") for o in last], steps, r,
            seed0, round_s, t0 + hours * 3600, random.Random(seed0 + r))


# ---------------------------------------------------------------- 解析
def analyze(d, skip=0.1):
    spec = json.load(open(f"{d}/spec.json"))
    W = json.load(open(f"{d}/weights.json"))
    N, T0, wins = spec["N"], spec["T"], W["wins"]
    K = len(wins)
    V = (spec["box"] * UNIT_NM) ** 3 * 1e-24                                   # L
    lws = fixed_weights(W)
    H, traj = [], [[] for _ in wins]
    while os.path.exists(f"{d}/p{len(H)}_{K - 1}/last_hist.dat"):
        r = len(H)
        try:
            h = [read_hist(f"{d}/p{r}_{k}/last_hist.dat", N) for k in range(K)]
            x = [series(f"{d}/p{r}_{k}/energy.dat") for k in range(K)]
        except (OSError, ValueError, IndexError):                                # まだ書いている途中の巡
            break
        H.append(h)
        for k in range(K):
            traj[k].append(x[k])
    H = np.array(H)                                                              # round, window, s, col
    first = int(len(H) * skip)
    H = H[first:]
    traj = [x[first:] for x in traj]
    outside = max(float(np.mean([np.mean((y < a) | (y > b)) for y in x])) for x, (a, b) in zip(traj, wins))
    H = np.where(np.isfinite(lws)[None, :, :, None], H, 0.0)                     # 窓の外の記録は使わない

    def turns(xs, lo, hi):
        """lo 以下と hi 以上の間を渡った回数。xs は巡ごとの列。隣の窓と配置を交換した所 (前の巡の最後と違う状態から始まる)
        では数え直す。つなげて数えると、窓の中で動けなくなっていても、交換だけで渡ったように見えるため"""
        n, side, end = 0, -1, None
        for x in xs:
            y = np.where(x <= lo, 0, np.where(x >= hi, 1, -1))
            y = y[y >= 0]
            side = side if x[0] == end else -1
            if len(y):
                n += int((np.diff(y) != 0).sum() + (side >= 0 and y[0] != side))
                side = y[-1]
            end = x[-1]
        return n

    def solve(h):
        """h: window x s x col の合計"""
        with np.errstate(divide="ignore", invalid="ignore"):
            f = wham(h[:, :, 0], lws)
            nb = h[:, :, 0].sum(0)
            # 状態 s の中での exp(-d(beta E)) の平均
            unb = h[:, :, 1:].copy()
            scale = np.where(h[:, :, 1] > 0, h[:, :, 0] / h[:, :, 1], 0.0)       # = 重み (oxDNA が使った規格)
            b = (unb * scale[:, :, None]).sum(0) / np.maximum(nb, 1)[:, None]
            P = np.exp(-(f - f.min()))[:, None] * b
            lnK = np.log(P[ND + 1:].sum(0) / P[:ND + 1].sum(0) * NAV * V)
        names = ((2.5e-7, "Tm_CT4_0.25uM"), (5e-7, "Tm_excess_0.5uM"))
        if not np.isfinite(lnK).all():                                           # 結合か解離のどちらかを一度も見ていない
            return dict.fromkeys(["dH", "dS", "dG_T"] + [nm for _, nm in names], float("nan")), f
        t = np.array([T0] + [T0 + x for x in DT]) + 273.15
        o = np.argsort(t)
        t, y = t[o], lnK[o]
        sel = abs(t - T0 - 273.15) <= 8.1
        c = np.polyfit(1 / t[sel], y[sel], 1)
        dH, dS = -R * c[0], R * c[1]
        res = {"dH": dH, "dS": dS, "dG_T": -R * (T0 + 273.15) * lnK[0]}
        for c0, nm in names:
            y0 = -math.log(c0)
            # 計算温度 ± 10 °C の中なら補間、外なら dH, dS からの外挿 (数 °C ずれることがある)
            if y.min() < y0 < y.max():
                res[nm] = float(np.interp(-y0, -y, t)) - 273.15
            else:
                res[nm] = dH / (dS + R * math.log(c0)) - 273.15
        return res, f

    full, f = solve(H.sum(0))
    tm = "Tm_CT4_0.25uM"
    cross = [turns(x, a, b) for x, (a, b) in zip(traj, wins)]
    events = turns(traj[0], 2, ND + 2)
    # 全体を4等分したとき、一度も端から端まで渡らなかった区間がある窓。途中で動けなくなると、合計の回数だけではわからない
    quarters = np.array_split(np.arange(len(H)), 4)
    idle = [k for k, (x, (a, b)) in enumerate(zip(traj, wins)) if not all(turns([x[r] for r in q], a, b) for q in quarters)]
    halves = [solve(x.sum(0))[0][tm] for x in np.array_split(H, 2)] if len(H) >= 4 else [float("nan")] * 2
    res = {"name": spec["name"], "note": spec.get("note", ""), "T_sim_C": T0, "N_pairs": N, "salt_M": spec.get("salt", 1.0),
           "rounds": len(H), "moves_total": float(H[:, :, :, 0].sum()), "assoc_dissoc_events": events,
           **{k: float(v) for k, v in full.items()}}
    nb = min(8, len(H))
    if nb >= 4:
        blocks = np.array_split(np.arange(len(H)), nb)
        jk = [solve(H[np.setdiff1d(np.arange(len(H)), b)].sum(0))[0] for b in blocks]
        for k in full:
            v = np.array([j[k] for j in jk])
            res[k + "_se"] = float(np.sqrt((nb - 1) / nb * ((v - v.mean()) ** 2).sum()))
    seen = [bool((H[:, k, a:b + 1, 0].sum(0) > 0).all()) for k, (a, b) in enumerate(wins)]
    been = H[:, :, :, 0].sum(0) > 0                                              # 窓 x 状態
    linked = bool((been[:-1] & been[1:]).any(1).all())                           # 隣の窓と共通に訪れた状態がないと、2つの窓の F の差は決まらない
    why = [m for bad, m in (
        (not abs(res[tm] - T0) <= max(DT), "Tm が計算温度から 10 °C より離れている (外挿)" if np.isfinite(res[tm]) else "結合と解離の片方しか見ていないので Tm を計算できない"),
        (min(cross) < 10, "窓の端から端まで渡った回数が10回に満たない窓がある"),
        (idle, f"計算の4分の1以上の間、端から端まで渡らなかった窓がある (窓 {'、'.join(map(str, idle))})"),
        (not all(seen), "一度も訪れていない状態がある"),
        (not linked, "隣の窓と共通に訪れた状態がなく、つなげられない窓がある"),
        (events < 20, "会合と解離が20回に満たない"),
        (outside > 0.001, "窓の外で止まっていた時間がある"),
        (not abs(halves[0] - halves[1]) < 2.0, "前半と後半の Tm が 2 °C 以上違う")) if bad]
    with np.errstate(invalid="ignore"):
        res.update(Tm_halves=[round(float(x), 2) for x in halves], window_crossings=cross, outside=round(outside, 4),
                   converged=not why, reasons=why, linked=linked, F_kT=[round(float(x), 2) for x in f - f[0]])
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["run", "extend", "reweight", "merge", "analyze"])
    ap.add_argument("args", nargs="+")
    ap.add_argument("--windows", type=int, default=8)
    ap.add_argument("--hours", type=float, default=1.0)
    ap.add_argument("--adapt-steps", type=float, default=2e4, help="最初の1巡の長さ (その後は --round 秒に合わせる)")
    ap.add_argument("--adapt-frac", type=float, default=0.35, help="重みの調整に使ってよい時間の割合")
    ap.add_argument("--round", type=float, default=40, help="1巡の秒数")
    ap.add_argument("--seed0", type=int, default=1)
    a = ap.parse_args()
    if a.cmd == "run":
        run(a.args[0], os.path.abspath(a.args[1]), a.windows, a.hours, a.adapt_steps, a.seed0, a.round, a.adapt_frac)
    elif a.cmd in ("extend", "reweight"):
        extend(os.path.abspath(a.args[0]), a.hours, a.seed0, a.round, a.cmd == "reweight")
    elif a.cmd == "merge":
        merge(*map(os.path.abspath, a.args))
    else:
        json.dump(analyze(os.path.abspath(a.args[0])), sys.stdout, indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
