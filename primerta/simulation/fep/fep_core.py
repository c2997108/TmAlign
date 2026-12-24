#!/usr/bin/env python
"""塩基置換の錬金術的自由エネルギー計算 (OpenMM, GPU)。

1つのヌクレオチドの糖 (C1') に「変異前の塩基 A」と「変異後の塩基 B」の両方を付けた
二重トポロジー系を作り、A を消しながら B を出現させる。
  lqA, lqB : 塩基 A / B の電荷の強さ (PME は粒子電荷のオフセットで厳密に扱う)
  lvA, lvB : 塩基 A / B と周囲との LJ 相互作用の強さ (ソフトコア)
塩基 A と B は互いに相互作用しない。塩基内と 1-4 の LJ、結合項は常に残す
(二重鎖と一本鎖の差をとるとき相殺される)。

全ラムダ状態をハミルトニアン・レプリカ交換 (HREX) で同時に回し、MBAR で dG を求める。

塩基の表裏 (糖に対する syn/anti の向き) の入れ替わりは通常の MD では 4 ns でも起きにくく、そのままでは値が収束しない。
そこで (1) 消えている塩基にだけ、syn に偏るのを打ち消す項を加え (実体のある状態では 0)、
(2) 消えかけの塩基を糖との結合のまわりに回すモンテカルロ操作 (flip) を毎回行う。

使い方:
  python fep_core.py check  DIR              端点のエネルギーが元の力場と一致するか検証
  python fep_core.py run    DIR --ns 3       平衡化 + HREX 本計算 (途中から再開可)
  python fep_core.py analyze DIR             MBAR 解析
"""
import argparse
import json
import os
import sys
import time

import numpy as np

KB = 0.00831446261815324   # kJ/mol/K
COULOMB = 138.935456       # kJ nm / mol / e^2
KCAL = 4.184
CHI_ANTI, CHI_BIAS = -110.0, 7.0   # 度、kJ/mol。消えている塩基にかける項 -E cos(chi - CHI_ANTI)
COMMON = {"P", "OP1", "OP2", "O1P", "O2P", "O5'", "C5'", "H5'", "H5''", "C4'", "H4'", "O4'", "C1'", "H1'",
          "C3'", "H3'", "C2'", "H2'", "H2''", "O3'", "HO5'", "HO3'", "H5T", "H3T"}


def schedule(n_q=6, v=(0, .03, .08, .15, .24, .34, .45, .55, .66, .76, .85, .92, .97, 1)):
    """(lqA, lvA, lqB, lvB) の列。A の電荷を消す -> LJ を A から B へ入れ替える -> B の電荷を付ける。"""
    out = [(x, 1.0, 0.0, 0.0) for x in np.linspace(1, 0, n_q)]
    out += [(0.0, 1 - x, 0.0, x) for x in v[1:]]
    out += [(0.0, 0.0, x, 1.0) for x in np.linspace(0, 1, n_q)[1:]]
    return [tuple(round(float(y), 4) for y in s) for s in out]


def kabsch(mobile, target):
    mc, tc = mobile.mean(0), target.mean(0)
    u, _, vt = np.linalg.svd((mobile - mc).T @ (target - tc))
    r = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
    return r, tc - mc @ r


def load(dirname, solvated=True, cutoff=0.9):
    """AMBER ファイルを読み、OpenMM の系 A(と B)を返す。"""
    from openmm import app, unit
    a = "A" if solvated else "A0"
    prmA = app.AmberPrmtopFile(f"{dirname}/{a}.prmtop")
    crdA = app.AmberInpcrdFile(f"{dirname}/{a}.inpcrd")
    prmB = app.AmberPrmtopFile(f"{dirname}/B.prmtop")
    crdB = app.AmberInpcrdFile(f"{dirname}/B.inpcrd")
    kw = dict(constraints=app.HBonds, rigidWater=True)
    if solvated:
        sysA = prmA.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=cutoff * unit.nanometer,
                                 ewaldErrorTolerance=5e-4, removeCMMotion=True, **kw)
    else:
        sysA = prmA.createSystem(nonbondedMethod=app.NoCutoff, removeCMMotion=False, **kw)
    sysB = prmB.createSystem(nonbondedMethod=app.NoCutoff, removeCMMotion=False, **kw)
    posA = np.array(crdA.positions.value_in_unit(unit.nanometer))
    posB = np.array(crdB.positions.value_in_unit(unit.nanometer))
    return prmA, posA, sysA, crdA.boxVectors, prmB, posB, sysB


def merge(dirname, solvated=True, cutoff=0.9, hmr=3.0):
    """A と B から二重トポロジー系を作る。返り値の dict に系・座標・対応表が入る。"""
    import openmm as mm
    from openmm import unit
    meta = json.load(open(f"{dirname}/meta.json"))
    prmA, posA, system, box, prmB, posB, sysB = load(dirname, solvated, cutoff)
    nA, mut = system.getNumParticles(), meta["mut_residue"]
    resA, resB = list(prmA.topology.residues()), list(prmB.topology.residues())
    b2m, baseA, baseB_old = {}, [], []
    for r, rb in enumerate(resB):
        names = {a.name: a.index for a in resA[r].atoms()}
        for a in rb.atoms():
            if r == mut and a.name not in COMMON:
                b2m[a.index] = nA + len(baseB_old)
                baseB_old.append(a.index)
            else:
                b2m[a.index] = names[a.name]
        if r == mut:
            baseA = [a.index for a in resA[r].atoms() if a.name not in COMMON]
    baseB = [b2m[i] for i in baseB_old]
    setA, setB, setBold = set(baseA), set(baseB), set(baseB_old)
    ntot = nA + len(baseB)

    # --- 質量・拘束・結合項
    for i in baseB_old:
        system.addParticle(sysB.getParticleMass(i))
    for k in range(sysB.getNumConstraints()):
        i, j, d = sysB.getConstraintParameters(k)
        if i in setBold or j in setBold:
            system.addConstraint(b2m[i], b2m[j], d)
    fA = {type(f).__name__: f for f in system.getForces()}
    fB = {type(f).__name__: f for f in sysB.getForces()}
    for k in range(fB["HarmonicBondForce"].getNumBonds()):
        i, j, d, kk = fB["HarmonicBondForce"].getBondParameters(k)
        if {i, j} & setBold:
            fA["HarmonicBondForce"].addBond(b2m[i], b2m[j], d, kk)
    for k in range(fB["HarmonicAngleForce"].getNumAngles()):
        i, j, l, th, kk = fB["HarmonicAngleForce"].getAngleParameters(k)
        if {i, j, l} & setBold:
            fA["HarmonicAngleForce"].addAngle(b2m[i], b2m[j], b2m[l], th, kk)
    for k in range(fB["PeriodicTorsionForce"].getNumTorsions()):
        i, j, l, m, n, ph, kk = fB["PeriodicTorsionForce"].getTorsionParameters(k)
        if {i, j, l, m} & setBold:
            fA["PeriodicTorsionForce"].addTorsion(b2m[i], b2m[j], b2m[l], b2m[m], n, ph, kk)

    # --- 電荷 q(λ) = q0 + lqA*dA + lqB*dB
    nb, nbB = fA["NonbondedForce"], fB["NonbondedForce"]
    qa, qb = np.zeros(ntot), np.full(ntot, np.nan)
    sig, eps = np.ones(ntot) * 0.3, np.zeros(ntot)
    for i in range(nA):
        c, s, e = nb.getParticleParameters(i)
        qa[i] = c.value_in_unit(unit.elementary_charge)
        sig[i], eps[i] = s.value_in_unit(unit.nanometer), e.value_in_unit(unit.kilojoule_per_mole)
    for i in range(sysB.getNumParticles()):
        c, s, e = nbB.getParticleParameters(i)
        qb[b2m[i]] = c.value_in_unit(unit.elementary_charge)
        if i in setBold:
            sig[b2m[i]], eps[b2m[i]] = s.value_in_unit(unit.nanometer), e.value_in_unit(unit.kilojoule_per_mole)
    vary = [i for i in range(nA) if i in set(b2m.values()) and i not in setA and abs(qb[i] - qa[i]) > 1e-6]
    q0, dA, dB = qa.copy(), np.zeros(ntot), np.zeros(ntot)
    if vary:
        S = qa[vary].sum() + qa[baseA].sum()
        assert abs(S - (qb[vary].sum() + qb[baseB].sum())) < 1e-4, "変異残基の全電荷が一致しない"
        mid = 0.5 * (qa[vary] + qb[vary])
        q0v = mid + (S - mid.sum()) / len(vary)      # 両塩基が消えても残基の全電荷を保つ
        q0[vary], dA[vary], dB[vary] = q0v, qa[vary] - q0v, qb[vary] - q0v
    q0[baseA], dA[baseA] = 0.0, qa[baseA]
    q0[baseB], dB[baseB] = 0.0, qb[baseB]
    varset = set(vary) | setA | setB

    nb.addGlobalParameter("lqA", 1.0)
    nb.addGlobalParameter("lqB", 0.0)
    for i in vary:
        nb.setParticleParameters(i, q0[i], sig[i], eps[i])
    for i in baseA:
        nb.setParticleParameters(i, 0.0, sig[i], 0.0)
    for i in baseB:
        nb.addParticle(0.0, sig[i], 0.0)
    for i in sorted(varset):
        if dA[i] != 0:
            nb.addParticleParameterOffset("lqA", i, dA[i], 0, 0)
        if dB[i] != 0:
            nb.addParticleParameterOffset("lqB", i, dB[i], 0, 0)

    # --- 例外 (1-2, 1-3, 1-4)
    q14 = mm.CustomBondForce(f"{COULOMB}*sc*(q01+lqA*dA1+lqB*dB1)*(q02+lqA*dA2+lqB*dB2)/r")
    for p in ("sc", "q01", "dA1", "dB1", "q02", "dA2", "dB2"):
        q14.addPerBondParameter(p)
    q14.addGlobalParameter("lqA", 1.0)
    q14.addGlobalParameter("lqB", 0.0)
    seen = set()

    def handle(i, j, qq, s, e, qi, qj, index=None):
        """可変電荷を含む 1-4 静電は q14 に移し、LJ は例外に残す。"""
        qq_v = qq.value_in_unit(unit.elementary_charge ** 2)
        seen.add((min(i, j), max(i, j)))
        if (i in varset or j in varset) and abs(qq_v) > 1e-12:
            sc = qq_v / (qi * qj)
            assert abs(sc - 1 / 1.2) < 2e-3, f"1-4 静電のスケールが想定外 {sc}"
            q14.addBond(i, j, [sc, q0[i], dA[i], dB[i], q0[j], dA[j], dB[j]])
            qq = 0.0
        if index is None:
            nb.addException(i, j, qq, s, e)
        elif (i in varset or j in varset):
            nb.setExceptionParameters(index, i, j, qq, s, e)

    for k in range(nb.getNumExceptions()):
        i, j, qq, s, e = nb.getExceptionParameters(k)
        handle(i, j, qq, s, e, qa[i], qa[j], index=k)
    for k in range(nbB.getNumExceptions()):
        i, j, qq, s, e = nbB.getExceptionParameters(k)
        if i in setBold or j in setBold:
            handle(b2m[i], b2m[j], qq, s, e, qb[b2m[i]], qb[b2m[j]])
    for i in baseA:
        for j in baseB:
            nb.addException(i, j, 0.0, 0.3, 0.0)
            seen.add((min(i, j), max(i, j)))

    # --- 塩基内 LJ (常に 100%)
    intra = mm.CustomBondForce("4*ee*((ss/r)^12-(ss/r)^6)")
    intra.addPerBondParameter("ss")
    intra.addPerBondParameter("ee")
    for grp in (baseA, baseB):
        for x, i in enumerate(grp):
            for j in grp[x + 1:]:
                if (min(i, j), max(i, j)) not in seen:
                    intra.addBond(i, j, [0.5 * (sig[i] + sig[j]), np.sqrt(eps[i] * eps[j])])

    # --- 塩基と周囲の LJ (ソフトコア)
    soft = mm.CustomNonbondedForce(
        "4*sqrt(ep1*ep2)*lam*x*(x-1); x=1/(0.5*(1-lam)+(r/(0.5*(sg1+sg2)))^6); lam=lvA*(fa1+fa2)+lvB*(fb1+fb2)")
    for p in ("sg", "ep", "fa", "fb"):
        soft.addPerParticleParameter(p)
    soft.addGlobalParameter("lvA", 1.0)
    soft.addGlobalParameter("lvB", 0.0)
    for i in range(ntot):
        soft.addParticle([sig[i], eps[i], float(i in setA), float(i in setB)])
    if solvated:
        soft.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
        soft.setCutoffDistance(cutoff)
    else:
        soft.setNonbondedMethod(mm.CustomNonbondedForce.NoCutoff)
    for k in range(nb.getNumExceptions()):
        i, j, *_ = nb.getExceptionParameters(k)
        soft.addExclusion(i, j)
    env = [i for i in range(ntot) if i not in setA and i not in setB]
    # LJ を持たない原子 (水の H と仮想点など) は最初から除いて速くする
    env = [i for i in env if eps[i] > 0]
    soft.addInteractionGroup(baseA, env)
    soft.addInteractionGroup(baseB, env)

    # --- 消えている塩基の向きの偏りを打ち消す項
    def chi(res, mp):
        n = {a.name: mp(a.index) for a in res.atoms()}
        return [n["O4'"], n["C1'"]] + ([n["N9"], n["C4"]] if "N9" in n else [n["N1"], n["C2"]])
    chiA, chiB = chi(resA[mut], lambda i: i), chi(resB[mut], lambda i: b2m[i])
    bias = mm.CustomTorsionForce(f"-(ina*(1-lvA)+inb*(1-lvB))*{CHI_BIAS}*cos(theta-({np.radians(CHI_ANTI)}))")
    bias.addPerTorsionParameter("ina")
    bias.addPerTorsionParameter("inb")
    bias.addGlobalParameter("lvA", 1.0)
    bias.addGlobalParameter("lvB", 0.0)
    bias.addTorsion(*chiA, [1.0, 0.0])
    bias.addTorsion(*chiB, [0.0, 1.0])

    # --- 末端塩基対のほつれ止め (二重鎖のみ。全状態で共通なので dG には効かない)
    n1, n2 = meta["n_strand1"], meta["n_strand2"]
    rest = mm.CustomBondForce("0.5*4184*step(r-0.33)*(r-0.33)^2")
    if n2:
        for r1, r2 in ((0, n1 + n2 - 1), (n1 - 1, n1)):
            at = []
            for r in (r1, r2):
                key = "N1" if resA[r].name[1] in "AG" else "N3"
                at.append(next(a.index for a in resA[r].atoms() if a.name == key))
            rest.addBond(at[0], at[1], [])
    for f, g in ((nb, 1), (q14, 1), (soft, 2), (bias, 2), (intra, 0), (rest, 0)):
        f.setForceGroup(g)
    for f in (q14, intra, soft, bias, rest):
        system.addForce(f)

    # --- 水素質量の再配分 (4 fs 用。水は除く)
    n_sol = sum(1 for r in resA if r.name.startswith("D") for _ in r.atoms())
    solute = list(range(n_sol)) + baseB
    solset = set(solute)
    if hmr:
        for k in range(system.getNumConstraints()):
            i, j, _ = system.getConstraintParameters(k)
            if i in solset and j in solset:
                mi, mj = (system.getParticleMass(x).value_in_unit(unit.dalton) for x in (i, j))
                h, heavy = (i, j) if mi < mj else (j, i)
                mh, mheavy = min(mi, mj), max(mi, mj)
                if mh < 2:
                    system.setParticleMass(h, hmr)
                    system.setParticleMass(heavy, mheavy - (hmr - mh))

    # --- 塩基 B の座標を A の座標系に重ねる
    com = [i for i in range(len(posB)) if i not in setBold]
    r, t = kabsch(posB[com], posA[[b2m[i] for i in com]])
    pos = np.vstack([posA, posB[baseB_old] @ r + t])
    return dict(system=system, pos=pos, box=box, meta=meta, solute=solute, baseA=baseA, baseB=baseB, nA=nA,
                resA=resA, resB=resB, b2m=b2m, prmA=prmA, prmB=prmB, posB=posB, n_sol=n_sol, vary=vary, chi=(chiA, chiB))


def rotate(x, axis0, axis1, ang):
    """点の並び x を、軸 axis0 -> axis1 のまわりに ang (ラジアン) 回す"""
    k = (axis1 - axis0) / np.linalg.norm(axis1 - axis0)
    v = x - axis1
    return axis1 + v * np.cos(ang) + np.cross(k, v) * np.sin(ang) + np.outer(v @ k, k) * (1 - np.cos(ang))


def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1
    return float(np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w)))


def platform():
    import openmm as mm
    try:
        return mm.Platform.getPlatformByName("CUDA"), {"Precision": "mixed"}
    except Exception:
        return mm.Platform.getPlatformByName("OpenCL"), {"Precision": "mixed"}


def set_state(ctx, st):
    for k, v in zip(("lqA", "lvA", "lqB", "lvB"), st):
        ctx.setParameter(k, v)


# ---------------------------------------------------------------- 検証
def check(dirname):
    """端点の合成系エネルギーを、元の AMBER 系と比べる。

    ダミー塩基の項は変異残基の内部座標だけの関数なので、変異残基以外の原子を動かしたときの
    エネルギー変化は、合成系と元の系で一致しなければならない。
    """
    import openmm as mm
    from openmm import unit
    rng = np.random.default_rng(1)
    ref_pf = mm.Platform.getPlatformByName("Reference")
    ok = True
    for label, solvated in (("vacuum", False), ("PME", True)):
        m = merge(dirname, solvated=solvated, hmr=0)
        prmA, posA, sysA, box, prmB, posB, sysB = load(dirname, solvated)
        for s in (m["system"], sysA, sysB):
            for f in s.getForces():
                if type(f).__name__ == "NonbondedForce":
                    f.setUseDispersionCorrection(False)
        mutA = {a.index for a in m["resA"][m["meta"]["mut_residue"]].atoms()} | set(m["baseB"])
        pf, props = (ref_pf, {}) if not solvated else platform()

        def energy(system, pos, st=None):
            c = mm.Context(system, mm.VerletIntegrator(0.001), pf, props) if props else \
                mm.Context(system, mm.VerletIntegrator(0.001), pf)
            if box is not None and solvated:
                c.setPeriodicBoxVectors(*box)
            c.setPositions(pos)
            if system.getNumParticles() == len(m["pos"]) and solvated:
                c.computeVirtualSites()
            if st:
                set_state(c, st)
            return c.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

        p1 = m["pos"].copy()
        p2 = p1.copy()
        # 溶質のうち変異残基以外を少し動かす (水は剛体なので動かさない)
        mv = [i for i in range(m["n_sol"]) if i not in mutA]
        p2[mv] += rng.normal(0, 0.004, (len(mv), 3))
        states = {"A": (1, 1, 0, 0), "B": (0, 0, 1, 1)}
        for s in ("A", "B"):
            if s == "B" and solvated:
                continue            # B の溶媒系は作っていないので真空で検証する
            e_m = energy(m["system"], p2, states[s]) - energy(m["system"], p1, states[s])
            if s == "A":
                e_r = energy(sysA, p2[:m["nA"]]) - energy(sysA, p1[:m["nA"]])
            else:
                inv = [m["b2m"][i] for i in range(sysB.getNumParticles())]
                e_r = energy(sysB, p2[inv]) - energy(sysB, p1[inv])
            tol = 0.02 if not solvated else 0.6
            # 塩基が重なった初期配置では桁違いに大きな値になるので、相対誤差も許す
            good = abs(e_m - e_r) < max(tol, 1e-10 * abs(e_r))
            ok &= good
            print(f"[check] {label:6s} state {s}: merged dE={e_m:.4f}  AMBER dE={e_r:.4f}  "
                  f"diff={e_m - e_r:+.4f} kJ/mol  {'OK' if good else 'NG'}")
    return ok


# ---------------------------------------------------------------- 本計算
def run(dirname, ns=3.0, step_ps=2.0, temp=310.15, seed=0, bench=False, tag=""):
    import openmm as mm
    from openmm import app, unit
    states = schedule()
    K = len(states)
    beta = 1 / (KB * temp)
    m = merge(dirname)
    system = m["system"]
    pf, props = platform()
    out = f"{dirname}/hrex{tag}.npz"
    ckpt = f"{dirname}/ckpt{tag}.npz"
    log = open(f"{dirname}/run{tag}.log", "a")

    def say(*a):
        print(time.strftime("%H:%M:%S"), *a, file=log, flush=True)
        print(*a, flush=True)

    dt = 0.004
    nstep = int(round(step_ps / dt))

    def make(sysm, dt, fric=1.0):
        integ = mm.LangevinMiddleIntegrator(temp * unit.kelvin, fric / unit.picosecond, dt * unit.picoseconds)
        integ.setRandomNumberSeed(seed * 1000 + 17)
        return mm.Context(sysm, integ, pf, props), integ

    if os.path.exists(ckpt):
        d = np.load(ckpt)
        xs, box = d["xs"], d["box"]
        u_all, s_all, c_all = (list(np.load(out)[k]) for k in ("u", "s", "chi"))
        perm = d["perm"]
        say(f"再開: {len(u_all)} iterations 済み")
    else:
        # 1) 最小化 -> 昇温 -> NPT で箱を決める
        t0 = time.time()
        ctx, integ = make(system, 0.001, 10.0)
        ctx.setPeriodicBoxVectors(*m["box"])
        ctx.setPositions(m["pos"])
        ctx.computeVirtualSites()
        set_state(ctx, states[0])
        mm.LocalEnergyMinimizer.minimize(ctx, 50.0, 2000)
        for T in (50, 150, 250, temp):
            integ.setTemperature(T)
            ctx.setVelocitiesToTemperature(T, seed + 1)
            integ.step(4000)
        st = ctx.getState(getPositions=True)
        baro = mm.MonteCarloBarostat(1 * unit.bar, temp, 25)
        bi = system.addForce(baro)
        ctx2, integ2 = make(system, dt)
        ctx2.setPeriodicBoxVectors(*st.getPeriodicBoxVectors())
        ctx2.setPositions(st.getPositions())
        set_state(ctx2, states[0])
        ctx2.setVelocitiesToTemperature(temp, seed + 2)
        npt = 10 if bench else 60
        snaps = []
        for i in range(npt):
            integ2.step(1250)
            s2 = ctx2.getState(getPositions=True)
            snaps.append((s2.getPeriodicBoxVolume().value_in_unit(unit.nanometer ** 3), s2))
        half = snaps[npt // 3:]
        v = np.mean([a[0] for a in half])
        best = min(half, key=lambda a: abs(a[0] - v))[1]
        x0 = best.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        box = np.array(best.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer))
        system.removeForce(bi)
        del ctx, ctx2
        say(f"NPT 平衡化 {npt * 5} ps: V={v:.2f} nm3, 粒子数 {system.getNumParticles()}, {time.time() - t0:.0f}s")
        xs = None
        u_all, s_all, c_all, perm = [], [], [], np.arange(K)

    ctx, integ = make(system, dt)
    ctx.setPeriodicBoxVectors(*[mm.Vec3(*b) for b in box])

    def propagate(k, x, n):
        set_state(ctx, states[k])
        ctx.setPositions(x)
        ctx.setVelocitiesToTemperature(temp, int(rng.integers(1, 2 ** 31 - 1)))
        integ.step(n)
        return ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)

    turn = [(q[1], q[2], [i for i in b if i != q[2]]) for q, b in zip(m["chi"], (m["baseA"], m["baseB"]))]
    n_flip = np.zeros((K, 2, 2), int)                    # 状態、塩基、(試行, 採択)
    rng = np.random.default_rng(seed + 12345 + len(u_all))

    def flip(k, x, tries=3):
        """消えかけの塩基を糖との結合のまわりに回すモンテカルロ操作 (ctx には座標 x と状態 k が入っていること)"""
        pot = lambda: ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        x, e0, last = np.array(x), None, True
        for w, on in enumerate((states[k][1], states[k][3])):
            if on > 0.5:
                continue
            c1, n, rot = turn[w]
            for _ in range(tries):
                e0 = pot() if e0 is None else e0
                y = x.copy()
                y[rot] = rotate(x[rot], x[c1], x[n], rng.uniform(-np.pi, np.pi))
                ctx.setPositions(y)
                e1 = pot()
                last = e1 <= e0 or rng.random() < np.exp(-beta * (e1 - e0))
                n_flip[k, w] += (1, last)
                if last:
                    x, e0 = y, e1
        if not last:
            ctx.setPositions(x)
        return x

    lv = sorted({(s[1], s[3]) for s in states})

    def energies():
        """現在の座標での全状態の換算エネルギー (定数項は省く)。

        静電項は λ の2次式なので 5 点の評価から全状態を厳密に再構成する。
        """
        def e(group):
            return ctx.getState(getEnergy=True, groups={group}).getPotentialEnergy().value_in_unit(
                unit.kilojoule_per_mole)
        eq = {}
        for a, b in ((0, 0), (.5, 0), (1, 0), (0, .5), (0, 1)):
            ctx.setParameter("lqA", a)
            ctx.setParameter("lqB", b)
            eq[a, b] = e(1)
        ev = {}
        for a, b in lv:
            ctx.setParameter("lvA", a)
            ctx.setParameter("lvB", b)
            ev[a, b] = e(2)

        def quad(l, e0, eh, e1):
            c2 = 2 * (e1 - 2 * eh + e0)
            return e0 + (e1 - e0 - c2) * l + c2 * l * l
        u = np.empty(K)
        for k, (qa, va, qb, vb) in enumerate(states):
            if qb == 0:
                el = quad(qa, eq[0, 0], eq[.5, 0], eq[1, 0])
            else:
                el = quad(qb, eq[0, 0], eq[0, .5], eq[0, 1])
            u[k] = beta * (el + ev[va, vb])
        return u

    if xs is None:
        t0 = time.time()
        xs, x = [], np.array(x0)
        # 塩基 B は、まず A と同じ向き (anti) にそろえてから出現させる
        c1, n, rot = turn[1]
        x[rot] = rotate(x[rot], x[c1], x[n], np.radians(dihedral(*x[m["chi"][0]]) - dihedral(*x[m["chi"][1]])))
        for k in range(K):
            set_state(ctx, states[k])
            ctx.setPositions(x)
            mm.LocalEnergyMinimizer.minimize(ctx, 100.0, 100)
            x = ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            x = propagate(k, x, 2500 if bench else 10000)
            xs.append(x)
        xs = np.array(xs)
        say(f"ラムダ {K} 状態の初期配置を作成 {time.time() - t0:.0f}s")

    if bench:
        t0 = time.time()
        for _ in range(3):
            propagate(0, xs[0], nstep)
        t1 = time.time()
        for _ in range(3):
            energies()
        t2 = time.time()
        per = (t1 - t0) / 3
        say(f"bench: {step_ps} ps = {per:.3f}s -> {step_ps / per * 86.4:.0f} ns/day, energies {(t2 - t1) / 3:.3f}s")
        return
    n_iter = int(round(ns * 1000 / step_ps))
    sol = m["solute"]
    t0, done0 = time.time(), len(u_all)
    frames = {0: [], K - 1: []}
    while len(u_all) < n_iter:
        u = np.empty((K, K))                      # u[r, l]: レプリカ r を状態 l で評価
        for r in range(K):
            xs[r] = flip(perm[r], propagate(perm[r], xs[r], nstep))
            u[r] = energies()
        if not np.isfinite(u).all():
            say("NaN を検出。中止")
            sys.exit(1)
        u_all.append(u.astype(np.float64))
        s_all.append(perm.copy())
        c_all.append([[dihedral(*xs[r][q]) for q in m["chi"]] for r in range(K)])
        if len(u_all) % 10 == 0:
            for r in range(K):
                if perm[r] in frames:
                    frames[perm[r]].append(np.asarray(xs[r][sol], dtype=np.float32))
        # 全ペア交換 (Gibbs)
        for _ in range(K ** 3):
            i, j = rng.integers(K, size=2)
            si, sj = perm[i], perm[j]
            d = u[i, si] + u[j, sj] - u[i, sj] - u[j, si]
            if d >= 0 or rng.random() < np.exp(d):
                perm[i], perm[j] = sj, si
        it = len(u_all)
        if it % 25 == 0 or it == n_iter:
            np.savez(out + ".tmp.npz", u=np.array(u_all), s=np.array(s_all), chi=np.array(c_all, np.float32), states=np.array(states),
                     temp=temp, step_ps=step_ps)
            os.replace(out + ".tmp.npz", out)
            np.savez(ckpt + ".tmp.npz", xs=xs, box=box, perm=perm)
            os.replace(ckpt + ".tmp.npz", ckpt)
            for k, fr in frames.items():
                if fr:
                    np.save(f"{dirname}/frames{tag}_state{k}_{it}.npy", np.array(fr))
                    frames[k] = []
            rate = (it - done0) * step_ps * K / 1000 / (time.time() - t0) * 86400
            say(f"iter {it}/{n_iter}  {it * step_ps / 1000:.2f} ns/replica  合計 {rate:.0f} ns/day")
    say("回転操作の採択率 (塩基 A, B の lv ごと):", {f"{'AB'[w]}{states[k][1 + 2 * w]:g}": round(float(n_flip[k, w, 1] / n_flip[k, w, 0]), 3)
                                          for w in (0, 1) for k in range(K) if n_flip[k, w, 0]})
    analyze(dirname, tag)


# ---------------------------------------------------------------- 解析
def analyze(dirname, tag="", discard=0.2, quiet=False):
    from pymbar import MBAR, timeseries
    d = np.load(f"{dirname}/hrex{tag}.npz")
    u, s = d["u"], d["s"]                         # (it, rep, l), (it, rep) = 状態
    T = float(d["temp"])
    kT = KB * T / KCAL
    n, K, _ = u.shape

    def mbar(u, s):
        n = len(u)
        # 状態ごとに並べ替え、統計的非効率で間引く
        ukn, Nk, g_all = [], [], []
        idx = np.argsort(s, axis=1)               # idx[t,k] = 状態 k にいるレプリカ
        t = np.arange(n)
        own = np.array([u[t, idx[:, k], k] for k in range(K)])
        nxt = np.array([u[t, idx[:, k], min(k + 1, K - 1)] - u[t, idx[:, k], max(k - 1, 0)] for k in range(K)])
        for k in range(K):
            g = max(timeseries.statistical_inefficiency(nxt[k]), 1.0) if nxt[k].std() > 0 else 1.0
            sel = np.arange(0, n, max(1, int(np.ceil(g))))
            ukn.append(u[sel, idx[sel, k], :].T)
            Nk.append(len(sel))
            g_all.append(g)
        mb = MBAR(np.concatenate(ukn, axis=1), np.array(Nk), initialize="BAR")
        r = mb.compute_free_energy_differences()
        ov = mb.compute_overlap()["matrix"]
        return r["Delta_f"][0] * kT, r["dDelta_f"][0] * kT, np.array(g_all), ov

    n0 = int(n * discard)
    f, df, g, ov = mbar(u[n0:], s[n0:])
    blocks = []
    for b in np.array_split(np.arange(n0, n), 4):
        if len(b) > 40:
            blocks.append(mbar(u[b], s[b])[0][-1])
    # 往復回数 (端から端へ移った回数)
    trips = 0
    for r in range(K):
        last = None
        for v in s[:, r]:
            if v in (0, K - 1):
                if last is not None and v != last:
                    trips += 1
                last = v
    # 塩基の向き: 状態ごとの syn (chi が -20〜120 度) の割合。前半と後半で違えば収束していない
    syn = {}
    if "chi" in d:
        c = d["chi"]
        for lab, w, k in (("A_real", 0, 0), ("B_dummy", 1, 0), ("A_dummy", 0, K - 1), ("B_real", 1, K - 1)):
            v = np.array([c[t, np.argmax(s[t] == k), w] for t in range(n)])
            h = (v > -20) & (v < 120)
            syn[lab] = [round(float(x.mean()), 3) for x in np.array_split(h[n0:], 2)]
    res = dict(dG=float(f[-1]), dG_err_mbar=float(df[-1]), syn=syn,
               block_sem=float(np.std(blocks, ddof=1) / np.sqrt(len(blocks))) if len(blocks) > 1 else None,
               blocks=[float(x) for x in blocks], n_iter=n, ns_per_replica=n * float(d["step_ps"]) / 1000,
               min_neighbor_overlap=float(min(ov[k, k + 1] for k in range(K - 1))),
               max_stat_ineff=float(g.max()), end_to_end_trips=trips, profile=[float(x) for x in f])
    json.dump(res, open(f"{dirname}/result{tag}.json", "w"), indent=1)
    if not quiet:
        print({k: v for k, v in res.items() if k != "profile"})
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["check", "run", "analyze", "bench"])
    ap.add_argument("dir")
    ap.add_argument("--ns", type=float, default=3.0, help="1レプリカあたりの長さ")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    if a.cmd == "check":
        sys.exit(0 if check(a.dir) else 1)
    elif a.cmd == "analyze":
        analyze(a.dir, a.tag)
    else:
        run(a.dir, ns=a.ns, seed=a.seed, bench=a.cmd == "bench", tag=a.tag)
