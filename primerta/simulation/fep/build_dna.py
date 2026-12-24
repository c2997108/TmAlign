#!/usr/bin/env python
"""B型DNA(二重鎖 / 一本鎖 / 1塩基バルジ)の初期構造を作り、tleap で AMBER 形式にする。

塩基は標準塩基対座標系 (Olson et al. 2001, J Mol Biol 313:229) に置き、糖リン酸骨格は
結晶構造 1BNA の中央付近のヌクレオチドを塩基平面で重ね合わせて付ける。残基間の
P-O3' のずれは後段のエネルギー最小化で解消する。

状態A(変異前)は溶媒・イオン込み、状態B(変異後)は溶質だけを作る。
2つを fep_core.py で1つの「二重トポロジー」系に合成する。
"""
import argparse
import json
import os
import subprocess
import sys

import numpy as np

# 標準塩基対座標系での重原子座標 (Olson 2001; C1' を含む)
BASE = {
    "A": {"C1'": (-2.479, 5.346, 0.0), "N9": (-1.291, 4.498, 0.0), "C8": (0.024, 4.897, 0.0),
          "N7": (0.877, 3.902, 0.0), "C5": (0.071, 2.771, 0.0), "C6": (0.369, 1.398, 0.0),
          "N6": (1.611, 0.909, 0.0), "N1": (-0.668, 0.532, 0.0), "C2": (-1.912, 1.023, 0.0),
          "N3": (-2.320, 2.290, 0.0), "C4": (-1.267, 3.124, 0.0)},
    "G": {"C1'": (-2.477, 5.399, 0.0), "N9": (-1.289, 4.551, 0.0), "C8": (0.023, 4.962, 0.0),
          "N7": (0.870, 3.969, 0.0), "C5": (0.071, 2.833, 0.0), "C6": (0.424, 1.460, 0.0),
          "O6": (1.554, 0.955, 0.0), "N1": (-0.700, 0.641, 0.0), "C2": (-1.999, 1.087, 0.0),
          "N2": (-2.949, 0.139, 0.0), "N3": (-2.342, 2.364, 0.0), "C4": (-1.265, 3.177, 0.0)},
    "C": {"C1'": (-2.477, 5.402, 0.0), "N1": (-1.285, 4.542, 0.0), "C2": (-1.472, 3.158, 0.0),
          "O2": (-2.628, 2.709, 0.0), "N3": (-0.391, 2.344, 0.0), "C4": (0.837, 2.868, 0.0),
          "N4": (1.875, 2.027, 0.0), "C5": (1.056, 4.275, 0.0), "C6": (-0.023, 5.068, 0.0)},
    "T": {"C1'": (-2.481, 5.354, 0.0), "N1": (-1.284, 4.500, 0.0), "C2": (-1.462, 3.135, 0.0),
          "O2": (-2.562, 2.608, 0.0), "N3": (-0.298, 2.407, 0.0), "C4": (0.994, 2.897, 0.0),
          "O4": (1.944, 2.119, 0.0), "C5": (1.106, 4.338, 0.0), "C7": (2.466, 4.961, 0.0),
          "C6": (-0.024, 5.057, 0.0)},
}
SUGAR = ["P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'"]
PURINE = "AG"
# 骨格の型に使う 1BNA の残基 (鎖, 番号)
TEMPLATE = {"R": ("A", 6), "Y": ("A", 7)}
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def kabsch(mobile, target):
    """mobile を target に重ねる回転 R と並進 t (x' = x R + t)。"""
    mc, tc = mobile.mean(0), target.mean(0)
    u, _, vt = np.linalg.svd((mobile - mc).T @ (target - tc))
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1, 1, d]) @ vt
    return r, tc - mc @ r


def ring_keys(base):
    """グリコシド結合まわりの向きを決める原子 (プリン/ピリミジンで対応する順)。"""
    return ["C1'", "N9", "C4", "C8"] if base in PURINE else ["C1'", "N1", "C2", "C6"]


def load_template(pdb):
    out = {}
    for kind, (chain, num) in TEMPLATE.items():
        atoms = {}
        for line in open(pdb):
            if line.startswith("ATOM") and line[21] == chain and int(line[22:26]) == num:
                atoms[line[12:16].strip()] = np.array([float(line[30 + 8 * k:38 + 8 * k]) for k in range(3)])
        res = "A" if kind == "R" else "T"
        # 塩基平面を標準塩基に重ね、糖リン酸を標準座標系に移す
        keys = [k for k in BASE[res] if k in atoms and k != "C1'"]
        r, t = kabsch(np.array([atoms[k] for k in keys]), np.array([BASE[res][k] for k in keys]))
        rms = np.sqrt((((np.array([atoms[k] for k in keys]) @ r + t)
                        - np.array([BASE[res][k] for k in keys])) ** 2).sum(1).mean())
        assert rms < 0.08, f"塩基座標が 1BNA と合わない: {kind} {rms:.3f} A"
        out[kind] = {k: atoms[k] @ r + t for k in SUGAR}
        out[kind]["_res"] = res
    return out


def nucleotide(base, tmpl):
    """標準座標系でのヌクレオチド1個 (原子名 -> 座標)。"""
    t = tmpl["R" if base in PURINE else "Y"]
    ref = t["_res"]
    a = np.array([BASE[ref][k] for k in ring_keys(ref)])
    b = np.array([BASE[base][k] for k in ring_keys(base)])
    r, tr = kabsch(a, b)
    out = {k: t[k] @ r + tr for k in SUGAR if k != "C1'"}
    out.update({k: np.array(v) for k, v in BASE[base].items()})
    return out


def frame(i, rise=3.36, twist=35.0):
    a = np.radians(twist * i)
    # 行ベクトル x' = x R + t。z 軸まわりに +twist (右巻き)
    r = np.array([[np.cos(a), np.sin(a), 0], [-np.sin(a), np.cos(a), 0], [0, 0, 1]])
    return r, np.array([0, 0, rise * i])


def build(top, bottom, tmpl, skip_top=None, skip_bottom=None, single=False):
    """top: 5'->3'、bottom: 5'->3'(同じ長さ)。skip_*: 対の相手を除いてバルジにする位置(top の番号)。

    返り値: [(鎖番号, 残基名, {原子:座標})...]。各鎖 5'->3' 順。
    """
    n = len(top)
    s1, s2 = [], []
    for i in range(n):
        r, t = frame(i)
        if i != skip_top:
            s1.append((top[i], {k: v @ r + t for k, v in nucleotide(top[i], tmpl).items()}))
        if not single:
            b = bottom[n - 1 - i]
            flip = np.diag([1, -1, -1])
            if i != skip_bottom:
                s2.append((b, {k: (v @ flip) @ r + t for k, v in nucleotide(b, tmpl).items()}))
    return [s1] if single else [s1, s2[::-1]]


def write_pdb(chains, path):
    serial = 1
    resid = 1
    with open(path, "w") as f:
        for ci, chain in enumerate(chains):
            for ri, (b, atoms) in enumerate(chain):
                for name in SUGAR + [k for k in BASE[b] if k not in SUGAR]:
                    if ri == 0 and name in ("P", "OP1", "OP2"):
                        continue
                    x, y, z = atoms[name]
                    nm = f" {name:<3s}" if len(name) < 4 else name
                    f.write(f"ATOM  {serial:5d} {nm} D{b}  {'AB'[ci]}{resid:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00\n")
                    serial += 1
                resid += 1
            f.write("TER\n")
        f.write("END\n")


def run_tleap(outdir, n_pairs, buffer_a, amberhome):
    salt_line = f"addIonsRand mol Na+ {n_pairs} Cl- {n_pairs}\n" if n_pairs else ""
    script = f"""source leaprc.DNA.OL21
source leaprc.water.opc
mol = loadpdb A.pdb
solvateOct mol OPCBOX {buffer_a}
addIonsRand mol Na+ 0
{salt_line}saveamberparm mol A.prmtop A.inpcrd
molA0 = loadpdb A.pdb
saveamberparm molA0 A0.prmtop A0.inpcrd
molB = loadpdb B.pdb
saveamberparm molB B.prmtop B.inpcrd
quit
"""
    open(os.path.join(outdir, "leap.in"), "w").write(script)
    env = dict(os.environ, AMBERHOME=amberhome, PATH=os.path.join(amberhome, "bin") + ":" + os.environ["PATH"])
    r = subprocess.run(["tleap", "-f", "leap.in"], cwd=outdir, env=env, capture_output=True, text=True)
    open(os.path.join(outdir, "leap.out"), "w").write(r.stdout + r.stderr)
    if not os.path.exists(os.path.join(outdir, "B.prmtop")):
        sys.exit("tleap failed:\n" + r.stdout[-3000:])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("spec", help="JSON: {name, kind, top, bottom, mut_strand, mut_pos, to, bulge_pos?}")
    ap.add_argument("outdir")
    ap.add_argument("--template", required=True, help="1BNA.pdb")
    ap.add_argument("--buffer", type=float, default=10.0, help="溶媒層の厚さ (A)")
    ap.add_argument("--salt", type=float, default=1.0, help="NaCl (M)")
    a = ap.parse_args()
    spec = json.load(open(a.spec))
    os.makedirs(a.outdir, exist_ok=True)
    tmpl = load_template(a.template)
    top, bottom = spec["top"], spec.get("bottom")
    single = spec["kind"] == "ss"

    def mutate(seq, pos, to):
        return seq[:pos] + to + seq[pos + 1:]

    # bulge_pos: 鎖1 の塩基を抜く (鎖2 がバルジ)。skip_bottom: 鎖2 の塩基を抜く (鎖1 がバルジ)
    kw = dict(single=single, skip_top=spec.get("bulge_pos"), skip_bottom=spec.get("skip_bottom"))
    ca = build(top, bottom, tmpl, **kw)
    if spec["mut_strand"] == 1:
        cb = build(mutate(top, spec["mut_pos"], spec["to"]), bottom, tmpl, **kw)
    else:
        cb = build(top, mutate(bottom, spec["mut_pos"], spec["to"]), tmpl, **kw)
    write_pdb(ca, os.path.join(a.outdir, "A.pdb"))
    write_pdb(cb, os.path.join(a.outdir, "B.pdb"))
    amberhome = os.path.dirname(os.path.dirname(sys.executable))
    # 1回目は水分子数を数えるだけ、2回目で目的の塩濃度にする
    run_tleap(a.outdir, 0, a.buffer, amberhome)
    import parmed
    p = parmed.load_file(os.path.join(a.outdir, "A.prmtop"))
    n_wat = sum(r.name == "WAT" for r in p.residues)
    n_pairs = int(round(a.salt * n_wat * 0.0181))
    run_tleap(a.outdir, n_pairs, a.buffer, amberhome)
    # 変異残基の通し番号 (0始まり、溶質の先頭から)
    n1 = len(ca[0])
    res = spec["mut_pos"] if spec["mut_strand"] == 1 else n1 + spec["mut_pos"]
    if spec["mut_strand"] == 1 and spec.get("bulge_pos") is not None and spec["mut_pos"] > spec["bulge_pos"]:
        res -= 1
    if spec["mut_strand"] == 2 and spec.get("skip_bottom") is not None:
        if spec["mut_pos"] > len(top) - 1 - spec["skip_bottom"]:
            res -= 1
    meta = dict(spec, mut_residue=res, n_strand1=n1, n_strand2=0 if single else len(ca[1]),
                n_water=n_wat, n_salt=n_pairs, salt_M=a.salt)
    json.dump(meta, open(os.path.join(a.outdir, "meta.json"), "w"), indent=1)
    print(json.dumps(meta))


if __name__ == "__main__":
    main()
