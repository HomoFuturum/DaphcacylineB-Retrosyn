"""Explore the opposite-face approach by swinging the tether about C6-C11.

Starts from the same-face pre-TS (preTS_03, d1 = d2 = 3.0 A), rotates the
imine/tether fragment about the C6-C11 bond, then re-optimises with the two
forming distances constrained. Reports the face flag and the CIP labels of the
closed product so opposite-face rotamers can be identified.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Geometry import Point3D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "conformers"))
import screen_imda as si

ORCA = r"E:\Program\Orca\orca.exe"
SDF = HERE.parent / "conformers" / "results_final" / "ReagentA_conformers.sdf"
START = HERE / "preTS_optimised" / "preTS_03_xtb2.xyz"
OUT = HERE / "otherface"
ANGLES = [90, 120, 150, 180, -120]


def load(xyz: Path):
    L = xyz.read_text().splitlines()
    n = int(L[0])
    p = np.array([[float(x) for x in l.split()[1:4]] for l in L[2:2 + n]])
    m = Chem.Mol(next(iter(Chem.SDMolSupplier(str(SDF), removeHs=False))))
    m.RemoveAllConformers()
    conf = Chem.Conformer(m.GetNumAtoms())
    for i in range(m.GetNumAtoms()):
        conf.SetAtomPosition(i, Point3D(*p[i]))
    m.AddConformer(conf, assignId=True)
    return m, p


def rodrigues(p, axis, origin, ang):
    axis = axis / np.linalg.norm(axis)
    a = np.radians(ang)
    q = p - origin
    return (q * np.cos(a) + np.cross(axis, q) * np.sin(a)
            + np.outer(q @ axis, axis) * (1 - np.cos(a))) + origin


def fragment(mol, start, avoid):
    seen = {avoid}
    stack = [start]
    out = []
    while stack:
        a = stack.pop()
        if a in seen:
            continue
        seen.add(a)
        out.append(a)
        for nb in mol.GetAtomWithIdx(a).GetNeighbors():
            stack.append(nb.GetIdx())
    return out


def write_xyz(path, atoms, pos):
    with open(path, "w") as f:
        f.write(f"{len(atoms)}\n\n")
        for s, p in zip(atoms, pos):
            f.write(f"{s:<3s}{p[0]:14.8f}{p[1]:14.8f}{p[2]:14.8f}\n")


def write_input(job, atoms, pos, d=3.0):
    job.mkdir(parents=True, exist_ok=True)
    with open(job / "x.inp", "w") as f:
        f.write("! XTB2 OPT\n%maxcore 2000\n%geom\n  Constraints\n")
        f.write(f"    {{B 0 33 {d:.2f} C}}\n    {{B 3 34 {d:.2f} C}}\n  end\nend\n")
        f.write("* xyz 0 1\n")
        for s, p in zip(atoms, pos):
            f.write(f"{s:<3s}{p[0]:14.8f}{p[1]:14.8f}{p[2]:14.8f}\n")
        f.write("*\n")


def energy(console: Path):
    e = None
    for line in console.read_text(errors="ignore").splitlines():
        if "FINAL SINGLE POINT ENERGY" in line:
            e = float(line.split()[-1])
    return e


def analyse(xyz: Path):
    m, _ = load(xyz)
    im = si.idx_map(m)
    met = si.metrics(m, im)
    n0, n3 = si.new_centres(m)
    return met, n0, n3


def main():
    m0, p0 = load(START)
    h2f = [a.GetIdx() for a in m0.GetAtoms() if a.GetAtomicNum() > 1]
    c6, c11, c14 = h2f[6], h2f[11], h2f[14]
    frag = fragment(m0, c14, c11)
    print(f"C6={c6} C11={c11} C14={c14} rotating {len(frag)} atoms")

    atoms = [a.GetSymbol() for a in m0.GetAtoms()]
    OUT.mkdir(exist_ok=True)
    for ang in ANGLES:
        job = OUT / f"rot{ang:+04d}" / "d3.0"
        pos = p0.copy()
        pos[frag] = rodrigues(p0[frag], p0[c11] - p0[c6], p0[c6], ang)
        write_input(job, atoms, pos)
        subprocess.run(f'"{ORCA}" x.inp > console.txt 2>&1', shell=True,
                       cwd=job, check=False)
        e = energy(job / "console.txt")
        xyz = job / "x.xyz"
        if not xyz.exists():
            print(f"{ang:+5d}  FAILED")
            continue
        met, n0, n3 = analyse(xyz)
        print(f"{ang:+5d}  E={e:.6f}  new={n0}/{n3}  d1={met['d1']:.2f} "
              f"d2={met['d2']:.2f} plane={met['plane_angle']:5.1f} "
              f"face={met['same_face']}")


if __name__ == "__main__":
    main()
