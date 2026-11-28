"""Force the opposite-face (C592 S / C595 R) conformers to react and see what happens.

Takes the (S,R) conformers of the GFN2 ensemble (they are all extended: the
imine is perpendicular and 4-6 A away), shrinks the two forming distances with
constrained XTB2 optimisations, and reports the diastereomer that the geometry
collapses to at each stage.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "conformers"))
import screen_imda as si

ORCA = r"E:\Program\Orca\orca.exe"
SDF = HERE.parent / "conformers" / "results_final" / "ReagentA_conformers.sdf"
OUT = HERE / "otherface" / "forced"
RANKS = [197]
DISTANCES = [3.0, 2.6]


def mol_from_rank(rank: int):
    sup = Chem.SDMolSupplier(str(SDF), removeHs=False)
    for k, m in enumerate(sup, 1):
        if k == rank:
            return Chem.Mol(m)
    raise KeyError(rank)


def write_input(job: Path, m: Chem.Mol, d: float):
    job.mkdir(parents=True, exist_ok=True)
    p = m.GetConformer().GetPositions()
    with open(job / "x.inp", "w") as f:
        f.write("! XTB2 OPT\n%maxcore 2000\n%geom\n  Constraints\n")
        f.write(f"    {{B 0 33 {d:.2f} C}}\n    {{B 3 34 {d:.2f} C}}\n  end\nend\n")
        f.write("* xyz 0 1\n")
        for a, xyz in zip(m.GetAtoms(), p):
            f.write(f"{a.GetSymbol():<3s}{xyz[0]:14.8f}{xyz[1]:14.8f}{xyz[2]:14.8f}\n")
        f.write("*\n")


def energy(console: Path):
    e = None
    for line in console.read_text(errors="ignore").splitlines():
        if "FINAL SINGLE POINT ENERGY" in line:
            e = float(line.split()[-1])
    return e


def main():
    for rank in RANKS:
        m = mol_from_rank(rank)
        pos = m.GetConformer().GetPositions().copy()
        prev = None
        for d in DISTANCES:
            job = OUT / f"rank{rank}" / f"d{d:.1f}"
            if prev is not None:
                m = prev
            write_input(job, m, d)
            subprocess.run(f'"{ORCA}" x.inp > console.txt 2>&1', shell=True,
                           cwd=job, check=False)
            e = energy(job / "console.txt")
            xyz = job / "x.xyz"
            if not xyz.exists():
                print(f"rank{rank} d={d:.1f} FAILED")
                prev = None
                break
            L = xyz.read_text().splitlines()
            n = int(L[0])
            p = np.array([[float(x) for x in l.split()[1:4]] for l in L[2:2 + n]])
            t = Chem.Mol(m)
            t.RemoveAllConformers()
            conf = Chem.Conformer(t.GetNumAtoms())
            for i in range(t.GetNumAtoms()):
                conf.SetAtomPosition(i, p[i].tolist())
            t.AddConformer(conf, assignId=True)
            im = si.idx_map(t)
            met = si.metrics(t, im)
            n0, n3 = si.new_centres(t)
            print(f"rank{rank} d={d:.1f}  E={e:.6f}  new={n0}/{n3}  "
                  f"d1={met['d1']:.2f} d2={met['d2']:.2f} plane={met['plane_angle']:5.1f} "
                  f"face={met['same_face']}")
            prev = t
            if (n0, n3) == ("R", "S"):
                print(f"   -> collapsed to the drawn (same-face) diastereomer at d={d:.1f}")


if __name__ == "__main__":
    main()




