"""Metrics for the ORCA-optimised pre-TS structures (d = 3.0 A stage)."""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

HERE = Path(__file__).resolve().parent
SDF = HERE.parent / "conformers" / "results_final" / "ReagentA_conformers.sdf"
RUNS = HERE / "runs"
E_RE = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")

pH, pC, pN, pI, pS = 0, 3, 33, 34, 21


def unit(v):
    return v / np.linalg.norm(v)


def load_xyz(path):
    L = Path(path).read_text().splitlines()
    return np.array([[float(x) for x in l.split()[1:4]] for l in L[2:2 + int(L[0])]])


def main():
    tmpl = next(iter(Chem.SDMolSupplier(str(SDF), removeHs=False)))
    print(f"{'cand':8s} {'E(XTB2)':>12s} {'rel':>5s} {'d1':>5s} {'d2':>5s} {'tors':>6s} "
          f"{'plane':>5s} {'appr':>5s} {'face':>5s} {'C592':>5s} {'C595':>5s}")
    emin = None
    rows = []
    for d in sorted(RUNS.glob("preTS_*_d3.0")):
        name = d.name.split("_d")[0]
        xyz = d / f"{name}.xyz"
        txt = (d / "console.txt").read_text(errors="ignore")
        e = float(E_RE.findall(txt)[-1])
        emin = e if emin is None else min(emin, e)
        p = load_xyz(xyz)
        m = Chem.Mol(tmpl)
        m.RemoveAllConformers()
        conf = Chem.Conformer(m.GetNumAtoms())
        for i in range(m.GetNumAtoms()):
            conf.SetAtomPosition(i, p[i].tolist())
        m.AddConformer(conf, assignId=True)
        d1 = np.linalg.norm(p[pH] - p[pN])
        d2 = np.linalg.norm(p[pC] - p[pI])
        t = rdMolTransforms.GetDihedralDeg(m.GetConformer(), 0, 1, 2, 3)
        n = unit(np.cross(p[1] - p[0], p[3] - p[0]))
        ni = unit(np.cross(p[pS] - p[pN], p[pI] - p[pN]))
        plane = np.degrees(np.arccos(min(1, abs(n @ ni))))
        appr = max(np.degrees(np.arccos(min(1, abs(unit(p[pN] - p[pH]) @ n)))),
                   np.degrees(np.arccos(min(1, abs(unit(p[pI] - p[pC]) @ n)))))
        face = np.sign(n @ (p[pI] - p[pH])) == np.sign(n @ (p[pN] - p[pH]))
        n0, n3 = new_centres(m)
        rows.append((name, e, d1, d2, t, plane, appr, face, n0, n3, xyz))
    for r in rows:
        name, e, d1, d2, t, plane, appr, face, n0, n3, _ = r
        print(f"{name:8s} {e:12.5f} {627.5095*(e-emin):5.1f} {d1:5.2f} {d2:5.2f} {t:6.1f} "
              f"{plane:5.1f} {appr:5.1f} {str(face):>5s} {n0:>5s} {n3:>5s}")

    out = HERE / "preTS_optimised"
    out.mkdir(exist_ok=True)
    for r in rows:
        dst = out / f"{r[0]}_xtb2.xyz"
        dst.write_text(Path(r[-1]).read_text())
    print("copied final geometries to", out)


def new_centres(mol):
    rw = Chem.RWMol(Chem.RemoveHs(Chem.Mol(mol)))
    k0, k1, k2, k3, kn, ki = 0, 1, 2, 3, 30, 31
    rw.GetBondBetweenAtoms(k0, k1).SetBondType(Chem.BondType.SINGLE)
    rw.GetBondBetweenAtoms(k1, k2).SetBondType(Chem.BondType.DOUBLE)
    rw.GetBondBetweenAtoms(k2, k3).SetBondType(Chem.BondType.SINGLE)
    rw.GetBondBetweenAtoms(kn, ki).SetBondType(Chem.BondType.SINGLE)
    rw.AddBond(k0, kn, Chem.BondType.SINGLE)
    rw.AddBond(k3, ki, Chem.BondType.SINGLE)
    p = rw.GetMol()
    Chem.SanitizeMol(p)
    Chem.AssignStereochemistryFrom3D(p, 0, replaceExistingTags=True)
    c = dict(Chem.FindMolChiralCenters(p, includeUnassigned=True, useLegacyImplementation=False))
    return c.get(k0, "-"), c.get(k3, "-")


if __name__ == "__main__":
    main()

