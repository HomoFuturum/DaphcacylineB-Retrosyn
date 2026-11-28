"""Screen ReagentA conformers for IMDA pre-organisation (geometric criteria).

Heavy-atom numbering (see map_product.py):
  diene C0=C1-C2=C3, imine N30=C31, new bonds C0-N30 and C3-C31,
  C20 is the CH2 attached to the imine N.
The screened molecules contain all hydrogens, so heavy indices are mapped to
the full-molecule indices first.
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

HERE = Path(__file__).resolve().parent
SDF = HERE / "results_final" / "ReagentA_conformers.sdf"

H_C0, H_C1, H_C2, H_C3 = 0, 1, 2, 3
H_N, H_Cim, H_Nsub = 30, 31, 20
TARGET = ("R", "S")


def unit(v):
    return v / np.linalg.norm(v)


def idx_map(mol):
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    return {k: heavy[k] for k in (H_C0, H_C1, H_C2, H_C3, H_N, H_Cim, H_Nsub)}


def metrics(mol, im):
    p = mol.GetConformer().GetPositions()
    c0, c1, c2, c3 = (im[k] for k in (H_C0, H_C1, H_C2, H_C3))
    n_at, cim, nsub = im[H_N], im[H_Cim], im[H_Nsub]
    d1 = np.linalg.norm(p[c0] - p[n_at])
    d2 = np.linalg.norm(p[c3] - p[cim])
    n = unit(np.cross(p[c1] - p[c0], p[c3] - p[c0]))
    a1 = np.degrees(np.arccos(min(1.0, abs(unit(p[n_at] - p[c0]) @ n))))
    a2 = np.degrees(np.arccos(min(1.0, abs(unit(p[cim] - p[c3]) @ n))))
    ni = unit(np.cross(p[nsub] - p[n_at], p[cim] - p[n_at]))
    plane = np.degrees(np.arccos(np.clip(abs(n @ ni), 0, 1)))
    tors = rdMolTransforms.GetDihedralDeg(mol.GetConformer(), c0, c1, c2, c3)
    face = np.sign(n @ (p[cim] - p[c0])) == np.sign(n @ (p[n_at] - p[c0]))
    return dict(d1=d1, d2=d2, dmax=max(d1, d2), approach=max(a1, a2),
                plane_angle=plane, diene_tors=tors, same_face=bool(face))


def new_centres(mol):
    heavy = Chem.RemoveHs(Chem.Mol(mol))
    rw = Chem.RWMol(heavy)
    rw.GetBondBetweenAtoms(H_C0, H_C1).SetBondType(Chem.BondType.SINGLE)
    rw.GetBondBetweenAtoms(H_C1, H_C2).SetBondType(Chem.BondType.DOUBLE)
    rw.GetBondBetweenAtoms(H_C2, H_C3).SetBondType(Chem.BondType.SINGLE)
    rw.GetBondBetweenAtoms(H_N, H_Cim).SetBondType(Chem.BondType.SINGLE)
    rw.AddBond(H_C0, H_N, Chem.BondType.SINGLE)
    rw.AddBond(H_C3, H_Cim, Chem.BondType.SINGLE)
    p = rw.GetMol()
    Chem.SanitizeMol(p)
    Chem.AssignStereochemistryFrom3D(p, 0, replaceExistingTags=True)
    c = dict(Chem.FindMolChiralCenters(p, includeUnassigned=True, useLegacyImplementation=False))
    return c.get(H_C0, "-"), c.get(H_C3, "-")


def main():
    mols = [m for m in Chem.SDMolSupplier(str(SDF), removeHs=False)]
    im = idx_map(mols[0])
    rows = []
    for k, m in enumerate(mols, 1):
        r = metrics(m, im)
        n0, n3 = new_centres(m)
        r.update(rank=k, energy=float(m.GetProp("rel_energy_kcal")),
                 new0=n0, new3=n3, target=(n0, n3) == TARGET,
                 s_cis=abs(r["diene_tors"]) < 60)
        rows.append(r)

    with open(HERE / "imda_screening.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.3f}" if isinstance(v, float) else v) for k, v in r.items()})

    dm = np.array([r["dmax"] for r in rows if r["same_face"]])
    print("dmax percentiles (same-face):",
          {q: round(float(np.percentile(dm, q)), 2) for q in (0, 1, 5, 10, 25, 50)})

    strict = [r for r in rows if r["same_face"] and r["dmax"] < 4.2
              and r["approach"] < 50 and r["plane_angle"] < 45 and abs(r["diene_tors"]) < 60]
    strict.sort(key=lambda r: r["dmax"])
    print(f"\nstrict filter: {len(strict)}")
    print(" rank   E     d1    d2  approach plane   tors  new   target")
    for r in strict[:15]:
        print(f" {r['rank']:4d} {r['energy']:6.2f} {r['d1']:5.2f} {r['d2']:5.2f} "
              f"{r['approach']:7.1f} {r['plane_angle']:6.1f} {r['diene_tors']:6.1f}  "
              f"{r['new0']}/{r['new3']}  {r['target']}")

    relaxed = [r for r in rows if r["same_face"] and r["dmax"] < 5.0 and r["approach"] < 60]
    relaxed.sort(key=lambda r: (not r["target"], r["dmax"]))
    print("\nrelaxed filter, product-directed first:")
    print(" rank   E     d1    d2  approach plane   tors  new   s-cis target")
    for r in relaxed[:14]:
        print(f" {r['rank']:4d} {r['energy']:6.2f} {r['d1']:5.2f} {r['d2']:5.2f} "
              f"{r['approach']:7.1f} {r['plane_angle']:6.1f} {r['diene_tors']:6.1f}  "
              f"{r['new0']}/{r['new3']}  {r['s_cis']}  {r['target']}")


if __name__ == "__main__":
    main()
