"""Search for folded conformers that approach the diene from the opposite face.

Generates an ETKDG ensemble, keeps conformers with both forming atoms close and
s-cis, then labels the diastereomer that bond closure would give. The drawn
(same-face) product is (C592 R, C595 S); the opposite-face product is
(C592 S, C595 R).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "conformers"))
import screen_imda as si

RDLogger.DisableLog("rdApp.*")
SDF = HERE.parent / "conformers" / "results_final" / "ReagentA_conformers.sdf"
N_CONF = 4000


def main():
    m = Chem.Mol(next(iter(Chem.SDMolSupplier(str(SDF), removeHs=False))))
    m = Chem.AddHs(Chem.Mol(m), addCoords=False) if m.GetNumAtoms() == 44 else Chem.Mol(m)
    m.RemoveAllConformers()
    ps = AllChem.ETKDGv3()
    ps.useRandomCoords = True
    ps.randomSeed = 0xF00D
    ps.pruneRmsThresh = 0.5
    ps.numThreads = 0
    ids = list(AllChem.EmbedMultipleConfs(m, N_CONF, ps))
    print("embedded", len(ids))

    im = si.idx_map(m)
    cands = []
    for cid in ids:
        conf = m.GetConformer(cid)
        p = conf.GetPositions()
        c0, c3 = im[0], im[3]
        n, cim = im[30], im[31]
        d1 = np.linalg.norm(p[c0] - p[n])
        d2 = np.linalg.norm(p[c3] - p[cim])
        if max(d1, d2) > 5.0:
            continue
        t = Chem.Mol(m)
        t.RemoveAllConformers()
        t.AddConformer(Chem.Conformer(m.GetConformer(cid)), assignId=True)
        met = si.metrics(t, im)
        if abs(met["diene_tors"]) > 90:
            continue
        n0, n3 = si.new_centres(t)
        cands.append((cid, met, n0, n3, d1, d2))
    print("close + s-cis:", len(cands))
    other = [c for c in cands if (c[2], c[3]) == ("S", "R")]
    same = [c for c in cands if (c[2], c[3]) == ("R", "S")]
    print("opposite-face (S,R):", len(other), " same-face (R,S):", len(same))
    other.sort(key=lambda c: (c[1]["dmax"], c[1]["plane_angle"]))
    print(" cid    d1    d2  plane  tors   approach face")
    for cid, met, n0, n3, d1, d2 in other[:10]:
        print(f"{cid:5d} {d1:5.2f} {d2:5.2f} {met['plane_angle']:6.1f} "
              f"{met['diene_tors']:6.1f} {met['approach']:7.1f} {met['same_face']}")
    if other:
        out = HERE / "otherface" / "opposite_candidates.sdf"
        out.parent.mkdir(exist_ok=True)
        w = Chem.SDWriter(str(out))
        for cid, *_ in other[:10]:
            w.write(Chem.Mol(m, confId=cid), confId=0)
        w.close()
        print("wrote", out)


if __name__ == "__main__":
    main()
