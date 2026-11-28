"""Build a 3D model of ProductA (drawn product) and write it for ORCA."""
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

sys.path.insert(0, r"E:\RetrosynthesisContest\DA\conformers")
import cdxml_to_mol

HERE = Path(__file__).resolve().parent
OUT = HERE / "product3d"
OUT.mkdir(exist_ok=True)

mol = Chem.AddHs(cdxml_to_mol.build(r"E:\RetrosynthesisContest\DA\ProductA.cdxml", with_nap=True)[0])
print("atoms", mol.GetNumAtoms(), Chem.MolToSmiles(Chem.RemoveHs(mol)))
params = AllChem.ETKDGv3()
params.randomSeed = 7
params.numThreads = 0
params.pruneRmsThresh = 0.5
params.useMacrocycleTorsions = True
params.useSmallRingTorsions = True
params.enforceChirality = True
params.maxIterations = 2000
ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=40, params=params))
print("embedded", len(ids))
res = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=2000, numThreads=0)
energies = [(e, cid) for (conv, e), cid in zip(res, ids)]
energies.sort()
print("lowest MMFF:", energies[0])
best = energies[0][1]
conf = mol.GetConformer(best)
L = [str(mol.GetNumAtoms()), "ProductA MMFF"]
for a in mol.GetAtoms():
    q = conf.GetAtomPosition(a.GetIdx())
    L.append(f"{a.GetSymbol():2s} {q.x:14.8f} {q.y:14.8f} {q.z:14.8f}")
(OUT / "productA_start.xyz").write_text("\n".join(L) + "\n")

p = conf.GetPositions()
h = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
print("d(C592-N671)=%.2f  d(C595-C679)=%.2f" % (
    np.linalg.norm(p[0] - p[33]), np.linalg.norm(p[3] - p[34])))
print("wrote", OUT / "productA_start.xyz")
