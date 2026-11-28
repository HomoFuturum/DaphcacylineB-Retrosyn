from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

mols = [m for m in Chem.SDMolSupplier(r"E:\RetrosynthesisContest\DA\conformers\results_final\ReagentA_conformers.sdf", removeHs=False)]
e = [float(m.GetProp("rel_energy_kcal")) for m in mols]
m0 = mols[0]
pat = Chem.MolFromSmarts("[!$(*#*)&!D1]-!@[!$(*#*)&!D1]")
bonds = m0.GetSubstructMatches(pat)
print("rotatable bonds:", len(bonds))
labels = []
for i, j in bonds:
    ai, aj = m0.GetAtomWithIdx(i), m0.GetAtomWithIdx(j)
    n_i = [n.GetIdx() for n in ai.GetNeighbors() if n.GetIdx() != j]
    n_j = [n.GetIdx() for n in aj.GetNeighbors() if n.GetIdx() != i]
    if not n_i or not n_j:
        continue
    a, d = n_i[0], n_j[0]
    labels.append((i, j, a, d, f"{ai.GetSymbol()}{i}-{aj.GetSymbol()}{j}"))
print(f"{'torsion':16s}" + "".join(f"{k+1:>5d}" for k in range(min(8, len(mols)))))
for i, j, a, d, lab in labels:
    vals = []
    for m in mols[:8]:
        try:
            vals.append(rdMolTransforms.GetDihedralDeg(m.GetConformer(), a, i, j, d))
        except Exception:
            vals.append(np.nan)
    print(f"{lab:16s}" + "".join(f"{v:5.0f}" for v in vals))
print("energies        " + "".join(f"{x:5.1f}" for x in e[:8]))
