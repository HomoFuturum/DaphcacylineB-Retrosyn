"""Close the IMDA from every ReagentA conformer and compare the product
stereochemistry with the drawn ProductA (canonical isomeric SMILES)."""
import sys
from pathlib import Path

from rdkit import Chem

sys.path.insert(0, r"E:\RetrosynthesisContest\DA\conformers")
import cdxml_to_mol

HERE = Path(r"E:\RetrosynthesisContest\DA\conformers")
C0, C1, C2, C3 = 0, 1, 2, 3
N30, C31 = 30, 31

prod_ref = Chem.RemoveHs(cdxml_to_mol.build(
    r"E:\RetrosynthesisContest\DA\ProductA.cdxml", with_nap=True)[0])
target = Chem.MolToSmiles(prod_ref)
print("target product SMILES:\n ", target)


def closed(mol):
    heavy = Chem.RemoveHs(Chem.Mol(mol))
    rw = Chem.RWMol(heavy)
    rw.GetBondBetweenAtoms(C0, C1).SetBondType(Chem.BondType.SINGLE)
    rw.GetBondBetweenAtoms(C1, C2).SetBondType(Chem.BondType.DOUBLE)
    rw.GetBondBetweenAtoms(C2, C3).SetBondType(Chem.BondType.SINGLE)
    rw.GetBondBetweenAtoms(N30, C31).SetBondType(Chem.BondType.SINGLE)
    rw.AddBond(C0, N30, Chem.BondType.SINGLE)
    rw.AddBond(C3, C31, Chem.BondType.SINGLE)
    p = rw.GetMol()
    Chem.SanitizeMol(p)
    Chem.AssignStereochemistryFrom3D(p, 0, replaceExistingTags=True)
    return p


mols = [m for m in Chem.SDMolSupplier(str(HERE / "results_final" / "ReagentA_conformers.sdf"), removeHs=False)]
hits, smis = [], []
for k, m in enumerate(mols, 1):
    p = closed(m)
    s = Chem.MolToSmiles(p)
    smis.append(s)
    if s == target:
        hits.append(k)

print(f"\nconformers giving the drawn product: {len(hits)} {hits[:20]}")
from collections import Counter

for s, n in Counter(smis).most_common(6):
    print(f"  {n:3d}x  {s}")
