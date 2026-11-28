"""Map ProductA onto ReagentA and identify the bonds formed by the IMDA."""
import sys

from rdkit import Chem
from rdkit.Chem import rdFMCS, rdMolDescriptors

sys.path.insert(0, r"E:\RetrosynthesisContest\DA\conformers")
import cdxml_to_mol

ROOT = r"E:\RetrosynthesisContest\DA"


def heavy(path):
    mol = cdxml_to_mol.build(path, with_nap=True)[0]
    return Chem.RemoveHs(mol)


reac = heavy(ROOT + r"\ReagentA.cdxml")
prod = heavy(ROOT + r"\ProductA.cdxml")
print("reactant:", Chem.MolToSmiles(reac), rdMolDescriptors.CalcMolFormula(reac))
print("product :", Chem.MolToSmiles(prod), rdMolDescriptors.CalcMolFormula(prod))
print("atoms", reac.GetNumAtoms(), prod.GetNumAtoms())

mcs = rdFMCS.FindMCS(
    [reac, prod],
    atomCompare=rdFMCS.AtomCompare.CompareElements,
    bondCompare=rdFMCS.BondCompare.CompareAny,
    ringMatchesRingOnly=False,
    completeRingsOnly=False,
    timeout=180,
)
print("MCS atoms", mcs.numAtoms, "bonds", mcs.numBonds, "canceled", mcs.canceled)
q = Chem.MolFromSmarts(mcs.smartsString)
mr = reac.GetSubstructMatch(q)
mp = prod.GetSubstructMatch(q)
print("mapped", len(mr), len(mp))
assert len(mr) == len(mp) == reac.GetNumAtoms() == prod.GetNumAtoms(), "mapping incomplete"
p2r = dict(zip(mp, mr))
r2p = dict(zip(mr, mp))


def env(mol, idx):
    return "".join(
        f"{n.GetSymbol()}{idx}{'=' if mol.GetBondBetweenAtoms(idx, n.GetIdx()).GetBondTypeAsDouble() == 2 else '-'}"
        for n in mol.GetAtomWithIdx(idx).GetNeighbors()
    )


print("\nnew bonds in product (reactant numbering):")
new = []
for b in prod.GetBonds():
    i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
    ri, rj = p2r[i], p2r[j]
    if reac.GetBondBetweenAtoms(ri, rj) is None:
        new.append((ri, rj))
        print(f"  {env(reac, ri)}  --  {env(reac, rj)}   (reactant atoms {ri}, {rj})")

print("\nbond-order changes:")
for b in prod.GetBonds():
    i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
    rb = reac.GetBondBetweenAtoms(p2r[i], p2r[j])
    if rb is not None and rb.GetBondType() != b.GetBondType():
        print(f"  {p2r[i]}-{p2r[j]}: {rb.GetBondType()} -> {b.GetBondType()}")

print("\nproduct rings containing the new bonds:")
ri = Chem.GetSymmSSSR(prod)
for ring in ri:
    s = set(ring)
    if any(i in s and j in s for i, j in new):
        print("  ring", sorted(p2r[a] for a in s))

print("\nproduct stereocentres (reactant numbering):")
for idx, tag in Chem.FindMolChiralCenters(prod, includeUnassigned=True, useLegacyImplementation=False):
    print(f"  atom {p2r[idx]}: {tag}  (product atom {idx})")
