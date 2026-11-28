"""Compare CIP labels of ReagentA and ProductA at shared stereocentres."""
import sys

from rdkit import Chem

sys.path.insert(0, r"E:\RetrosynthesisContest\DA\conformers")
import cdxml_to_mol

ROOT = r"E:\RetrosynthesisContest\DA"
reac = Chem.RemoveHs(cdxml_to_mol.build(ROOT + r"\ReagentA.cdxml", with_nap=True)[0])
prod = Chem.RemoveHs(cdxml_to_mol.build(ROOT + r"\ProductA.cdxml", with_nap=True)[0])

Chem.AssignStereochemistryFrom3D(reac, 0, replaceExistingTags=True)
rc = dict(Chem.FindMolChiralCenters(reac, includeUnassigned=True, useLegacyImplementation=False))
pc = dict(Chem.FindMolChiralCenters(prod, includeUnassigned=True, useLegacyImplementation=False))
print("reactant:", sorted(rc.items()))
print("product :", sorted(pc.items()))
print("\ncomparison on common centres:")
for i in sorted(set(rc) & set(pc)):
    flag = "OK " if rc[i] == pc[i] else "DIFF"
    print(f"  atom {i:2d}: reactant {rc[i]}  product {pc[i]}   {flag}")
print("new in product:", sorted(set(pc) - set(rc)))
