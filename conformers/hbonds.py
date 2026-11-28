import numpy as np
from rdkit import Chem

mols = [m for m in Chem.SDMolSupplier(r"E:\RetrosynthesisContest\DA\conformers\results_final\ReagentA_conformers.sdf", removeHs=False)]
for k, m in enumerate(mols[:6]):
    conf = m.GetConformer()
    pos = conf.GetPositions()
    donor_o = next(a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "O" and any(n.GetSymbol() == "H" for n in a.GetNeighbors()))
    oh_h = next(n.GetIdx() for n in m.GetAtomWithIdx(donor_o).GetNeighbors() if n.GetSymbol() == "H")
    best = []
    for a in m.GetAtoms():
        if a.GetSymbol() in ("O", "N") and a.GetIdx() != donor_o:
            d = np.linalg.norm(pos[oh_h] - pos[a.GetIdx()])
            best.append((d, a.GetSymbol(), a.GetIdx()))
    best.sort()
    print(f"conf{k+1:02d} {float(m.GetProp('rel_energy_kcal')):5.2f} kcal/mol  "
          f"O-H...X: " + ", ".join(f"{s}{i} {d:.2f} A" for d, s, i in best[:3]))
