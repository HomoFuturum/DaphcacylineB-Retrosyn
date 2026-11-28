"""Build an RDKit molecule for ReagentA from DA/ReagentA.cdxml.

The CDXML stores a few superatom labels; "ONap" is the 2-naphthylmethyl (NAP)
ether protecting group, so it is expanded to -O-CH2-C10H7.
"""
from __future__ import annotations

import re
import xml.etree.ElementTree as ET

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ELEMENTS = {"1": "H", "6": "C", "7": "N", "8": "O", "9": "F", "15": "P", "16": "S", "17": "Cl", "35": "Br", "53": "I"}
WEDGE = {"WedgeBegin": 1, "WedgedHashBegin": 6}
SYMBOL = re.compile(r"^(Cl|Br|Si|Na|Li|Mg|Zn|Sn|B|C|N|O|P|S|F|I|H)")


def read_cdxml(path):
    root = ET.parse(path).getroot()
    atoms, bonds = [], []
    for frag in root.iter("fragment"):
        nodes = [n for n in frag if n.tag == "n"]
        if not nodes:
            continue
        for n in nodes:
            label = "".join(t.text or "" for t in n.iter("s")).strip()
            element = ELEMENTS.get(n.get("Element"))
            if element is None:
                m = SYMBOL.match(label)
                element = m.group(1) if m else "C"
            atoms.append(dict(id=n.get("id"), element=element, label=label,
                              x=float(n.get("p").split()[0]), y=float(n.get("p").split()[1]),
                              stereo=n.get("AS")))
        for b in frag:
            if b.tag == "b":
                bonds.append(dict(b=b.get("B"), e=b.get("E"),
                                  order=int(float(b.get("Order", 1))),
                                  stereo=WEDGE.get(b.get("Display"), 0)))
    return atoms, bonds


def molblock(atoms, bonds):
    idx = {a["id"]: i + 1 for i, a in enumerate(atoms)}
    lines = ["ReagentA", "  converted from CDXML", ""]
    lines.append(f"{len(atoms):3d}{len(bonds):3d}  0  0  0  0  0  0  0  0999 V2000")
    for a in atoms:
        # CDXML y grows downwards, molfile y grows upwards: flip to keep the
        # drawing's handedness when stereo is perceived from the wedges.
        lines.append(f"{a['x']:10.4f}{-a['y']:10.4f}{0.0:10.4f} {a['element']:<3s} 0  0  0  0  0  0  0  0  0  0  0  0")
    for b in bonds:
        lines.append(f"{idx[b['b']]:3d}{idx[b['e']]:3d}{b['order']:3d}{b['stereo']:3d}  0  0  0")
    lines.append("M  END")
    return "\n".join(lines) + "\n"


def expand_nap(mol, oxygen_idx):
    """Replace the hydroxyl H of the NAP oxygen with CH2-(2-naphthyl)."""
    nap = Chem.MolFromSmiles("Cc1ccc2ccccc2c1")
    rw = Chem.RWMol(Chem.CombineMols(mol, nap))
    off = mol.GetNumAtoms()
    o = rw.GetAtomWithIdx(oxygen_idx)
    o.SetNoImplicit(True)
    o.SetNumExplicitHs(0)
    rw.AddBond(oxygen_idx, off, Chem.BondType.SINGLE)
    rw.GetAtomWithIdx(off).SetNumExplicitHs(0)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out


def build(path, with_nap=True):
    atoms, bonds = read_cdxml(path)
    mol = Chem.MolFromMolBlock(molblock(atoms, bonds), removeHs=False, sanitize=True)
    if mol is None:
        raise RuntimeError("RDKit could not parse the generated mol block")
    if with_nap:
        o_idx = next(i for i, a in enumerate(atoms) if a["label"] == "ONap")
        mol = expand_nap(mol, o_idx)
    mol = Chem.AddHs(mol)
    return mol, atoms


if __name__ == "__main__":
    import sys

    mol, atoms = build(sys.argv[1] if len(sys.argv) > 1 else "DA/ReagentA.cdxml")
    print("atoms with H:", mol.GetNumAtoms())
    print("formula     :", rdMolDescriptors.CalcMolFormula(mol))
    print("smiles      :", Chem.MolToSmiles(Chem.RemoveHs(mol)))
    print("RDKit CIP   :", sorted(Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)))
    print("CDXML AS    :", sorted((i, a["stereo"]) for i, a in enumerate(atoms) if a["stereo"]))
    print("labels      :", [(a["id"], a["label"]) for a in atoms if a["label"]])
