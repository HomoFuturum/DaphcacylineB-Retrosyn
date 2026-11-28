#!/usr/bin/env python
"""Build a Gaussian input (.gjf) from DaphcalycineB1.mol, preserving atom order."""
import sys

mol_path = r"E:\RetrosynthesisContest\DaphcalycineB1.mol"
gjf_path = r"E:\RetrosynthesisContest\DaphcalycineB1_opt.gjf"

with open(mol_path) as f:
    lines = f.read().splitlines()

# V2000 counts line is line index 3 (4th line)
counts = lines[3]
natoms = int(counts[0:3])
nbonds = int(counts[3:6])

atom_lines = lines[4:4 + natoms]

coords = []
for ln in atom_lines:
    x = float(ln[0:10])
    y = float(ln[10:20])
    z = float(ln[20:30])
    el = ln[31:34].strip()
    coords.append((el, x, y, z))

# sanity: element tally
from collections import Counter
tally = Counter(c[0] for c in coords)
sys.stderr.write("natoms=%d nbonds=%d tally=%s\n" % (natoms, nbonds, dict(tally)))

route = "#p B3LYP/6-31G(d) Opt"
with open(gjf_path, "w") as f:
    f.write("%chk=DaphcalycineB1_opt.chk\n")
    f.write("%nprocshared=16\n")
    f.write("%mem=16GB\n")
    f.write(route + "\n\n")
    f.write("DaphcalycineB1 gas-phase geometry optimization (B3LYP/6-31G(d))\n\n")
    f.write("0 1\n")
    for el, x, y, z in coords:
        f.write("%-2s  %14.8f %14.8f %14.8f\n" % (el, x, y, z))
    f.write("\n")

sys.stderr.write("wrote %s\n" % gjf_path)
