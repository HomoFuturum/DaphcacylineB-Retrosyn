"""Merge the conformer ensembles of the independent search runs, de-duplicate
with a heavy-atom RMSD criterion and write the final ranked ensemble."""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from rdkit import Chem

from run_search import greedy_unique, rmsd_matrix, write_xyz

HERE = Path(__file__).resolve().parent
RUNS = [HERE / "results_run1" / "ReagentA_conformers.sdf",
        HERE / "results" / "ReagentA_conformers.sdf"]
OUT = HERE / "results_final"
RMSD_CUTOFF = 0.35
KCAL = 627.509474


def load(files):
    template, confs, energies = None, [], []
    for f in files:
        for m in Chem.SDMolSupplier(str(f), removeHs=False, sanitize=True):
            if m is None:
                continue
            if template is None:
                template = Chem.Mol(m)
                template.RemoveAllConformers()
            assert m.GetNumAtoms() == template.GetNumAtoms()
            confs.append(Chem.Conformer(m.GetConformer(0)))
            energies.append(float(m.GetProp("GFN2_energy_Eh")))
    for conf in confs:
        template.AddConformer(conf, assignId=True)
    return template, np.array(energies) * KCAL


def main():
    mol, e_abs = load(RUNS)
    e = e_abs - e_abs.min()
    print(f"merged {len(e)} GFN2-optimised conformers, "
          f"energy range 0.00 .. {e.max():.2f} kcal/mol")

    d = rmsd_matrix(mol)
    uniq = greedy_unique(e, d, RMSD_CUTOFF)
    print(f"{len(uniq)} unique conformers at {RMSD_CUTOFF} A heavy-atom RMSD")

    OUT.mkdir(exist_ok=True)
    kt = 0.0019872043 * 298.15
    pop = np.exp(-e[uniq] / kt)
    pop /= pop.sum()

    w = Chem.SDWriter(str(OUT / "ReagentA_conformers.sdf"))
    for rank, i in enumerate(uniq, 1):
        m = Chem.Mol(mol)
        m.RemoveAllConformers()
        m.AddConformer(mol.GetConformer(i), assignId=True)
        m.SetProp("_Name", f"ReagentA_conf{rank:03d}")
        m.SetProp("GFN2_energy_Eh", f"{e_abs[i] / KCAL:.8f}")
        m.SetProp("rel_energy_kcal", f"{e[i]:.3f}")
        m.SetProp("boltzmann_298K", f"{pop[rank - 1]:.4f}")
        w.write(m)
    w.close()

    with open(OUT / "energies.csv", "w", newline="") as f:
        cw = csv.writer(f)
        cw.writerow(["rank", "rel_energy_kcal", "rel_energy_kJ", "boltzmann_298K"])
        for rank, (i, p) in enumerate(zip(uniq, pop), 1):
            cw.writerow([rank, f"{e[i]:.3f}", f"{e[i] * 4.184:.2f}", f"{p:.4f}"])

    write_xyz(mol, uniq[0], OUT / "ReagentA_lowest.xyz")
    print(f"within 1 kcal/mol: {(e[uniq] <= 1).sum()}, "
          f"2 kcal/mol: {(e[uniq] <= 2).sum()}, "
          f"3 kcal/mol: {(e[uniq] <= 3).sum()}")
    for rank, (i, p) in enumerate(zip(uniq[:15], pop[:15]), 1):
        print(f"  {rank:3d}  {e[i]:6.2f} kcal/mol  {p * 100:5.1f} %")


if __name__ == "__main__":
    main()
