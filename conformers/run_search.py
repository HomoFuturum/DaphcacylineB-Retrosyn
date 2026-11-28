"""Conformer search for ReagentA: ETKDG/MMFF sampling + GFN2-xTB refinement.

Usage:  python run_search.py --nconf 2000 --nkeep 40
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign
from rdkit.Chem.Draw import rdMolDraw2D

import cdxml_to_mol

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
XTB = Path(r"E:\Program\xtb-6.8.0\bin\xtb.exe")


def heavy_indices(mol):
    return [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]


def rmsd_matrix(mol):
    """Heavy-atom best-fit RMSD matrix (Angstrom) for all conformers."""
    heavy = Chem.RemoveHs(Chem.Mol(mol))
    n = heavy.GetNumConformers()
    d = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            d[i, j] = d[j, i] = rdMolAlign.GetBestRMS(heavy, heavy, i, j)
    return d


def greedy_unique(energies, dmat, cutoff):
    """Energy-ordered greedy picking: keep a structure if it is not a
    duplicate (RMSD < cutoff) of an already kept, lower-energy structure."""
    kept = []
    for i in np.argsort(energies):
        if all(dmat[i, j] >= cutoff for j in kept):
            kept.append(int(i))
    return kept


def embed(mol, nconf, seed=0xC0FFEE, threads=0):
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.numThreads = threads
    params.pruneRmsThresh = 0.2
    params.useSmallRingTorsions = True
    params.useMacrocycleTorsions = True
    params.enforceChirality = True
    ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=nconf, params=params))
    print(f"embedded {len(ids)} conformers")
    if not ids:
        raise RuntimeError("ETKDG embedding failed")
    res = AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=threads, maxIters=2000)
    energies = np.array([e for _, e in res])
    conv = sum(1 for ok, _ in res if ok == 0)
    print(f"MMFF optimised {conv}/{len(res)} to convergence")
    return mol, energies


def build_mol():
    mol, atoms = cdxml_to_mol.build(HERE.parent / "ReagentA.cdxml", with_nap=True)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol, atoms


def write_xyz(mol, cid, path):
    conf = mol.GetConformer(cid)
    lines = [f"{mol.GetNumAtoms()}", f"ReagentA conformer {cid}"]
    for a in mol.GetAtoms():
        p = conf.GetAtomPosition(a.GetIdx())
        lines.append(f"{a.GetSymbol():2s} {p.x:14.8f} {p.y:14.8f} {p.z:14.8f}")
    path.write_text("\n".join(lines) + "\n")


def run_xtb(job):
    idx, xyz, workdir, threads = job
    workdir.mkdir(parents=True, exist_ok=True)
    target = workdir / "conf.xyz"
    shutil.copyfile(xyz, target)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_STACKSIZE="1G")
    cmd = [str(XTB), "conf.xyz", "--opt", "tight", "--gfn", "2", "--chrg", "0", "--uhf", "0"]
    proc = subprocess.run(cmd, cwd=workdir, env=env, capture_output=True, text=True)
    text = proc.stdout + "\n" + proc.stderr
    (workdir / "xtb.log").write_text(text)
    energies = re.findall(r"total energy\s*:\s*(-?\d+\.\d+)", text, re.I)
    ok = proc.returncode == 0 and energies and (workdir / "xtbopt.xyz").exists()
    return dict(idx=idx, ok=bool(ok), energy=float(energies[-1]) if energies else None,
                dir=workdir)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nconf", type=int, default=2000)
    ap.add_argument("--nkeep", type=int, default=150)
    ap.add_argument("--rmsd-pre", type=float, default=0.5)
    ap.add_argument("--rmsd-final", type=float, default=0.35)
    ap.add_argument("--jobs", type=int, default=20)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--seed", type=int, default=0xC0FFEE)
    args = ap.parse_args()

    outdir = HERE / "work"
    outdir.mkdir(exist_ok=True)
    mol, atoms = build_mol()
    print(f"molecule: {Chem.rdMolDescriptors.CalcMolFormula(Chem.RemoveHs(mol))}, "
          f"{mol.GetNumAtoms()} atoms ({mol.GetNumHeavyAtoms()} heavy)")

    mol, mmff_e = embed(mol, args.nconf, args.seed)
    print("MMFF energy range: %.2f .. %.2f kcal/mol" % (mmff_e.min(), mmff_e.max()))

    dmat = rmsd_matrix(mol)
    keep = greedy_unique(mmff_e, dmat, args.rmsd_pre)
    keep = keep[: args.nkeep]
    print(f"{len(keep)} unique conformers kept for xTB (MMFF window "
          f"{mmff_e[keep].min():.1f}..{mmff_e[keep].max():.1f} kcal/mol)")

    jobs = []
    for n, cid in enumerate(keep):
        xyz = outdir / f"start_{n:03d}.xyz"
        write_xyz(mol, cid, xyz)
        jobs.append((n, xyz, outdir / f"conf_{n:03d}", args.threads))

    results = []
    with ThreadPoolExecutor(max_workers=args.jobs) as ex:
        for r in ex.map(run_xtb, jobs):
            results.append(r)
    ok = [r for r in results if r["ok"]]
    print(f"xTB finished: {len(ok)}/{len(results)} converged")
    if not ok:
        raise RuntimeError("all xTB optimisations failed")

    # Load optimised geometries back, preserving xTB atom order.
    opt = Chem.Mol(mol)
    opt.RemoveAllConformers()
    energies = []
    for r in sorted(ok, key=lambda x: x["idx"]):
        xyz = r["dir"] / "xtbopt.xyz"
        lines = xyz.read_text().splitlines()[2:]
        conf = Chem.Conformer(mol.GetNumAtoms())
        for i, line in enumerate(lines):
            x, y, z = map(float, line.split()[1:4])
            conf.SetAtomPosition(i, (x, y, z))
        conf.Set3D(True)
        opt.AddConformer(conf, assignId=True)
        energies.append(r["energy"])
    e_abs = np.array(energies) * 627.509474  # Eh -> kcal/mol
    energies = e_abs - e_abs.min()
    print("GFN2 energy range: 0.00 .. %.2f kcal/mol" % energies.max())

    ref = dict(Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False))
    bad = []
    for cid in range(opt.GetNumConformers()):
        m = Chem.Mol(opt)
        m.RemoveAllConformers()
        m.AddConformer(opt.GetConformer(cid), assignId=True)
        Chem.AssignStereochemistryFrom3D(m, 0, replaceExistingTags=True)
        if dict(Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False)) != ref:
            bad.append(cid)
    print(f"stereocentres preserved in {opt.GetNumConformers() - len(bad)}/{opt.GetNumConformers()} conformers")
    if bad:
        print("  inverted stereocentres in conformers:", bad)

    dmat = rmsd_matrix(opt)
    uniq = greedy_unique(energies, dmat, args.rmsd_final)
    print(f"{len(uniq)} unique conformers after GFN2 optimisation")

    # Save results.
    res = HERE / "results"
    res.mkdir(exist_ok=True)
    sdf = res / "ReagentA_conformers.sdf"
    w = Chem.SDWriter(str(sdf))
    kt = 0.0019872043 * 298.15
    for rank, i in enumerate(uniq):
        m = Chem.Mol(opt)
        m.RemoveAllConformers()
        m.AddConformer(opt.GetConformer(i), assignId=True)
        m.SetProp("_Name", f"ReagentA_conf{rank + 1:02d}")
        m.SetProp("GFN2_energy_Eh", f"{e_abs[i] / 627.509474:.8f}")
        m.SetProp("rel_energy_kcal", f"{energies[i]:.3f}")
        w.write(m)
    w.close()

    with open(res / "energies.csv", "w", newline="") as f:
        cw = csv.writer(f)
        cw.writerow(["rank", "rel_energy_kcal", "rel_energy_kJ", "boltzmann_298K", "source_conf"])
        pop = np.exp(-energies[uniq] / kt)
        pop /= pop.sum()
        for rank, (i, p) in enumerate(zip(uniq, pop), 1):
            cw.writerow([rank, f"{energies[i]:.3f}", f"{energies[i] * 4.184:.2f}", f"{p:.3f}", i])

    print(f"saved {sdf}")
    write_xyz(opt, uniq[0], res / "ReagentA_lowest.xyz")
    for rank, (i, p) in enumerate(zip(uniq, pop), 1):
        print(f"  {rank:2d}  {energies[i]:7.2f} kcal/mol  {p * 100:5.1f} %")

    return mol, opt, energies, uniq


if __name__ == "__main__":
    main()
