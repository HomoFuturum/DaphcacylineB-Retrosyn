"""B97-3c single points on the XTB2 pre-TS structures (+ reactant and product)."""
from __future__ import annotations

import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from rdkit import Chem

HERE = Path(__file__).resolve().parent
ORCA = r"E:\Program\Orca\orca.exe"
E_RE = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
OUT = HERE / "dft_sp"


def xyz_block(path: Path):
    L = Path(path).read_text().splitlines()
    return "\n".join(L[2:2 + int(L[0])])


def run(tag: str, xyz: Path):
    job = OUT / tag
    job.mkdir(parents=True, exist_ok=True)
    (job / "x.inp").write_text(f"! B97-3c\n%maxcore 2200\n* xyz 0 1\n{xyz_block(xyz)}\n*\n")
    with open(job / "console.txt", "w") as fh:
        subprocess.run([ORCA, "x.inp"], cwd=job, stdout=fh, stderr=subprocess.STDOUT, timeout=7200)
    txt = (job / "console.txt").read_text(errors="ignore")
    e = E_RE.findall(txt)
    return tag, (float(e[-1]) if e else None), "ORCA TERMINATED NORMALLY" in txt


def main():
    jobs = [(p.stem, p) for p in sorted((HERE / "preTS_optimised").glob("*.xyz"))]
    mol = next(iter(Chem.SDMolSupplier(
        str(HERE.parent / "conformers" / "results_final" / "ReagentA_conformers.sdf"), removeHs=False)))
    ref = OUT / "reactant_min.xyz"
    ref.parent.mkdir(exist_ok=True)
    L = [str(mol.GetNumAtoms()), "reactant minimum"]
    c = mol.GetConformer()
    for a in mol.GetAtoms():
        q = c.GetAtomPosition(a.GetIdx())
        L.append(f"{a.GetSymbol():2s} {q.x:14.8f} {q.y:14.8f} {q.z:14.8f}")
    ref.write_text("\n".join(L) + "\n")
    jobs.append(("reactant_min", ref))
    prod = HERE / "product" / "x.xyz"
    if prod.exists():
        jobs.append(("product_xtb2", prod))

    res = {}
    with ThreadPoolExecutor(max_workers=3) as ex:
        for tag, e, ok in ex.map(lambda t: run(*t), jobs):
            res[tag] = e
            print(f"  {tag:22s} E={e}  ok={ok}")
    emin = min(v for v in res.values() if v)
    print("\nB97-3c relative energies (kcal/mol):")
    for k, v in sorted(res.items(), key=lambda kv: kv[1] or 0):
        print(f"  {k:22s} {627.5095*(v-emin):8.2f}")


if __name__ == "__main__":
    main()
