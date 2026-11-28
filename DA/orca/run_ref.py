"""Reference XTB2 calculations: product minimum, IRC endpoints, reactant freq."""
from __future__ import annotations

import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from rdkit import Chem

HERE = Path(__file__).resolve().parent
ORCA = r"E:\Program\Orca\orca.exe"
E_RE = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
OUT = HERE / "ref"


def coords(path):
    L = Path(path).read_text().splitlines()
    return "\n".join(L[2:2 + int(L[0])])


def run(tag, xyz_path, keywords):
    job = OUT / tag
    job.mkdir(parents=True, exist_ok=True)
    (job / "x.inp").write_text(f"! {keywords}\n%maxcore 3000\n* xyz 0 1\n{coords(xyz_path)}\n*\n")
    with open(job / "console.txt", "w") as fh:
        subprocess.run([ORCA, "x.inp"], cwd=job, stdout=fh, stderr=subprocess.STDOUT, timeout=7200)
    txt = (job / "console.txt").read_text(errors="ignore")
    e = float(E_RE.findall(txt)[-1])
    zpe = re.findall(r"Zero point energy\s+\.\.\.\s+(-?\d+\.\d+) Eh", txt)
    return tag, e, (float(zpe[-1]) if zpe else None), job / "x.xyz", "ORCA TERMINATED NORMALLY" in txt


def main():
    sdf = HERE.parent / "conformers" / "results_final" / "ReagentA_conformers.sdf"
    m = next(iter(Chem.SDMolSupplier(str(sdf), removeHs=False)))
    L = [str(m.GetNumAtoms()), "reactant minimum"]
    c = m.GetConformer()
    for a in m.GetAtoms():
        q = c.GetAtomPosition(a.GetIdx())
        L.append(f"{a.GetSymbol():2s} {q.x:14.8f} {q.y:14.8f} {q.z:14.8f}")
    react = OUT / "reagentA_min.xyz"
    react.parent.mkdir(exist_ok=True)
    react.write_text("\n".join(L) + "\n")

    jobs = [
        ("product_opt", HERE / "product3d" / "productA_start.xyz", "XTB2 OPT"),
        ("irc_product_end_opt", HERE / "ts" / "ts04_irc_IRC_B.xyz", "XTB2 OPT"),
        ("irc_reactant_end_opt", HERE / "ts" / "ts04_irc_IRC_F.xyz", "XTB2 OPT"),
        ("reactant_freq", react, "XTB2 FREQ"),
    ]
    res = {}
    with ThreadPoolExecutor(max_workers=4) as ex:
        for tag, e, zpe, xyz, ok in ex.map(lambda t: run(*t), jobs):
            res[tag] = (e, zpe)
            print(f"  {tag:24s} E={e:.6f}  ZPE={zpe}  ok={ok}")
    print()
    for tag, (e, zpe) in res.items():
        print(f"  {tag:24s} {e:.6f}")


if __name__ == "__main__":
    main()

