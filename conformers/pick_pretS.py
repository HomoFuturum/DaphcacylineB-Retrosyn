"""Pick diverse, product-directed pre-TS conformers and write ORCA xyz inputs."""
from __future__ import annotations

import csv
from pathlib import Path

from rdkit import Chem

HERE = Path(__file__).resolve().parent
SDF = HERE / "results_final" / "ReagentA_conformers.sdf"
OUT = HERE.parent / "orca" / "preTS"
C0, C3, N, CIM = 0, 3, 30, 31


def main(npick=6):
    rows = list(csv.DictReader(open(HERE / "imda_screening.csv")))
    keep = [r for r in rows if r["target"] == "True" and r["s_cis"] == "True"]
    for r in keep:
        r["score"] = 0.5 * (float(r["d1"]) + float(r["d2"])) \
            + 0.02 * (float(r["plane_angle"]) + float(r["approach"]))
    keep.sort(key=lambda r: r["score"])
    print(f"{len(keep)} product-directed s-cis conformers")
    for r in keep[:12]:
        print(f"  rank {int(r['rank']):3d}  score {r['score']:5.2f}  E {float(r['energy']):5.2f}  "
              f"d {float(r['d1']):.2f}/{float(r['d2']):.2f}  plane {float(r['plane_angle']):5.1f}  "
              f"approach {float(r['approach']):5.1f}  tors {float(r['diene_tors']):6.1f}")

    mols = {i + 1: m for i, m in enumerate(Chem.SDMolSupplier(str(SDF), removeHs=False))}
    heavy = Chem.RemoveHs(Chem.Mol(mols[1]))
    picks, coords = [], []
    for r in keep:
        m = mols[int(r["rank"])]
        h = Chem.RemoveHs(Chem.Mol(m))
        p = h.GetConformer().GetPositions()
        if any(((p - q) ** 2).sum() ** 0.5 < 1.5 for q in coords):
            continue
        picks.append(m)
        coords.append(p)
        if len(picks) == npick:
            break
    print("picked ranks:", [int(r["rank"]) for r in keep if any(m is mols[int(r["rank"])] for m in picks)])

    OUT.mkdir(parents=True, exist_ok=True)
    heavy_idx = [a.GetIdx() for a in mols[1].GetAtoms() if a.GetAtomicNum() > 1]
    for n, (r, m) in enumerate(zip([r for r in keep if any(m is mols[int(r["rank"])] for m in picks)], picks), 1):
        conf = m.GetConformer()
        lines = [str(m.GetNumAtoms()), f"preTS_{n:02d} (d {r['d1']}/{r['d2']} A)"]
        for a in m.GetAtoms():
            q = conf.GetAtomPosition(a.GetIdx())
            lines.append(f"{a.GetSymbol():2s} {q.x:14.8f} {q.y:14.8f} {q.z:14.8f}")
        path = OUT / f"preTS_{n:02d}.xyz"
        path.write_text("\n".join(lines) + "\n")
        print(f"  wrote {path.name}  E_rel {float(r['energy']):.2f}  "
              f"constraints 0-{heavy_idx[N]} and {heavy_idx[C3]}-{heavy_idx[CIM]}")
    print("heavy index map:", {k: heavy_idx[k] for k in (C0, C3, N, CIM)})


if __name__ == "__main__":
    main()
