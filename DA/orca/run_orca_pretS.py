"""ORCA GFN2-xTB constrained optimisations of IMDA pre-TS candidates.

Both forming bonds are held at a series of distances (3.0 -> 2.6 -> 2.3 A),
each stage starting from the previous geometry.  Runs are parallelised over
candidates (ORCA itself is serial here: no MPI runtime installed).
"""
from __future__ import annotations

import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ORCA = r"E:\Program\Orca\orca.exe"
HERE = Path(__file__).resolve().parent
SRC = HERE / "preTS"
RUNS = HERE / "runs"
STAGES = (3.0, 2.6, 2.3)
ATOM_A, ATOM_B = 0, 33     # C592 ... N671  (0-based, full-molecule order)
ATOM_C, ATOM_D = 3, 34     # C595 ... C679

E_RE = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")


def read_xyz(path: Path):
    lines = path.read_text().splitlines()
    n = int(lines[0])
    return lines[2:2 + n]


def write_inp(path: Path, coords, d):
    body = "\n".join(coords)
    path.write_text(
        "! XTB2 OPT\n"
        "%maxcore 2000\n"
        "%geom\n  Constraints\n"
        f"    {{B {ATOM_A} {ATOM_B} {d:.2f} C}}\n"
        f"    {{B {ATOM_C} {ATOM_D} {d:.2f} C}}\n"
        "  end\nend\n"
        "* xyz 0 1\n"
        f"{body}\n*\n"
    )


def run_stage(name, d, coords, prev: Path | None):
    job = RUNS / f"{name}_d{d:.1f}"
    job.mkdir(parents=True, exist_ok=True)
    write_inp(job / f"{name}.inp", coords, d)
    with open(job / "console.txt", "w") as fh:
        subprocess.run([ORCA, f"{name}.inp"], cwd=job, stdout=fh,
                       stderr=subprocess.STDOUT, timeout=3600)
    txt = (job / "console.txt").read_text(errors="ignore")
    e = E_RE.findall(txt)
    conv = "OPTIMIZATION RUN DONE" in txt
    xyz = job / f"{name}.xyz"
    return dict(d=d, energy=float(e[-1]) if e else None, converged=conv,
                xyz=xyz if xyz.exists() else None, job=str(job))


def run_candidate(xyz_path: Path):
    name = xyz_path.stem
    coords = read_xyz(xyz_path)
    out = []
    for d in STAGES:
        r = run_stage(name, d, coords, None)
        out.append(r)
        if r["xyz"] is None:
            break
        coords = read_xyz(r["xyz"])
    return name, out


def main():
    cands = sorted(SRC.glob("preTS_*.xyz"))
    print(f"{len(cands)} candidates, stages {STAGES}")
    results = {}
    with ThreadPoolExecutor(max_workers=len(cands)) as ex:
        for name, out in ex.map(run_candidate, cands):
            results[name] = out
            for r in out:
                e = f"{r['energy']:.6f}" if r["energy"] else "n/a"
                print(f"  {name} d={r['d']:.1f}  E={e}  converged={r['converged']}")

    print("\nrelative energies at each stage (kcal/mol):")
    for k, stage in enumerate(STAGES):
        vals = [(n, o[k]["energy"]) for n, o in results.items()
                if len(o) > k and o[k]["energy"]]
        if not vals:
            continue
        emin = min(v for _, v in vals)
        print(f"  d={stage}: " + "  ".join(
            f"{n}={627.5095*(v-emin):.2f}" for n, v in sorted(vals, key=lambda t: t[1])))


if __name__ == "__main__":
    main()
