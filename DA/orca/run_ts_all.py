"""OptTS + FREQ (XTB2) for every pre-TS candidate."""
from __future__ import annotations

import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORCA = r"E:\Program\Orca\orca.exe"
E_RE = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
TS = HERE / "ts"


def coords(path):
    L = Path(path).read_text().splitlines()
    return "\n".join(L[2:2 + int(L[0])])


def orca(job: Path, inp_text: str):
    job.mkdir(parents=True, exist_ok=True)
    (job / "x.inp").write_text(inp_text)
    with open(job / "console.txt", "w") as fh:
        subprocess.run([ORCA, "x.inp"], cwd=job, stdout=fh, stderr=subprocess.STDOUT, timeout=7200)
    txt = (job / "console.txt").read_text(errors="ignore")
    e = float(E_RE.findall(txt)[-1])
    freqs = re.findall(r"\d+:\s+(-?\d+\.\d+) cm\*\*-1\s+\*\*\*imaginary", txt)
    zpe = re.findall(r"Zero point energy\s+\.\.\.\s+(-?\d+\.\d+) Eh", txt)
    return dict(E=e, imag=[float(f) for f in freqs],
                zpe=float(zpe[-1]) if zpe else None,
                ok="ORCA TERMINATED NORMALLY" in txt,
                conv="OPTIMIZATION RUN DONE" in txt,
                xyz=job / "x.xyz")


def one(name):
    start = HERE / "preTS_optimised" / f"{name}_xtb2.xyz"
    j1 = TS / f"{name}_optts"
    r1 = orca(j1, f"! XTB2 OptTS\n%maxcore 3000\n%geom Calc_Hess true end\n* xyz 0 1\n{coords(start)}\n*\n")
    if not r1["xyz"].exists():
        return name, r1, None
    j2 = TS / f"{name}_tsfreq"
    r2 = orca(j2, f"! XTB2 FREQ\n%maxcore 3000\n* xyz 0 1\n{coords(r1['xyz'])}\n*\n")
    (TS / f"{name}_ts.xyz").write_text(r1["xyz"].read_text())
    return name, r1, r2


def main():
    names = [f"preTS_{i:02d}" for i in range(1, 7)]
    with ThreadPoolExecutor(max_workers=3) as ex:
        for name, r1, r2 in ex.map(one, names):
            print(f"{name}: OptTS E={r1['E']:.6f} conv={r1['conv']}")
            if r2:
                print(f"         freq: imag={r2['imag']} ZPE={r2['zpe']} n_imag={len(r2['imag'])}")


if __name__ == "__main__":
    main()

