"""OptTS + frequency for the opposite-face (C592 S / C595 R) candidate."""
from __future__ import annotations

import re
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ORCA = r"E:\Program\Orca\orca.exe"
SRC = HERE / "otherface" / "forced" / "rank64" / "d3.0" / "x.xyz"
JOB = HERE / "otherface" / "ts_other64"


def write_inp(xyz: Path, job: Path, route: str, extra: str = ""):
    job.mkdir(parents=True, exist_ok=True)
    L = xyz.read_text().splitlines()
    n = int(L[0])
    with open(job / "x.inp", "w") as f:
        f.write(f"{route}\n%maxcore 2000\n{extra}* xyz 0 1\n")
        f.write("\n".join(L[2:2 + n]) + "\n*\n")


def run(job: Path):
    subprocess.run(f'"{ORCA}" x.inp > console.txt 2>&1', shell=True, cwd=job, check=False)
    t = (job / "console.txt").read_text(errors="ignore")
    e = None
    for line in t.splitlines():
        if "FINAL SINGLE POINT ENERGY" in line:
            e = float(line.split()[-1])
    imag = re.findall(r"(-?\d+\.\d+) cm\*\*-1\s+\*\*\*imaginary", t)
    return e, [float(x) for x in imag], t


def main():
    write_inp(SRC, JOB, "! XTB2 OptTS", "%geom\n  Calc_Hess true\nend\n")
    e, imag, t = run(JOB)
    ok = "HURRAY" in t or "OPTIMIZATION RUN DONE" in t
    print(f"OptTS: E={e} converged={ok} imaginary={imag}")
    if (JOB / "x.xyz").exists():
        L = (JOB / "x.xyz").read_text().splitlines()
        n = int(L[0])
        p = np.array([[float(x) for x in l.split()[1:4]] for l in L[2:2 + n]])
        d = lambda i, j: np.linalg.norm(p[i] - p[j])
        print(f"  d(C0-N33)={d(0,33):.2f} d(C3-C34)={d(3,34):.2f} "
              f"C0-C1={d(0,1):.2f} C1-C2={d(1,2):.2f} C2-C3={d(2,3):.2f} C33-C34={d(33,34):.2f}")


if __name__ == "__main__":
    main()

