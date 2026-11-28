"""IRC (XTB2) from every optimised TS, reporting both endpoint energies."""
from __future__ import annotations

import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ORCA = r"E:\Program\Orca\orca.exe"
TS = HERE / "ts"


def coords(path):
    L = Path(path).read_text().splitlines()
    return "\n".join(L[2:2 + int(L[0])])


def dist(path):
    L = Path(path).read_text().splitlines()
    p = np.array([[float(x) for x in l.split()[1:4]] for l in L[2:2 + int(L[0])]])
    d = lambda i, j: float(np.linalg.norm(p[i] - p[j]))
    return d(0, 33), d(3, 34), d(0, 1), d(1, 2), d(2, 3), d(33, 34)


def one(name):
    job = TS / f"{name}_irc"
    job.mkdir(parents=True, exist_ok=True)
    (job / "x.inp").write_text(
        f"! XTB2 IRC\n%maxcore 3000\n%geom Calc_Hess true end\n%irc\n  MaxIter 30\nend\n"
        f"* xyz 0 1\n{coords(TS / f'{name}_ts.xyz')}\n*\n")
    with open(job / "console.txt", "w") as fh:
        subprocess.run([ORCA, "x.inp"], cwd=job, stdout=fh, stderr=subprocess.STDOUT, timeout=7200)
    out = (job / "console.txt").read_text(errors="ignore")
    # last row of each IRC summary table gives the endpoint energies
    rows = re.findall(r"^\s*(\d+)\s+(-129\.\d{6})\s+(-?\d+\.\d+)", out, re.M)
    tail = rows[-6:]
    f = job / "x_IRC_F.xyz"
    b = job / "x_IRC_B.xyz"
    return name, [float(r[1]) for r in tail], \
        dist(f) if f.exists() else None, dist(b) if b.exists() else None


def main():
    names = [f"preTS_{i:02d}" for i in range(1, 7)]
    with ThreadPoolExecutor(max_workers=3) as ex:
        for name, es, fwd, bwd in ex.map(one, names):
            print(f"{name}: last IRC energies {es}")
            if fwd:
                print(f"   F endpoint d(C-N)={fwd[0]:.2f} d(C-C)={fwd[1]:.2f} "
                      f"diene {fwd[2]:.2f}/{fwd[3]:.2f}/{fwd[4]:.2f} C=N {fwd[5]:.2f}")
            if bwd:
                print(f"   B endpoint d(C-N)={bwd[0]:.2f} d(C-C)={bwd[1]:.2f} "
                      f"diene {bwd[2]:.2f}/{bwd[3]:.2f}/{bwd[4]:.2f} C=N {bwd[5]:.2f}")


if __name__ == "__main__":
    main()
