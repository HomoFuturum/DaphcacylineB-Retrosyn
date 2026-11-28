"""Fine scan 3.0 -> 2.6 A for preTS_04 and unconstrained relaxation to the product."""
from __future__ import annotations

import re
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORCA = r"E:\Program\Orca\orca.exe"
E_RE = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
A0, A1, A2, A3 = 0, 33, 3, 34


def read_xyz(p):
    L = Path(p).read_text().splitlines()
    return L[2:2 + int(L[0])]


def run(job: Path, coords, d=None, name="x"):
    job.mkdir(parents=True, exist_ok=True)
    cons = ""
    if d is not None:
        cons = ("%geom\n  Constraints\n"
                f"    {{B {A0} {A1} {d:.2f} C}}\n"
                f"    {{B {A2} {A3} {d:.2f} C}}\n"
                "  end\nend\n")
    (job / "x.inp").write_text(
        f"! XTB2 OPT\n%maxcore 2000\n{cons}* xyz 0 1\n" + "\n".join(coords) + "\n*\n")
    with open(job / "console.txt", "w") as fh:
        subprocess.run([ORCA, "x.inp"], cwd=job, stdout=fh, stderr=subprocess.STDOUT)
    txt = (job / "console.txt").read_text(errors="ignore")
    e = E_RE.findall(txt)
    return dict(e=float(e[-1]) if e else None,
                conv="OPTIMIZATION RUN DONE" in txt,
                xyz=job / f"{name}.xyz" if (job / f"{name}.xyz").exists() else None,
                txt=txt)


def main():
    base = HERE / "runs" / "preTS_04_d3.0" / "preTS_04.xyz"
    coords = read_xyz(base)
    print("fine scan preTS_04")
    for d in (2.9, 2.8, 2.7):
        r = run(HERE / "scan" / f"d{d:.1f}", coords, d)
        print(f"  d={d}: E={r['e']:.6f} conv={r['conv']}")
        if r["xyz"]:
            coords = read_xyz(r["xyz"])

    start = HERE / "runs" / "preTS_04_d2.3" / "preTS_04.xyz"
    r = run(HERE / "product", read_xyz(start), None)
    print(f"product relaxation: E={r['e']:.6f} conv={r['conv']}")
    if r["xyz"]:
        import numpy as np
        L = r["xyz"].read_text().splitlines()
        p = np.array([[float(x) for x in l.split()[1:4]] for l in L[2:95]])
        d = lambda i, j: np.linalg.norm(p[i] - p[j])
        print(f"  product bonds: C0-N {d(0,33):.2f}  C3-C31 {d(3,34):.2f}  "
              f"C0-C1 {d(0,1):.2f}  C1-C2 {d(1,2):.2f}  C2-C3 {d(2,3):.2f}")


if __name__ == "__main__":
    main()

