"""B97-3c single points on the six TS geometries and the closed product."""
from __future__ import annotations

import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORCA = r"E:\Program\Orca\orca.exe"
E_RE = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
OUT = HERE / "dft_sp_ts"


def coords(path):
    L = Path(path).read_text().splitlines()
    return "\n".join(L[2:2 + int(L[0])])


def run(tag, xyz):
    job = OUT / tag
    job.mkdir(parents=True, exist_ok=True)
    (job / "x.inp").write_text(f"! B97-3c\n%maxcore 2200\n* xyz 0 1\n{coords(xyz)}\n*\n")
    with open(job / "console.txt", "w") as fh:
        subprocess.run([ORCA, "x.inp"], cwd=job, stdout=fh, stderr=subprocess.STDOUT, timeout=7200)
    txt = (job / "console.txt").read_text(errors="ignore")
    e = E_RE.findall(txt)
    return tag, float(e[-1]), "ORCA TERMINATED NORMALLY" in txt


def main():
    jobs = [(p.stem.replace("_ts", ""), p) for p in sorted((HERE / "ts").glob("preTS_*_ts.xyz"))]
    jobs.append(("product_closed", HERE / "ref" / "product_opt" / "x.xyz"))
    res = {}
    with ThreadPoolExecutor(max_workers=3) as ex:
        for tag, e, ok in ex.map(lambda t: run(*t), jobs):
            res[tag] = e
            print(f"  {tag:18s} E={e:.6f} ok={ok}")
    print()
    for k, v in sorted(res.items(), key=lambda kv: kv[1]):
        print(f"  {k:18s} {v:.6f}")


if __name__ == "__main__":
    main()
