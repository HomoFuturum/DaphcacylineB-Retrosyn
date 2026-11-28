"""Collect the key geometries and index every ORCA job of this study.

Copies the structures worth keeping out of the (git-ignored) ORCA job
directories into ``geometries/`` and writes ``all_energies.csv`` with the final
energy, method and number of imaginary modes of every job.
"""
from __future__ import annotations

import csv
import re
import shutil
from pathlib import Path

ORCA = Path(__file__).resolve().parent
GEO = ORCA / "geometries"
GEO.mkdir(exist_ok=True)

COPIES = {
    "ref/reagentA_min.xyz": "reactant_min_xtb2.xyz",
    "preTS/preTS_03.xyz": "reactant_folded_preTS_03.xyz",
    "ref/product_opt/x.xyz": "product_min_xtb2.xyz",
    "ts/b97_ts03c/ts03c.xyz": "ts_03_b973c_relaxed.xyz",
    "ts/preTS_03_irc/x_IRC_F.xyz": "irc_forward_end.xyz",
    "ts/preTS_03_irc/x_IRC_B.xyz": "irc_backward_end.xyz",
    "otherface/forced/rank122/d3.0/x.xyz": "otherface_rank122_d3.0A.xyz",
    "otherface/forced/rank122/d2.6/x.xyz": "otherface_rank122_d2.6A.xyz",
    "otherface/forced/rank122/d2.3/x.xyz": "otherface_rank122_d2.3A.xyz",
}
for i in range(1, 7):
    COPIES[f"preTS/preTS_0{i}.xyz"] = f"preTS_0{i}_start.xyz"
    COPIES[f"preTS_optimised/preTS_0{i}_xtb2.xyz"] = f"preTS_0{i}_d3.0A_opt.xyz"
    COPIES[f"ts/preTS_0{i}_ts.xyz"] = f"ts_0{i}.xyz"

done, missing = 0, []
for src, dst in COPIES.items():
    s = ORCA / src
    if s.exists():
        shutil.copy2(s, GEO / dst)
        done += 1
    else:
        missing.append(src)
print(f"copied {done} geometries, {len(missing)} missing")
for m in missing:
    print("  missing:", m)

ENERGY = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
IMAG = "***imaginary mode***"
rows = []
for console in sorted(ORCA.rglob("console.txt")):
    txt = console.read_text(errors="ignore")
    m = ENERGY.findall(txt)
    if not m:
        continue
    method = next((ln.split(">", 1)[1].strip() for ln in txt.splitlines()
                    if ">" in ln and "!" in ln), "")
    rows.append({
        "job": str(console.parent.relative_to(ORCA)).replace("\\", "/"),
        "input": method,
        "E_final_Eh": m[-1],
        "n_single_points": len(m),
        "imag_modes": txt.count(IMAG),
        "terminated": "yes" if "ORCA TERMINATED NORMALLY" in txt else "NO",
        "size_MB": round(console.stat().st_size / 1048576, 2),
    })

out = ORCA / "all_energies.csv"
with out.open("w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print(f"wrote {out.name}: {len(rows)} jobs")
