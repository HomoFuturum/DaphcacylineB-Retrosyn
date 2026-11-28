"""Collect activation energies: XTB2 (with ZPE / G) and B97-3c single points."""
from __future__ import annotations

import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
K = 627.509474
E_RE = re.compile(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")
G_RE = re.compile(r"G-E\(el\)\s+\.\.\.\s+(-?\d+\.\d+) Eh")
Z_RE = re.compile(r"Zero point energy\s+\.\.\.\s+(-?\d+\.\d+) Eh")


def parse(p: Path):
    t = p.read_text(errors="ignore")
    e = float(E_RE.findall(t)[-1])
    g = G_RE.findall(t)
    z = Z_RE.findall(t)
    return e, (float(g[-1]) if g else None), (float(z[-1]) if z else None)


def main():
    react = parse(HERE / "ref" / "reactant_freq" / "console.txt")
    prod = parse(HERE / "ref" / "product_opt" / "console.txt")
    rows = []
    for i in range(1, 7):
        name = f"preTS_{i:02d}"
        ts_freq = parse(HERE / "ts" / f"{name}_tsfreq" / "console.txt")
        ts_dft = parse(HERE / "dft_sp_ts" / name / "console.txt")[0]
        rows.append((name, *ts_freq, ts_dft))
    react_dft = parse(HERE / "dft_sp" / "reactant_min" / "console.txt")[0]
    prod_dft = parse(HERE / "dft_sp_ts" / "product_closed" / "console.txt")[0]

    e0, g0, z0 = react
    print(f"reactant XTB2 E={e0:.6f} ZPE={z0:.5f} G={e0+g0:.6f}")
    print(f"product  XTB2 E={prod[0]:.6f}")
    print(f"reactant B97-3c E={react_dft:.6f}   product B97-3c E={prod_dft:.6f}")
    print(f"dE_rxn XTB2  = {K*(prod[0]-e0):7.2f} kcal/mol")
    print(f"dE_rxn B97-3c= {K*(prod_dft-react_dft):7.2f} kcal/mol\n")
    print(f"{'path':9s} {'imag':>8s} {'Ea(XTB2)':>9s} {'Ea+ZPE':>7s} {'dG‡':>7s} "
          f"{'Ea(B97)':>8s} {'TS/XTB2':>11s} {'TS/B97':>11s}")
    out = []
    for name, e_ts, g_ts, z_ts, e_dft in rows:
        f = HERE / "ts" / f"{name}_tsfreq" / "console.txt"
        t = f.read_text(errors="ignore")
        im = re.findall(r"\d+:\s+(-?\d+\.\d+) cm\*\*-1\s+\*\*\*imaginary", t)
        eaimg = float(im[-1]) if im else float("nan")
        ea = K * (e_ts - e0)
        ea_z = K * ((e_ts + z_ts) - (e0 + z0))
        dg = K * ((e_ts + g_ts) - (e0 + g0))
        ea_dft = K * (e_dft - react_dft)
        print(f"{name:9s} {eaimg:8.1f} {ea:9.2f} {ea_z:7.2f} {dg:7.2f} "
              f"{ea_dft:8.2f} {e_ts:11.6f} {e_dft:11.6f}")
        out.append([name, f"{eaimg:.1f}", f"{ea:.2f}", f"{ea_z:.2f}", f"{dg:.2f}",
                    f"{ea_dft:.2f}", f"{e_ts:.6f}", f"{e_dft:.6f}"][:8])
    csv = HERE / "activation_energies.csv"
    csv.write_text(
        "path,nu_imag_cm-1,Ea_XTB2,Ea_XTB2_ZPE,dG_dagger_298K,Ea_B97-3c,E_TS_XTB2,E_TS_B97-3c\n"
        + "\n".join(",".join(r) for r in out) + "\n")
    print(f"\nwrote {csv}")


if __name__ == "__main__":
    main()
