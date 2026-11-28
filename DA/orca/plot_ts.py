"""Figure: TS geometry + IRC profile (reactant/product branches)."""
from __future__ import annotations

import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from rdkit import Chem

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "conformers"))
import make_report as mr

C0, C1, C2, C3, N, CIM = 0, 1, 2, 3, 33, 34


def as_mol(xyz: Path):
    L = xyz.read_text().splitlines()
    p = np.array([[float(x) for x in l.split()[1:4]] for l in L[2:2 + int(L[0])]])
    tmpl = next(iter(Chem.SDMolSupplier(
        str(HERE.parent / "conformers" / "results_final" / "ReagentA_conformers.sdf"), removeHs=False)))
    m = Chem.Mol(tmpl)
    m.RemoveAllConformers()
    conf = Chem.Conformer(m.GetNumAtoms())
    for i in range(m.GetNumAtoms()):
        conf.SetAtomPosition(i, p[i].tolist())
    m.AddConformer(conf, assignId=True)
    return m, p


def main():
    m, p = as_mol(HERE / "ts" / "preTS_03_ts.xyz")
    fig = plt.figure(figsize=(15, 6.2), dpi=170)
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    mr.draw3d(ax, m, elev=14, azim=-62)
    for i, j, lab in ((C0, N, "3.03"), (C3, CIM, "2.89")):
        ax.plot(*zip(p[i], p[j]), color="#ff8c00", lw=2.2, ls=(0, (4, 3)), zorder=4)
        ax.text(*((p[i] + p[j]) / 2), lab, fontsize=9, color="#c05000")
    ax.set_title("XTB2 transition state (dashed = forming bonds, A)", fontsize=10)

    txt = (HERE / "ts" / "preTS_03_irc" / "console.txt").read_text(errors="ignore")
    rows = [(int(a), float(c)) for a, b, c in
            re.findall(r"^\s*(\d+)\s+(-12\d\.\d+)\s+(-?\d+\.\d+)\s", txt, re.M)]
    cut = next(i for i, (s, _) in enumerate(rows) if i > 0 and s <= rows[i - 1][0])
    prod = rows[:cut]
    seen = {}
    for s, d in rows[cut:]:
        seen[s] = d
    react = sorted(seen.items())

    ax2 = fig.add_subplot(1, 2, 2)
    ax2.plot([-s for s, _ in prod], [d for _, d in prod], "o-", ms=3, lw=1.4,
             color="#2050e0", label="product side")
    ax2.plot([s for s, _ in react], [d for _, d in react], "s-", ms=3, lw=1.4,
             color="#e02020", label="reactant side")
    ax2.axhline(0, color="#999999", lw=0.8, ls=":")
    ax2.set_xlabel("IRC step (negative = product side, positive = reactant side)")
    ax2.set_ylabel(r"$\Delta E$ / kcal mol$^{-1}$ (XTB2, TS = 0)")
    ax2.set_title("IRC from the XTB2 TS (preTS_03 pathway)", fontsize=10)
    ax2.legend(fontsize=8, frameon=False)
    ax2.grid(alpha=0.25)

    fig.tight_layout()
    out = HERE / "ts_irc.png"
    fig.savefig(out, facecolor="white")
    print("wrote", out, "product rows", len(prod), "reactant rows", len(react))


if __name__ == "__main__":
    main()
