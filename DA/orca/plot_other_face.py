"""Figure: same-face vs opposite-face constrained approach profiles."""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "conformers"))
import make_report as mr

E_REF = -129.643904  # XTB2 global ReagentA minimum
K = 627.509474
D = [3.0, 2.6, 2.3]
SAME = [-129.618088, -129.718173, -129.725433]
OTHER = [-129.585965, -129.552525, -129.527000]
E_TS = -129.617994


def as_mol(xyz: Path):
    from rdkit import Chem
    L = xyz.read_text().splitlines()
    p = np.array([[float(x) for x in l.split()[1:4]] for l in L[2:2 + int(L[0])]])
    m = Chem.Mol(next(iter(Chem.SDMolSupplier(
        str(HERE.parent / "conformers" / "results_final" / "ReagentA_conformers.sdf"),
        removeHs=False))))
    m.RemoveAllConformers()
    conf = Chem.Conformer(m.GetNumAtoms())
    for i in range(m.GetNumAtoms()):
        conf.SetAtomPosition(i, p[i].tolist())
    m.AddConformer(conf, assignId=True)
    return m, p


def main():
    m, p = as_mol(HERE / "otherface" / "forced" / "rank122" / "d3.0" / "x.xyz")
    fig = plt.figure(figsize=(15, 6.2), dpi=170)
    ax = fig.add_subplot(1, 2, 1, projection="3d")
    mr.draw3d(ax, m, elev=14, azim=-62)
    for i, j, lab in ((0, 33, "3.00"), (3, 34, "3.00 ")):
        ax.plot(*zip(p[i], p[j]), color="#d02020", lw=2.2, ls=(0, (4, 3)), zorder=4)
        ax.text(*((p[i] + p[j]) / 2), lab, fontsize=8, color="#a00000")
    ax.set_title("Opposite-face arrangement (forced, d = 3.0 A,\nimine tilted 69 deg)", fontsize=10)

    ax2 = fig.add_subplot(1, 2, 2)
    ax2.plot(D, [(e - E_REF) * K for e in SAME], "o-", color="#2050e0", lw=1.8,
             label="same face -> (C592 R, C595 S), drawn product")
    ax2.plot(D, [(e - E_REF) * K for e in OTHER], "s-", color="#d02020", lw=1.8,
             label="opposite face -> (C592 S, C595 R)")
    ax2.axhline((E_TS - E_REF) * K, color="#2050e0", ls=":", lw=1.2)
    ax2.text(2.95, (E_TS - E_REF) * K + 2, "same-face TS", color="#2050e0", fontsize=8)
    ax2.set_xlabel("constrained forming distance d(C-N) = d(C-C) / ?")
    ax2.set_ylabel(r"$E$ / kcal mol$^{-1}$ (XTB2, vs global minimum)")
    ax2.set_title("Approach of the imine to the two diene faces", fontsize=10)
    ax2.invert_xaxis()
    ax2.legend(fontsize=8, frameon=False, loc="upper right")
    ax2.grid(alpha=0.25)
    fig.tight_layout()
    out = HERE / "other_face.png"
    fig.savefig(out, facecolor="white")
    print("wrote", out)


if __name__ == "__main__":
    main()

