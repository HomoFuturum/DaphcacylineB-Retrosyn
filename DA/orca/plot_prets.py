"""Figure of the ORCA-optimised IMDA pre-TS geometry."""
from __future__ import annotations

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
    return m


def draw_new_bonds(ax, pos, lw=2.2):
    for i, j in ((C0, N), (C3, CIM)):
        ax.plot(*zip(pos[i], pos[j]), color="#ff8c00", lw=lw, ls=(0, (4, 3)), zorder=4)


def main():
    m = as_mol(HERE / "preTS_optimised" / "preTS_03_xtb2.xyz")
    pos = np.array(m.GetConformer().GetPositions())

    fig = plt.figure(figsize=(15, 7), dpi=170)
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    mr.draw3d(ax1, m, elev=14, azim=-62)
    draw_new_bonds(ax1, pos)
    ax1.set_title("Reagent A, ORCA GFN2-xTB pre-TS (both bonds 3.00 Å)", fontsize=10)

    ax2 = fig.add_subplot(1, 2, 2, projection="3d")
    centre = pos[[C0, C1, C2, C3, N, CIM]].mean(axis=0)
    keep = [i for i in range(m.GetNumAtoms())
            if np.linalg.norm(pos[i] - centre) < 6.0 or i in (C0, C1, C2, C3, N, CIM)]
    heavy_keep = [i for i in keep if m.GetAtomWithIdx(i).GetAtomicNum() > 1]
    # redraw only the local fragment, keeping bonds between kept atoms
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in keep and j in keep:
            h = 1 in (m.GetAtomWithIdx(i).GetAtomicNum(), m.GetAtomWithIdx(j).GetAtomicNum())
            ax2.plot(*zip(pos[i], pos[j]), color="#b0b0b0" if h else "#606060",
                     lw=0.7 if h else 1.9, solid_capstyle="round")
    for sym in ("C", "N", "O", "H"):
        sel = [i for i in heavy_keep if m.GetAtomWithIdx(i).GetSymbol() == sym]
        if sel:
            ax2.scatter(*pos[sel].T, s=150 if sym != "H" else 40, c=mr.COLORS[sym],
                        edgecolors="black", linewidths=0.5, depthshade=False, zorder=3)
    draw_new_bonds(ax2, pos, lw=2.6)
    ax2.text(*pos[C1], "diene", fontsize=9, color="#404040")
    ax2.text(*pos[N], "N", fontsize=10, color="#2050e0")
    p = pos[heavy_keep]
    c = p.mean(axis=0)
    s = (p.max(axis=0) - p.min(axis=0)).max() / 2 * 1.05
    ax2.set_xlim(c[0] - s, c[0] + s)
    ax2.set_ylim(c[1] - s, c[1] + s)
    ax2.set_zlim(c[2] - s, c[2] + s)
    ax2.set_box_aspect((1, 1, 1))
    ax2.view_init(elev=18, azim=-62)
    ax2.set_axis_off()
    ax2.set_title("Reacting core: diene / imine stacked, 3.00 + 3.00 Å", fontsize=10)

    fig.tight_layout()
    out = HERE / "preTS_structure.png"
    fig.savefig(out, facecolor="white")
    print("wrote", out)


if __name__ == "__main__":
    main()
