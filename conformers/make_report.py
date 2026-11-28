"""Analysis and figures for the final ReagentA conformer ensemble."""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign, rdMolDescriptors

HERE = Path(__file__).resolve().parent
FINAL = HERE / "results_final"
COLORS = {"C": "#4d4d4d", "H": "#d9d9d9", "O": "#e02020", "N": "#2050e0"}


def load():
    mols = [m for m in Chem.SDMolSupplier(str(FINAL / "ReagentA_conformers.sdf"), removeHs=False)]
    e = np.array([float(m.GetProp("rel_energy_kcal")) for m in mols])
    return mols, e


def clash_count(mol):
    conf = mol.GetConformer()
    bad = 0
    for i in range(mol.GetNumAtoms()):
        for j in range(i + 1, mol.GetNumAtoms()):
            if mol.GetBondBetweenAtoms(i, j) is not None:
                continue
            if mol.GetAtomWithIdx(i).GetAtomicNum() == 1 or mol.GetAtomWithIdx(j).GetAtomicNum() == 1:
                continue
            if (conf.GetAtomPosition(i) - conf.GetAtomPosition(j)).Length() < 1.55:
                bad += 1
    return bad


def draw3d(ax, mol, elev=12, azim=-60):
    conf = mol.GetConformer()
    pos = np.array(conf.GetPositions())
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        h = 1 in (mol.GetAtomWithIdx(i).GetAtomicNum(), mol.GetAtomWithIdx(j).GetAtomicNum())
        ax.plot(*zip(pos[i], pos[j]), color="#b0b0b0" if h else "#606060",
                lw=0.8 if h else 1.8, solid_capstyle="round")
    for sym in ("C", "N", "O", "H"):
        sel = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == sym]
        if not sel:
            continue
        ax.scatter(*pos[sel].T, s=90 if sym != "H" else 28, c=COLORS[sym],
                   edgecolors="black" if sym != "H" else "none", linewidths=0.4,
                   depthshade=False, zorder=3)
    center = pos.mean(axis=0)
    span = (pos.max(axis=0) - pos.min(axis=0)).max() / 2 * 1.05
    ax.set_xlim(center[0] - span, center[0] + span)
    ax.set_ylim(center[1] - span, center[1] + span)
    ax.set_zlim(center[2] - span, center[2] + span)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=elev, azim=azim)
    ax.set_axis_off()


def main():
    mols, e = load()
    print(f"{len(mols)} conformers, {e.min():.2f}..{e.max():.2f} kcal/mol")
    print("clashes (<1.55 A heavy-heavy) in conf1:", clash_count(mols[0]))

    heavy = Chem.RemoveHs(Chem.Mol(mols[0]))
    print("rotatable bonds:", rdMolDescriptors.CalcNumRotatableBonds(heavy))
    print("rel RMSD to conf1 (heavy atoms):")
    for k in range(min(10, len(mols))):
        r = rdMolAlign.GetBestRMS(heavy, Chem.RemoveHs(Chem.Mol(mols[k])), 0, 0)
        print(f"  conf{k + 1:02d}  {e[k]:6.2f} kcal/mol  RMSD {r:5.2f} A")

    # --- figure 1: energy distribution + ladder
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4), gridspec_kw={"width_ratios": [1, 2.2]})
    ax1.hist(e, bins=np.arange(0, 10.5, 0.5), color="#4878a8", edgecolor="white")
    ax1.set_xlabel("relative GFN2-xTB energy / kcal mol$^{-1}$")
    ax1.set_ylabel("conformers")
    ax1.set_title(f"all {len(mols)} unique conformers", fontsize=10)
    n = 40
    ax2.bar(range(1, n + 1), e[:n], color=["#c0392b" if x < 1 else "#4878a8" if x < 3 else "#b8c4d0" for x in e[:n]])
    ax2.set_xlabel("conformer rank")
    ax2.set_ylabel("relative energy / kcal mol$^{-1}$")
    ax2.axhline(1, color="#c0392b", lw=0.8, ls=":")
    ax2.axhline(3, color="#7f8c8d", lw=0.8, ls=":")
    ax2.set_title("lowest 40 conformers", fontsize=10)
    fig.tight_layout()
    fig.savefig(HERE / "energy_landscape.png", dpi=200)
    plt.close(fig)

    # --- figure 2: lowest conformer, two views
    fig = plt.figure(figsize=(11, 5.2))
    for k, azim in enumerate((-60, 60)):
        ax = fig.add_subplot(1, 2, k + 1, projection="3d")
        draw3d(ax, mols[0], azim=azim)
        ax.set_title(f"global minimum, 0.00 kcal/mol (view {k + 1})", fontsize=9)
    fig.tight_layout()
    fig.savefig(HERE / "lowest_conformer_3d.png", dpi=200)
    plt.close(fig)

    # --- figure 3: top four conformers, same view
    fig = plt.figure(figsize=(11, 10))
    for k in range(4):
        ax = fig.add_subplot(2, 2, k + 1, projection="3d")
        draw3d(ax, mols[k], azim=-60)
        ax.set_title(f"conf{k + 1:02d}: {e[k]:.2f} kcal/mol", fontsize=10)
    fig.tight_layout()
    fig.savefig(HERE / "top4_conformers_3d.png", dpi=200)
    plt.close(fig)

    # --- figure 4: 2D depiction
    from rdkit.Chem.Draw import rdMolDraw2D

    d = rdMolDraw2D.MolDraw2DCairo(1100, 800)
    d.drawOptions().addStereoAnnotation = True
    Chem.rdDepictor.Compute2DCoords(heavy)
    rdMolDraw2D.PrepareAndDrawMolecule(d, heavy)
    d.FinishDrawing()
    (HERE / "ReagentA_2d.png").write_bytes(d.GetDrawingText())
    print("figures written")


if __name__ == "__main__":
    main()
