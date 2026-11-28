"""Build the figures used on the summary slide."""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch
from PIL import Image
from rdkit import Chem, RDLogger
from rdkit.Chem import rdDepictor, rdFMCS
from rdkit.Chem.Draw import rdMolDraw2D

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "conformers"))
import cdxml_to_mol

RDLogger.DisableLog("rdApp.*")
ROOT = HERE.parent.parent
OUT = HERE

plt.rcParams.update({"font.size": 7.5, "font.family": "DejaVu Sans",
                     "axes.linewidth": 0.7, "xtick.major.width": 0.7,
                     "ytick.major.width": 0.7, "mathtext.default": "regular"})
BLUE, ORANGE = "#1f4e9c", "#d1603d"
TS = r"$\mathrm{TS}^{\ddagger}$"


def heavy(path):
    return Chem.RemoveHs(cdxml_to_mol.build(str(path), with_nap=True)[0])


def draw(mol, path, atom_cols=None, bond_cols=None, size=(2600, 1100), lw=3.0):
    m = Chem.Mol(mol)
    m.RemoveAllConformers()
    rdDepictor.Compute2DCoords(m, canonOrient=True)
    d = rdMolDraw2D.MolDraw2DCairo(*size)
    o = d.drawOptions()
    o.clearBackground = False
    o.bondLineWidth = lw
    o.minFontSize = 20
    o.maxFontSize = 26
    o.padding = 0.01
    rdMolDraw2D.PrepareAndDrawMolecule(
        d, m, highlightAtoms=list(atom_cols or {}),
        highlightAtomColors=atom_cols or {}, highlightBonds=list(bond_cols or {}),
        highlightBondColors=bond_cols or {})
    d.FinishDrawing()
    Path(path).write_bytes(d.GetDrawingText())
    im = Image.open(path)
    im = im.crop(im.getbbox() or (0, 0, im.width, im.height))
    pad = Image.new("RGBA", (im.width + 12, im.height + 12), (255, 255, 255, 0))
    pad.paste(im, (6, 6))
    pad.save(path)


def reaction_figure():
    reac, prod = heavy(ROOT / "ReagentA.cdxml"), heavy(ROOT / "ProductA.cdxml")
    mcs = rdFMCS.FindMCS([reac, prod], atomCompare=rdFMCS.AtomCompare.CompareElements,
                         bondCompare=rdFMCS.BondCompare.CompareAny, timeout=180)
    q = Chem.MolFromSmarts(mcs.smartsString)
    r2p = dict(zip(reac.GetSubstructMatch(q), prod.GetSubstructMatch(q)))

    blue, red, green = (0.62, 0.79, 0.94), (0.96, 0.72, 0.70), (0.66, 0.86, 0.62)
    a_cols = {0: blue, 1: blue, 2: blue, 3: blue, 30: red, 31: red}
    b_cols = {}
    for b in reac.GetBonds():
        if {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} <= {0, 1, 2, 3}:
            b_cols[b.GetIdx()] = blue
    draw(reac, OUT / "reac.png", a_cols, b_cols)

    p_cols, p_bcols = {}, {}
    p2r = {p: r for r, p in r2p.items()}
    for b in prod.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in p2r and j in p2r and reac.GetBondBetweenAtoms(p2r[i], p2r[j]) is None:
            p_bcols[b.GetIdx()] = green
            p_cols[i] = p_cols[j] = green
    draw(prod, OUT / "prod.png", p_cols, p_bcols)

    fig = plt.figure(figsize=(12.63, 1.82), dpi=320)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 12.63)
    ax.set_ylim(0, 1.82)
    ax.axis("off")

    def place(path, cx, cy, h):
        img = plt.imread(OUT / path)
        ih, iw = img.shape[:2]
        w = h * iw / ih
        ax.imshow(img, extent=[cx - w / 2, cx + w / 2, cy - h / 2, cy + h / 2], zorder=1)
        return w

    w1 = place("reac.png", 3.75, 1.06, 1.4)
    w2 = place("prod.png", 8.95, 1.06, 1.4)
    x0, x1 = 3.75 + w1 / 2 + 0.18, 8.95 - w2 / 2 - 0.18
    ax.add_patch(FancyArrowPatch((x0, 1.06), (x1, 1.06), arrowstyle="-|>",
                                 mutation_scale=14, lw=1.8, color="#222222"))
    ax.text((x0 + x1) / 2, 1.22, "intramolecular Diels-Alder\n" + r"6$\pi$, suprafacial",
            ha="center", va="bottom", fontsize=8.6, color="#222222", linespacing=1.2)
    ax.text(3.75, 0.08, "Reagent A", ha="center", fontsize=10, weight="bold", color="#222222")
    ax.text(8.95, 0.08, "Product A   (C592 R, C595 S)", ha="center", fontsize=10,
            weight="bold", color="#222222")
    fig.savefig(OUT / "reaction.png", facecolor="white")
    plt.close(fig)


def profile_figure():
    labels = ["Reagent A\n(min.)", "folded\nreactant", TS, "product"]
    xtb = [0.0, 5.5, 16.3, -47.9]
    b97 = [0.0, 7.3, 24.7, -19.9]
    x = np.arange(4)
    fig, ax = plt.subplots(figsize=(4.09, 1.72), dpi=400)
    w = 0.36
    ax.bar(x - w / 2, xtb, w, color=BLUE, label="GFN2-xTB", zorder=3)
    ax.bar(x + w / 2, b97, w, color=ORANGE, label="B97-3c", zorder=3)
    for xi, v in zip(x - w / 2, xtb):
        ax.text(xi, v + (1.6 if v >= 0 else -1.6), f"{v:.1f}", ha="center",
                va="bottom" if v >= 0 else "top", fontsize=6.2, color=BLUE)
    for xi, v in zip(x + w / 2, b97):
        ax.text(xi, v + (1.6 if v >= 0 else -1.6), f"{v:.1f}", ha="center",
                va="bottom" if v >= 0 else "top", fontsize=6.2, color=ORANGE)
    ax.axhline(0, color="#333333", lw=0.8, zorder=2)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=6.6)
    ax.set_ylabel(r"$E$ / kcal mol$^{-1}$", fontsize=7)
    ax.set_ylim(-56, 33)
    ax.set_xlim(-0.55, 3.55)
    ax.legend(fontsize=6.2, frameon=False, loc="lower left", ncol=2,
              handlelength=1.2, columnspacing=0.9, borderpad=0.1)
    ax.grid(axis="y", color="#dddddd", lw=0.5, zorder=0)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=6.4, length=2)
    fig.tight_layout(pad=0.25)
    fig.savefig(OUT / "profile.png", facecolor="white")
    plt.close(fig)


def face_figure():
    d = [3.0, 2.6, 2.3]
    same = [16.2, -46.9, -51.2]
    other = [36.3, 57.3, 73.3]
    fig, ax = plt.subplots(figsize=(4.09, 1.85), dpi=400)
    ax.plot(d, same, "o-", color=BLUE, lw=1.5, ms=3.5, label="face A (drawn)")
    ax.plot(d, other, "s-", color=ORANGE, lw=1.5, ms=3.5, label="face B (opposite)")
    ax.axhline(24.7, color=BLUE, ls=":", lw=1.0)
    ax.text(3.06, 26.0, "face-A TS (B97-3c)", fontsize=5.8, color=BLUE, ha="left")
    ax.annotate("", xy=(2.99, 24.7), xytext=(2.99, 36.3),
                arrowprops=dict(arrowstyle="<->", lw=1.0, color="#333333"))
    ax.text(2.93, 30.5, r"$\Delta\Delta E^{\ddagger}\geq17.5$", fontsize=6.2,
            color="#333333", ha="right", va="center")
    ax.set_xlabel(r"forming distance $d$(C-N) = $d$(C-C) / $\AA$", fontsize=6.8)
    ax.set_ylabel(r"$\Delta E$ / kcal mol$^{-1}$", fontsize=7)
    ax.invert_xaxis()
    ax.set_xlim(3.12, 2.18)
    ax.set_ylim(-60, 82)
    ax.legend(fontsize=6.2, frameon=False, loc="upper left", handlelength=1.2)
    ax.grid(color="#e2e2e2", lw=0.5)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=6.4, length=2)
    ax.text(2.24, -55, "face B: repulsive, no TS", fontsize=6.0, color=ORANGE)
    fig.tight_layout(pad=0.25)
    fig.savefig(OUT / "face.png", facecolor="white")
    plt.close(fig)


def ts_figure():
    import make_report as mr
    xyz = HERE.parent / "ts" / "preTS_03_ts.xyz"
    L = xyz.read_text().splitlines()
    p = np.array([[float(x) for x in l.split()[1:4]] for l in L[2:2 + int(L[0])]])
    m = Chem.RemoveHs(heavy(ROOT / "ReagentA.cdxml"))
    m.RemoveAllConformers()
    conf = Chem.Conformer(m.GetNumAtoms())
    for i in range(m.GetNumAtoms()):
        conf.SetAtomPosition(i, p[i].tolist())
    m.AddConformer(conf, assignId=True)

    fig = plt.figure(figsize=(4.0, 1.6), dpi=400)
    ax = fig.add_subplot(111, projection="3d")
    ax.set_position([0, 0, 1, 1])
    mr.draw3d(ax, m, elev=16, azim=-64)
    try:
        ax.set_box_aspect((1, 1, 1), zoom=1.25)
    except TypeError:
        pass
    for i, j, lab, dy in ((0, 33, "3.03", -0.25), (3, 34, "2.89", 0.25)):
        ax.plot(*zip(p[i], p[j]), color="#d02020", lw=2.0, ls=(0, (3, 2)), zorder=6)
        mid = (p[i] + p[j]) / 2
        ax.text(mid[0], mid[1], mid[2] + dy, lab, fontsize=6.5, color="#a00000")
    ax.set_title(r"$\mathrm{TS}^{\ddagger}$ (preTS_03): C-N 3.03 / C-C 2.89 $\AA$",
                 fontsize=7.2, pad=-4)
    fig.savefig(OUT / "ts_small.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    reaction_figure()
    profile_figure()
    face_figure()
    ts_figure()
    for f in ("reaction.png", "profile.png", "face.png", "ts_small.png"):
        print(f, (OUT / f).stat().st_size)
