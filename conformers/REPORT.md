# ReagentA conformer search

`DA/ReagentA.cdxml` → 3D conformer ensemble at the GFN2-xTB level of theory.

## Software installed

| item | version | location |
|---|---|---|
| xTB | 6.8.0 (official Windows x86_64 build) | `E:\Program\xtb-6.8.0\bin\xtb.exe` (added to the user `PATH`) |
| RDKit | 2026.9.2 (Python 3.12 venv) | `E:\RetrosynthesisContest\.venv` |

CREST has no Windows build (conda-forge ships linux/osx only), so the search uses
the standard xTB-based replacement for CREST: RDKit ETKDGv3 sampling + MMFF
pre-optimisation, followed by GFN2-xTB geometry optimisation of every unique
starting structure and RMSD clustering of the optimised ensemble.

## Molecule

* Parsed directly from the CDXML (own reader, `cdxml_to_mol.py`): atoms, bond
  orders, 2D coordinates and wedge/hash bonds are converted to a mol block, so
  the drawn stereochemistry is kept. All seven stereocentres reproduce the
  configurations of the drawing.
* The `ONap` superatom is expanded to a 2-naphthylmethyl (NAP) ether
  (`-O-CH2-C10H7`), in line with the NAP-deprotection reference in `Reference.md`.
  C618 is the acetal carbon of the NAP-protected lactol; its R/S tag from RDKit
  differs from ChemDraw's label only because ChemDraw assigned it to the
  `ONap` pseudo-atom (different CIP priorities after expansion) — the 3D
  geometry follows the drawn wedge.
* Formula `C38H49NO5`, neutral, singlet, 599.8 g/mol, 44 heavy atoms,
  9 rotatable bonds. Functional groups: 5-7-5 fused carbocycle, vinyl group,
  tertiary alcohol, `tBu` propanoate, NAP-protected cyclic lactol,
  `-CH2-N=CH2` (N-methylidene) side chain.

## Protocol

1. ETKDGv3 embedding, two independent seeds: 1517 and 2220 conformers
   (pruned at 0.2 Å).
2. MMFF94 optimisation of every conformer.
3. Greedy heavy-atom RMSD pruning (0.5 Å) + MMFF energy ordering → 150 and 200
   starting structures.
4. GFN2-xTB `--opt tight` (gas phase, charge 0, 22 jobs in parallel), all
   converged; stereochemistry re-checked from the 3D coordinates (preserved in
   316/316 structures).
5. Merge the two runs (316 structures) and cluster the optimised geometries at
   0.35 Å heavy-atom RMSD → **245 unique conformers**, 0.00–9.91 kcal/mol.

## Results

Global minimum: −129.643896 Eh. Boltzmann populations at 298 K (GFN2 energy):

| rank | ΔE / kcal·mol⁻¹ | ΔE / kJ·mol⁻¹ | population |
|---:|---:|---:|---:|
| 1 | 0.00 | 0.00 | 21.8 % |
| 2 | 0.60 | 2.50 | 8.0 % |
| 3 | 0.60 | 2.50 | 8.0 % |
| 4 | 0.78 | 3.27 | 5.8 % |
| 5 | 0.79 | 3.32 | 5.7 % |
| 6 | 0.84 | 3.50 | 5.3 % |
| 7 | 0.85 | 3.57 | 5.2 % |
| 8 | 0.87 | 3.63 | 5.1 % |
| 9 | 1.14 | 4.77 | 3.2 % |
| 10 | 1.16 | 4.86 | 3.1 % |
| 11 | 1.18 | 4.93 | 3.0 % |
| 12 | 1.29 | 5.39 | 2.5 % |
| 13 | 1.31 | 5.47 | 2.4 % |
| 14 | 1.32 | 5.53 | 2.3 % |
| 15 | 1.49 | 6.23 | 1.8 % |

8 conformers lie within 1 kcal/mol, 23 within 2 kcal/mol and 36 within
3 kcal/mol of the minimum.

The low-energy structures differ mainly in the C604–OH orientation, the acetal
C618–O619 and O619–CH2(naphthyl) torsions, the ester O–tBu rotamer and the
`-CH2-N=CH2` orientation. Rotation of the three `tBu` methyl groups gives
degenerate torsion values and does not produce separate conformers. Among the six
lowest structures, only conformer 5 (+0.79 kcal/mol) forms an intramolecular
`O-H···O=C(ester)` hydrogen bond (H···O 1.88 Å), which does not compensate for
the strain it introduces.

## Files

```
DA/conformers/
  cdxml_to_mol.py        CDXML -> RDKit molecule (stereo, NAP expansion)
  run_search.py          embedding + MMFF + GFN2-xTB optimisation + clustering
  merge_runs.py          merge independent runs, final RMSD clustering
  make_report.py         statistics and figures
  torsions.py, hbonds.py analysis helpers
  results_final/
    ReagentA_conformers.sdf   245 ranked conformers (3D, energy properties)
    energies.csv              ranking, kcal/mol, kJ/mol, Boltzmann
    ReagentA_lowest.xyz       global minimum
  energy_landscape.png, lowest_conformer_3d.png, top4_conformers_3d.png,
  ReagentA_2d.png
  results_run1/, results/    raw per-run ensembles (132 and 184 unique)
```

Re-run with:

```
.venv\Scripts\python.exe DA\conformers\run_search.py --nconf 2000 --nkeep 150
.venv\Scripts\python.exe DA\conformers\merge_runs.py
.venv\Scripts\python.exe DA\conformers\make_report.py
```

## Notes

* Energies are gas-phase GFN2-xTB electronic energies. For solution, add
  `--alpb <solvent>` (e.g. `--alpb ch2cl2`) to the xTB command in `run_search.py`.
* Clustering uses heavy-atom RMSD, so conformers that differ only in an O–H
  orientation are merged unless their heavy-atom frames also differ.
* The MMFF pre-screen (0.5 Å / energy ordering) keeps 150–200 of ~2000 embedded
  structures; two independent seeds agreed on the global minimum within
  0.6 kcal/mol, and a third run can be added the same way if a wider search is
  needed.
