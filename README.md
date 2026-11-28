# Daphcalycine B — retrosynthesis and IMDA feasibility study

Computational backup for a retrosynthesis proposal of **Daphcalycine B**, plus a
quantitative feasibility study of its key step: the intramolecular Diels–Alder
reaction (IMDA) of the model substrate **Reagent A** to **Product A**.

![IMDA reaction](DA/orca/slide/reaction.png)

Everything below was computed on one Windows workstation (no cluster): RDKit +
GFN2-xTB (`xtb`) for the conformer ensemble, ORCA 6 for the transition-state work
(GFN2-xTB `OptTS`/`FREQ`/`IRC`, B97-3c for the energies).

## Headline results

* **Reaction assignment.** Concerted, suprafacial 6π IMDA between the diene
  C592=C593–C594=C595 and the N-methylidene imine C679=N671–C670. Two new bonds
  (C592–N671, C595–C679) close a six-membered ring fused to the existing
  five-ring and, together with the N–CH2–C14–C11–C6 tether, a nine-membered
  macrocycle. The product is the drawn `DA/ProductA.cdxml` with new
  stereocentres **C592 = R, C595 = S**; all seven original stereocentres are
  retained.
* **Five transition states** located with GFN2-xTB `OptTS`; each has exactly one
  imaginary frequency (−375 … −382 cm⁻¹) and is connected to the folded
  reactant and to the product basin by IRC.
* **Barriers**

  | quantity (kcal mol⁻¹) | GFN2-xTB | B97-3c |
  |---|---|---|
  | Ea, from the global minimum | 16.2 – 19.3 | **24.7** (24.7 after DFT TS relaxation; ~30 as a single point on the XTB2 geometry) |
  | Ea, from the pre-organised (folded) conformer | 10.8 | 17.4 |
  | ΔG‡(298 K), XTB2 thermal correction | 18.6 – 20.7 | — |
  | ΔE of reaction | −47.9 | **−19.9** |

* **Face selectivity.** The opposite diene face is not viable: the constrained
  approach is repulsive (+36 XTB2 / +42 B97-3c kcal mol⁻¹ at 3.0 Å) and `OptTS`
  finds no saddle there (it collapses to a minimum, imine drifting to 4.2–5.0 Å).
  No reactive conformation of the opposite face exists in either ensemble
  (245 GFN2 conformers; 3107 ETKDG conformers screened), and (S,S)/(R,R) starts
  collapse back onto the drawn TS. ΔΔE‡ ≥ 17.5 – 20 kcal mol⁻¹ → **de > 99.9999 %**.

## Evidence

| transition state (preTS_03) | IRC profile |
|---|---|
| ![TS structure](DA/orca/preTS_structure.png) | ![IRC](DA/orca/ts_irc.png) |

| face A vs. face B approach |
|---|
| ![face comparison](DA/orca/other_face.png) |

## Repository layout

```
README.md                  this file
requirements.txt           Python packages (RDKit, numpy, matplotlib, python-pptx)
AGENTS.md                  lab-notebook style notes: environment quirks, ORCA/xtb usage
docs/Reference.md          literature for the NAP protecting group and the retrosynthesis
docs/papers/               reference PDFs (not redistributed in git)
data/                      target molecule and retrosynthesis inputs (CDXML)
gaussian/                  early B3LYP/6-31G(d) attempt on Daphcalycine B (inputs kept)

DA/                        the Diels–Alder study
  ReagentA.cdxml           model substrate
  ProductA.cdxml           IMDA product as drawn
  conformers/              goal 1 – conformer ensemble of Reagent A
    cdxml_to_mol.py        CDXML → RDKit mol (keeps wedges, expands the ONap superatom)
    run_search.py          ETKDGv3 + MMFF sampling
    screen_imda.py         reactive-geometry screening (d1, d2, torsion, face, CIP)
    pick_pretS.py          selection of six well-separated pre-TS candidates
    make_report.py         shared 3D figure helpers
    results_final/         245 unique GFN2 conformers (SDF + energies)
    results/, results_run1/  the two independent sampling runs merged above
    REPORT.md              full write-up of the conformer search
  orca/                    goal 2 – TS search, validation, energetics
    run_orca_pretS.py      constrained pre-TS scans (d = 3.0/2.6/2.3 Å)
    run_ts_all.py          OptTS + FREQ on the six candidates
    run_irc_all.py         IRC validation
    run_dft_sp.py          B97-3c single points
    run_dft_ts.py          B97-3c TS relaxation
    search_other_face.py   conformer screen of the opposite face
    run_other_face.py      constrained opposite-face scans
    run_other_ts.py        OptTS attempt on the opposite face (fails – no saddle)
    summarize_ea.py        activation energies → activation_energies.csv
    collect_results.py     builds geometries/ and all_energies.csv from the job dirs
    IMDA_REPORT.md         full write-up (assignment, TSs, energetics, selectivity)
    geometries/            curated XYZ structures (reactant, pre-TS, TSs, product, IRC ends)
    all_energies.csv       index of every ORCA job (method, final E, imaginary modes)
    activation_energies.csv, otherface_profile.csv
    *.png                  figures; IMDA_summary_slide.pptx / .png – one-slide summary
    slide/                 sources of that slide (matplotlib + python-pptx)
```

## Computational protocol

1. **Conformers (goal 1)** — ETKDGv3 embedding (two seeds, 1517/2220 structures),
   MMFF94 pre-optimisation, RMSD pruning, GFN2-xTB `--opt tight` on 316 starting
   structures, RMSD clustering → **245 unique conformers** within 2.9 kcal mol⁻¹.
2. **Reaction screening** — every conformer scored on the two forming distances,
   diene s-cis torsion, diene/imine plane angle, approach angle to the diene
   normal and the CIP labels obtained by closing the bonds in 3D. Six
   geometrically distinct candidates taken forward.
3. **Pre-TS and TS** — constrained GFN2-xTB optimisation at d = 3.0 → 2.6 → 2.3 Å,
   then `! XTB2 OptTS` with an analytical Hessian, frequency check, IRC (±30
   steps) and re-optimisation of both IRC endpoints.
4. **Energetics** — B97-3c single points on every stationary point and on the
   pre-TS cluster; B97-3c TS relaxation with the forming bonds fixed;
   ΔG‡ from the XTB2 Hessian.
5. **Selectivity** — opposite-face starting geometry built by reflecting the
   imine through the diene plane, then the same constrained scans and `OptTS`.

## Reproducing

```powershell
py -3.12 -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt

# goal 1 – conformer ensemble
.venv\Scripts\python DA\conformers\run_search.py
.venv\Scripts\python DA\conformers\merge_runs.py
.venv\Scripts\python DA\conformers\screen_imda.py
.venv\Scripts\python DA\conformers\pick_pretS.py

# goal 2 – TSs, IRC, DFT energies (needs orca on PATH)
.venv\Scripts\python DA\orca\run_orca_pretS.py
.venv\Scripts\python DA\orca\run_ts_all.py
.venv\Scripts\python DA\orca\run_irc_all.py
.venv\Scripts\python DA\orca\run_dft_sp.py
.venv\Scripts\python DA\orca\run_dft_ts.py
.venv\Scripts\python DA\orca\summarize_ea.py

# results and figures
.venv\Scripts\python DA\orca\plot_prets.py
.venv\Scripts\python DA\orca\plot_ts.py
.venv\Scripts\python DA\orca\slide\make_slide_assets.py
.venv\Scripts\python DA\orca\slide\make_slide.py
```

The ORCA job directories (`DA/orca/{runs,ts,ref,dft_sp,...}`) are **not** tracked
— they are ~1 GB of stdout. Their geometries and energies are preserved in
`DA/orca/geometries/`, `all_energies.csv` and the two result CSVs, so the numbers
in the reports can be checked without re-running anything.

## Caveats

* GFN2-xTB overestimates the exergonicity of this reaction (the product is an
  open complex on the XTB2 surface; `DA/orca/IMDA_REPORT.md` §6). The B97-3c
  values (−19.9 kcal mol⁻¹) are the ones to quote.
* B97-3c energies are single points on XTB2 geometries except for the TS, which
  was relaxed with the two forming bonds constrained.
* The opposite-face result is a *negative* result obtained by constrained scans
  plus a failed `OptTS`; it is reported as a lower bound (ΔΔE‡ ≥ 17.5 kcal mol⁻¹).
* The 3D structures are gas-phase; no solvation or entropy beyond the XTB2
  Hessian is included.

Literature used for the protecting-group and route choices: [`docs/Reference.md`](docs/Reference.md).
