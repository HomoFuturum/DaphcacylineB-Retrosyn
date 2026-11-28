# Repository notes

Computational-chemistry repository for a Daphcalycine B retrosynthesis project
(Windows 11, PowerShell). Layout: `DA/` (Diels-Alder reagent/product structures,
conformer search, ORCA IMDA study), `data/` (target molecule and retrosynthesis
inputs), `docs/` (literature notes, PDFs kept locally only), `gaussian/` (early
B3LYP/6-31G(d) attempt). `README.md` is the entry point.

## Environment

* No conda, WSL or Docker on this machine.
* **xTB 6.8.0** (official Windows build) installed at
  `E:\Program\xtb-6.8.0\bin\xtb.exe`, `bin` added to the user `PATH`.
  It writes its banner to stderr, so PowerShell reports it as an error record;
  append `2>&1` and ignore the red text.
* **CREST is not available for Windows** (conda-forge ships linux/osx only).
  Use the xTB-based conformer protocol in `DA/conformers` instead.
* Python: `.venv\Scripts\python.exe` (3.12, RDKit 2026.9.2, numpy, matplotlib).
  Use that interpreter explicitly; the default `python` is a bare uv cache
  interpreter without pip or RDKit.
* Gaussian 16W and GaussView are in `E:\Program`.
* **ORCA 6** at `E:\Program\Orca` (`ORCADIR` set, `orca.exe` on `PATH`).
  There is no MS-MPI runtime, so `%pal nprocs` aborts the run ("mpiexec not
  found") - ORCA runs serially. Run several serial jobs in parallel instead.
  ORCA writes its main output to stdout (no `<name>.out`), so redirect it:
  `cmd /c "orca job.inp > job.console.txt 2>&1"`.
  `! XTB2` (GFN2-xTB) and `! B97-3c` work; B97-3c single point on a 93-atom
  molecule takes ~250 s serially.
* ORCA XTB2 frequencies use an *analytical* Hessian here (52 s for 93 atoms),
  so `! XTB2 FREQ`, `! XTB2 OptTS` and `! XTB2 IRC` are cheap.
  - `! XTB2 OptTS` needs `%geom Calc_Hess true end` (otherwise no Hessian).
  - Reusing a Hessian: `%geom InHess Read InHessName "x.hess" end`
    (`Hess_Filename` is rejected by this build).
  - IRC block: only `MaxIter` works; `PrintTrajectory` is rejected.
    Endpoints land in `<job>_IRC_F.xyz` / `_IRC_B.xyz`; the energy table is
    printed twice with repeated step numbers - the first block is the product
    side, the second the reactant side.
  - The imaginary mode can be read from the `NORMAL MODES` matrix: block 2
    (rows 279-557 for 93 atoms), column 0 = mode 6.
* XTB2 quirk for this system: the IMDA product is an *open* complex
  (C592-N671 ~2.4-2.5 A) on the GFN2 surface, and XTB2 overestimates the
  exothermicity (~-48 vs -20 kcal/mol at B97-3c). Do not trust XTB2 reaction
  energies here - use B97-3c.

## Gotchas

* PowerShell mangles multi-line `python -c` commands and does not support
  `<<` heredocs. Write a `.py` file and run it instead.
* CDXML y coordinates grow downwards; flip y when building a mol block or the
  perceived stereochemistry becomes the enantiomer.
* Version control: work on branch `imda-study`, remote
  `HomoFuturum/DaphcacylineB-Retrosyn`. Raw ORCA/Gaussian output, the venv and
  the reference PDFs are git-ignored (see `.gitignore`); curated geometries and
  energy tables are tracked.

## Conformer search

`DA/conformers/` holds the CDXML -> 3D pipeline for `DA/ReagentA.cdxml`
(ETKDG/MMFF sampling, GFN2-xTB optimisation, RMSD clustering). See
`DA/conformers/REPORT.md`; results are in `DA/conformers/results_final/`.
