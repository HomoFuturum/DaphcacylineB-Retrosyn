# IMDA reaction of ReagentA -> ProductA

Intramolecular Diels-Alder between the diene (C592=C593-C594=C595, with a
C592-CH3) and the N-methylidene imine (C679=N671-C670) of ReagentA, giving the
polycyclic product of `DA/ProductA.cdxml`. Workflow: reaction assignment from
the product, geometric screening of the 245 GFN2 conformers, constrained
pre-TS optimisations with ORCA GFN2-xTB, transition-state search with frequency
and IRC validation, and B97-3c single points for the activation energies.

Atom labels in text are the CDXML labels of ReagentA; heavy-atom indices used
in the scripts are C592 = 0, C593 = 1, C594 = 2, C595 = 3, N671 = 30,
C679 = 31 (heavy) and 33/34 in the 93-atom model.

Headline results:

* Five XTB2 transition states, each with one imaginary frequency
  (-375 to -382 cm^-1), validated by IRC; they connect the folded reactant
  conformer to the drawn (C592 R, C595 S) product.
* Ea = 16.2-19.3 kcal/mol (XTB2), 24.7 kcal/mol at B97-3c after DFT relaxation
  of the TS (from the global minimum; 17.4 from the pre-organised conformer).
* Reaction energy -19.9 kcal/mol (B97-3c).
* The opposite diene face has no accessible transition state: Ea(opposite) is at
  least 36 (XTB2) / 42 (B97-3c) kcal/mol, i.e. Delta-delta-E-double-dagger
  >= 17.5-20 kcal/mol and > 99.9999 % de for the drawn diastereomer.

## 1. Reaction assignment

Matching the product graph onto ReagentA (`DA/conformers/map_product.py`):

| change | atoms |
|---|---|
| new C-N bond | C592 - N671 |
| new C-C bond | C595 - C679 |
| C592=C593 -> single | |
| C593-C594 -> double | |
| C594=C595 -> single | |
| N671=C679 -> single | |

The new six-membered ring C592-C593-C594-C595-C679-N671 is fused at C594-C595 to
the existing five-membered ring, and together with the N-CH2-C14-C11-C6 tether it
closes a nine-membered macrocycle. The two new stereocentres are C592 = R and C595 = S,
formed suprafacially.

## 2. Screening of the conformer ensemble

Criteria (93-atom GFN2 conformers): `d1 = d(C592···N671)`,
`d2 = d(C595···C679)`, diene torsion (s-cis ~ 0°), diene/imine plane angle,
approach angle of each forming bond to the diene normal, same-face flag, and the
CIP labels obtained by closing the two bonds on the 3D geometry.

* 236/245 conformers are suprafacial, median `dmax` 6.5 Å (ensemble dominated
  by extended conformers).
* 60 conformers close to the drawn product (C592 R, C595 S) and have an s-cis
  diene; best aligned `d1` 4.6 Å, `d2` 3.1 Å, plane angle 11-24°, torsion
  -34 to -38°, 5.5-9 kcal/mol above the global minimum.
* The global minimum (0.0) is s-cis but the imine is perpendicular (84°) and
  closes to the wrong (S/R) diastereomer.

## 3. Pre-TS optimisation (ORCA, GFN2-xTB)

Six candidates (geometric score = half the sum of the forming distances + 2 % of
the alignment angles, >1.5 Å RMSD apart) were optimised with `! XTB2 OPT`
holding `d1`/`d2` at 3.0 -> 2.6 -> 2.3 Å. All 18 jobs converged. At 3.0 Å all
six relax to the same pre-TS fold:

| candidate | E(XTB2) / Eh | rel / kcal·mol⁻¹ | d1, d2 / Å | diene tors / ° | plane / ° | approach / ° |
|---|---|---|---|---|---|---|
| preTS_04 | -129.618088 | 0.0 | 3.00, 3.00 | -11.3 | 2.2 | 47.7 |
| preTS_03 | -129.618033 | 0.0 | 3.00, 3.00 | -11.3 | 2.2 | 47.7 |
| preTS_05 | -129.616928 | 0.7 | 3.00, 3.00 | -11.4 | 2.0 | 47.7 |
| preTS_06 | -129.615653 | 1.5 | 3.00, 3.00 | -10.9 | 1.9 | 47.6 |
| preTS_02 | -129.613485 | 2.9 | 3.00, 3.00 | -9.0 | 1.7 | 47.3 |
| preTS_01 | -129.610689 | 4.6 | 3.00, 3.00 | -9.4 | 19.0 | 42.9 |

All keep the seven original stereocentres, the intact diene/imine and have no
heavy-atom contact < 1.55 Å. The constrained scan (preTS_04) is monotonic
(3.0 Å -129.6181 -> 2.6 Å -129.7182): below 3.0 Å the bond lengths switch to the
product pattern, so 3.0 Å is the last reactant-like point.

## 4. B97-3c single points of the pre-TS

Relative to the ReagentA minimum (B97-3c, -1907.493222 Eh):

| structure | E / Eh | ΔE / kcal·mol⁻¹ |
|---|---|---|
| preTS_01 | -1907.452666 | +25.5 |
| preTS_03 | -1907.448459 | +28.1 |
| preTS_04 | -1907.447869 | +28.5 |
| preTS_02 | -1907.447828 | +28.5 |
| preTS_05 | -1907.447195 | +28.9 |
| preTS_06 | -1907.446021 | +29.6 |

## 5. Transition states: search, frequencies and IRC (XTB2)

Each pre-TS was used as the OptTS start (`! XTB2 OptTS`, analytic Hessian).
All six converged, each with exactly **one** imaginary frequency:

| path | ν(imag) / cm⁻¹ | d(C-N), d(C-C679) / Å | bond pattern | verdict |
|---|---|---|---|---|
| preTS_02 | -381.9 | 3.03, 2.89 | reactant | DA TS |
| preTS_03 | -375.7 | 3.03, 2.89 | reactant | DA TS |
| preTS_04 | -376.1 | 3.03, 2.89 | reactant | DA TS |
| preTS_05 | -377.6 | 3.03, 2.89 | reactant | DA TS |
| preTS_06 | -375.3 | 3.03, 2.89 | reactant | DA TS |
| preTS_01 | -46.7 | 3.6-4.4 | reactant | *conformational* saddle |

The TS is early and synchronous: both forming bonds are 2.9-3.0 Å, the diene
and imine are still intact (C1=C2 1.41, C=N 1.29 Å). The imaginary mode of the
DA TS is dominated by the reacting atoms - normalised displacements
C592 0.44, C679 0.41, N671 0.34, C595 0.26 (37 % of the total motion) - i.e. a
concerted C-N/C-C forming vibration.

IRC (30 steps per direction, `%irc MaxIter 30`) confirms the connectivity:
one branch goes to the product basin (d 2.53/2.45 Å, C1=C2 1.33, C=N 1.46, E ≈
-129.716 Eh) and the other back to a folded reactant conformer (d 3.4/3.2 Å,
diene intact). Unconstrained optimisation of the reactant-side endpoint gives
-129.635186 Eh, i.e. the original folded conformer (+5.5 kcal/mol above the
global minimum) - the expected consistency check. Closing the two bonds on the
product-side endpoint and re-assigning the CIP labels gives C592 = R,
C595 = S with all seven original centres unchanged (5 R, 6 S, 7 S, 10 S,
11 R, 14 S, 23 S), i.e. the IRC leads to exactly the drawn diastereomer.

preTS_01 is not a DA TS: both IRC branches return to reactant-like structures
(both endpoints retain d(C-N) > 3.6 Å), consistent with its tiny imaginary
frequency. It is a conformational saddle and is excluded from the kinetics.

## 6. Activation energies

Reference energies (XTB2): reactant minimum -129.643904 Eh (ZPE 0.785715), TS
energies as in the table; B97-3c (single point): reactant -1907.493222 Eh.

| path | ν(imag) | Ea(XTB2) | Ea+ZPE | ΔG‡(298 K) | Ea(B97-3c) |
|---|---|---|---|---|---|
| preTS_02 | -381.9 | 19.25 | 19.99 | 20.67 | 30.29 |
| preTS_03 | -375.7 | 16.26 | 17.02 | 18.57 | 29.96 |
| preTS_04 | -376.1 | 16.23 | 16.98 | 18.63 | 30.33 |
| preTS_05 | -377.6 | 16.96 | 17.49 | 19.03 | 30.78 |
| preTS_06 | -375.3 | 17.80 | 18.40 | 19.76 | 31.43 |
| preTS_01* | -46.7 | 16.19 | 16.36 | 17.22 | 15.53 |

`*` conformational saddle, not the cycloaddition TS.
Ea(XTB2) and Ea(B97-3c) are electronic energies (kcal/mol) relative to the
global ReagentA minimum; Ea+ZPE adds the XTB2 zero-point correction; ΔG‡ uses
the XTB2 thermochemistry at 298.15 K. Ea(B97-3c) is a single point on the XTB2
geometry (B97-3c//XTB2).

Reaction energies:

| level | product (closed) | product conformer (open, C-N 2.4 Å) |
|---|---|---|
| XTB2 | -47.9 kcal/mol | -53.7 kcal/mol |
| B97-3c//XTB2 | -19.9 kcal/mol | -22.8 kcal/mol |

Interpretation: the cycloaddition is thermally allowed (suprafacial 6π) with a
computed barrier of **~16-19 kcal/mol at GFN2-xTB** and **~25-30 kcal/mol at
B97-3c** (24.7 after DFT relaxation of the TS, 30.0 as a single point on the
XTB2 geometry); the five DA transition states are energetically degenerate
within ~1.5 kcal/mol in both methods, so the pathways are kinetically
equivalent and the reaction proceeds through whichever folded conformer is
populated.

Barrier from the reacting (folded) conformer. The IRC reactant endpoint relaxes
to a folded conformer 5.5 kcal/mol (XTB2) / 7.3 kcal/mol (B97-3c,
-1907.481614 Eh) above the global minimum, i.e. ~7 kcal/mol of the apparent
barrier is a conformational pre-equilibrium:

| reference | Ea(XTB2) | Ea(B97-3c) |
|---|---|---|
| global ReagentA minimum | 16.2 | 30.0 |
| folded reacting conformer | 10.8 | 22.7 |

So the intrinsic cycloaddition barrier is **~23 kcal/mol (B97-3c)** for the
pre-organised conformer, and the overall barrier from the most stable conformer
is ~30 kcal/mol.

B97-3c relaxation of the transition state. The activation energies above use
B97-3c energies on the XTB2 geometries. A constrained B97-3c optimisation of the
preTS_03 TS (both forming bonds fixed at 3.03/2.89 Å, `! B97-3c OPT LooseOpt`)
converges to **-1907.45394 Eh**, 5.3 kcal/mol below the single point on the XTB2
geometry. With that geometry:

| reference | Ea(B97-3c, relaxed TS) |
|---|---|
| global ReagentA minimum | 24.7 |
| folded reacting conformer | 17.4 |

The constrained relaxation is the best estimate of the DFT barrier obtained
here: **Ea ≈ 25 kcal/mol** from the global minimum (ΔG‡ ≈ 27 kcal/mol with the
XTB2 thermal correction).

Caveats of the numbers:
* GFN2-xTB underestimates the barrier (16-19 vs 25-30 kcal/mol) and overestimates
  the exothermicity (-48 vs -20 kcal/mol); the B97-3c values are the better
  estimate.
* On the XTB2 surface the product basin is an *open* complex (C-N 2.4-2.5 Å);
  XTB2 does not describe this strained C-N bond quantitatively. The IRC still
  connects reactant and product basins (bond pattern change + energy minimum).
* The DFT TS relaxation is a *constrained* optimisation (forming bonds frozen at
  the XTB2 distances), not a full OptTS: the true B97-3c TS may be slightly
  lower. The unconstrained P-RFO OptTS (`ts/b97_ts03/`) stopped silently after
  the first SCF on this build; a DFT-level imaginary frequency would need a full
  B97-3c Hessian (~39 h serial) or MS-MPI.

## 7. Opposite-face approach and diastereoselectivity

The diene has two faces. Face A is the one used by the drawn product
(C592 R / C595 S); attack on face B gives the (S,R) or (S,S) diastereomers
(which of the two depends on the orientation of the imine). The four possible
outcomes map onto the geometry as follows (sign of the imine atoms relative to
the diene normal, drawn TS = (-,-)):

| diene face | imine orientation | new centres | best folding conformer |
|---|---|---|---|
| A (-,-) | drawn | R, S | rank 123, +5.5 kcal, d 4.63/3.13, plane 21°, approach 50° |
| A (-,-) | flipped | R, R | rank 197, +6.7 kcal, d 5.32/3.45, plane 44°, approach 76° |
| B (+,+) | flipped | S, S | rank 2, +0.6 kcal, d 4.57/4.22, plane 31°, approach 87° |
| B (+,+) | drawn | S, R | rank 122, +5.5 kcal, d 5.12/4.19, plane 88°, approach 72° |

Only the drawn combination combines a small folding energy with good orbital
alignment (approach 50° to the diene normal, imine/diene planes 21° apart). The
face-B conformers are either far apart or approach in the diene plane
(approach 72-87°).

An ETKDG search of 3107 conformers gives 243 conformers with both forming
atoms within 5 Å and an s-cis diene - **all 243 are face A**. The GFN2 ensemble
behaves the same way (60 product-directed folds, all face A; the face-B
conformers are all extended). The reason is structural: the imine is attached
through N-CH2-C15-C12-C7-C595, i.e. the tether is fused into the ring system, so
the imine can only fold over one face of the diene.

Forcing the second face. The best face-B conformer (rank 122) was optimised
with the two forming distances constrained:

| structure | d(C-N)=d(C-C) / Å | plane / ° | E(XTB2) | ΔE(XTB2) | E(B97-3c) | ΔE(B97-3c) |
|---|---|---|---|---|---|---|
| face A pre-TS (preTS_04) | 3.00 | 2.2 | -129.618088 | +16.2 | -1907.447869 | +28.5 |
| face A TS | 3.03/2.89 | - | -129.617994 | +16.3 | -1907.453940 | +24.7 |
| face B (rank 122) | 3.00 | 68.7 | -129.585965 | +36.3 | -1907.426040 | +42.2 |
| face B | 2.60 | 45.6 | -129.552525 | +57.3 | - | - |
| face B | 2.30 | 39.2 | -129.527000 | +73.3 | - | - |

(ΔE relative to the ReagentA global minimum in the same method.)

The face-B surface is purely repulsive: energy rises by 21 kcal/mol from 3.0 to
2.6 Å and by another 16 kcal/mol from 2.6 to 2.3 Å, while the face-A surface
falls by 63 kcal/mol over the same interval. Consequently:

* OptTS started from the face-B 3.0 Å structure converges to a **minimum with no
  imaginary frequency** (the imine drifts back to 5.0/4.2 Å): there is no
  stationary opposite-face transition state in this region.
* Starting from the alternative face-B folding conformer (rank 64) the OptTS
  likewise finds no saddle.
* The lowest-energy face-B conformer (rank 2, (S,S)) does not even survive the
  3.0 Å constraint: it relaxes onto the **face-A** pre-TS (plane angle 2.2°).
  The best (R,R) conformer (rank 197, same face but flipped imine) behaves the
  same way (plane 36° at 3.0 Å, drawn (R,S) labels). In other words the PES
  funnels every reactive arrangement into the drawn channel.

Summary of the four possible outcomes, all probed with the same constrained
protocol (3.0 -> 2.6 -> 2.3 Å):

| diastereomer | diene face / imine orientation | outcome |
|---|---|---|
| R,S (drawn) | A / drawn | genuine TS, Ea = 16.3 (XTB2) / 24.7 (B97-3c) |
| R,R | A / flipped | collapses to R,S at 3.0 Å |
| S,S | B / flipped | collapses to R,S at 3.0 Å |
| S,R | B / drawn | stays on face B only at >= +36 kcal, no TS |

Diastereoselectivity. Taking the constrained face-B point as a lower bound for
the competing barrier: Ea(B) ≥ 36 kcal/mol (XTB2) and ≥ 42 kcal/mol
(B97-3c, single point at 3.0 Å), against Ea(A) = 16.3 / 24.7 kcal/mol. Hence

  ΔΔE‡ ≥ 20.1 kcal/mol (XTB2), ≥ 17.5 kcal/mol (B97-3c),

which corresponds to a diastereomer ratio K = exp(-ΔΔG‡/RT) of ~10^-13 at 298 K
(~10^-10 even at 400 K), i.e. **> 99.999999 % de**: the drawn (C592 R, C595 S)
product is formed exclusively at any practical temperature. This is a case of
complete substrate control - the ring-fused tether locks the diene face, and no
amount of conformational search (245 GFN2 + 3107 ETKDG conformers) produces a
competitive opposite-face arrangement.

Stereochemistry of the drawn product. The new centres are C592 = R, C595 = S,
reproduced by all face-A DA pathways (attack from the face opposite the C592
methyl) and confirmed by closing the two bonds on the IRC product endpoint.
Apparent differences at some inherited centres between ReagentA and ProductA are
CIP re-assignment effects of the changed ring topology, not inverted centres:
the TS closure preserves all seven original centres.

## 8. Files

```
DA/orca/
  preTS/preTS_01..06.xyz             starting geometries
  runs/preTS_XX_d{3.0,2.6,2.3}/      constrained XTB2 jobs
  preTS_optimised/*_xtb2.xyz         pre-TS geometries (3.00 Å)
  ts/preTS_XX_optts/                 XTB2 OptTS jobs
  ts/preTS_XX_ts.xyz                 TS geometries
  ts/preTS_XX_tsfreq/                TS frequency jobs (1 imaginary mode)
  ts/preTS_XX_irc/                   IRC jobs (30 steps each way)
  ts/b97_ts03/                       B97-3c unconstrained OptTS (aborted)
  ts/b97_ts03c/                      B97-3c constrained TS relaxation (final)
  otherface/forced/rank*/            forced opposite-face distance scans
  otherface/ts_other*/               OptTS from opposite-face structures (no saddle)
  otherface/opposite_candidates.sdf  ETKDG hits (all were face A)
  otherface_profile.csv              face A vs face B energies
  ref/                               product minimum, IRC endpoints, reactant freq
  dft_sp/, dft_sp_ts/                B97-3c single points (+ folded reactant,
                                     + opposite face 3.0 A)
  activation_energies.csv            summary table
  preTS_structure.png, ts_irc.png    figures
  other_face.png                     face A / face B comparison
  IMDA_summary_slide.pptx            one-slide summary deck (PNG preview alongside)
  slide/                             deck sources (make_slide_assets.py, make_slide.py)
  run_orca_pretS.py, scan_and_product.py, run_ts_all.py, run_irc_all.py,
  run_dft_sp.py, run_dft_ts.py, run_ref.py, summarize_ea.py,
  analyze_prets.py, plot_prets.py, plot_ts.py, build_product.py,
  search_other_face.py, run_other_face.py, run_other_ts.py, plot_other_face.py
DA/conformers/
  map_product.py, screen_imda.py, pick_pretS.py, ...
```

## 9. Next steps

* Optional: full B97-3c OptTS at the relaxed geometry. The unconstrained
  P-RFO attempt (`ts/b97_ts03/`) stopped silently after the first SCF on this
  build (nothing in `.err`, no event-log entry); retry it with MS-MPI or with
  `%geom ReCalc_Hess 5` if a true DFT TS (and DFT imaginary frequency) is
  needed.
* A B97-3c frequency check needs MS-MPI (a serial numerical Hessian of 93 atoms
  is ~39 h).
* Install MS-MPI to parallelise ORCA (`%pal nprocs 8`); all jobs are serial now.
* Optional: DFT (B97-3c) constrained scan 3.0 -> 2.9 -> 2.8 Å to locate the
  barrier maximum at the DFT level without a full Hessian.
