# MHETase WT — Amber-lane matched R/P Systems + first-pass reactive parameters

Built 2026-11-09. Lane: Amber ff14SB + TIP3P + GAFF2/Psi4-RESP, all in OpenMM. This is NOT the OPLS-AA/FFLD lane the original
`build_p3_mhetase_evb.py` gates on; choosing it is a deliberate project change.

## What is here and how far it is verified
| item | file | status |
|---|---|---|
| R and P Systems (84,699 particles, PDB order, PME 1.0 nm, HBonds, rigid water, 9.613 nm box) | `systems/mhetase_AMBER_{R,P}_system.xml` | built; audited |
| SMT/TPA force-field terms (ffxml) | `params/MHETase_SMT_TPA_gaff2.xml` | validated vs tleap prmtop: dE <= 5e-4 kJ/mol, dF <= 0.02 kJ/mol/nm, 4 perturbed geometries |
| RESP charges (HF/6-31G*, single non-optimised endpoint conformer) | `frag/{SMT,TPA}_resp.json` | ff14SB backbone/caps pinned; ring symmetry imposed |
| Four Morse triplets | `p3_evb_parameter_record_AMBER_candidate.json` | gas-phase FIRST PASS |

Audit (R vs P, project atom map): 84,699 mapped atoms; only 22 differ in charge/LJ (Ser225/TPA + reactive water); all other atoms identical.
Net charge -10 e in both (no counter-ions in the supplied solvated coordinates). Mapped masses harmonised to R (TIP3P) values for 3 atoms (<=6e-4 Da).

## Morse triplets (De: wB97X-D/def2-TZVP//def2-SVP gas phase, electronic; r0, curvature from force field)
| pair | r0 nm | De kJ/mol | alpha /nm |
|---|---|---|---|
| break C1-O1 | 0.13621 | 450.4 | 18.07 |
| break water O-H2 | 0.09572 | 507.9 | 21.34 |
| form C1-water O | 0.13556 | 499.1 | 17.35 |
| form Ser O1-H2 | 0.09600 | 449.6 | 22.69 |

## NOT done / open (the record is deliberately marked `morse_prefit_candidate_INCOMPLETE_not_runnable`)
1. Soft-pair C/a (C, O, H), qm cutoff: not derived. Need EVBOpenMM's definition and reference scans.
2. State offset alpha and coupling H12: fitted later from FEP against 18.22 / +2.6 kcal/mol.
3. Morse De are isolated-molecule values (acyl-O/benzoyl-OH likely high by several kcal/mol vs thermochemistry); enzyme environment, oxyanion hole, His528 not represented.
4. Mechanism fidelity (His528 relay, C1-O2 valence) untested; four-pair adapter cannot represent transient NE2-H.
5. EVBOpenMM source was unreachable here: the builder was NOT run. Its route gate must be changed for this lane, and whether EVBOpenMM's
   nonbonded handling tolerates Amber Lorentz-Berthelot mixing (the original assumes OPLS geometric LJ) is UNVERIFIED.
6. Endpoint geometries were prepared under another force field: non-water max force ~6.5e3 kJ/mol/nm. Minimise/equilibrate before dynamics. No MD was run here (1 CPU).
7. RESP is one conformer, not re-optimised; charges are conformer-specific.
8. No reviewer has signed anything.


---
# UPDATE (second pass): status of the six required items
| # | item | status |
|---|---|---|
| 1 | Starting structures | Cause found: unrelaxed thermal snapshot (rms bond scatter 0.033 A, no systematic sign; solvent never relaxed for TIP3P). Both endpoints PARTIALLY minimised (`relax/*_minimised.pdb`): non-water rms force R 171 / P 158, max 3.2k / 1.6k kJ/mol/nm (start ~1.36k rms, 6.4-6.6k max); remaining max force is stiff carboxylate C-O modes, not a parameter fault; active sites intact. NOT converged, NOT shown stable under dynamics (only a 20 fs smoke test). |
| 2 | Charge / ions | Done: 10 Na+ (Joung-Cheatham), identical sites in R and P, both nets 0, 84,679 particles, map regenerated (`structures/`). Neutralise-only is a choice; no added salt. |
| 3 | Improper torsions | No LEaP log supplied; `SMT_param.log` is an FFLD log, 1,771 impropers, all quality 'high'. Built Systems audited: 1,741 planar centres covered; 30 uncovered are stock FF behaviour (28 Trp CD2/CE2; ring C2/C5 of SMT/TPA), identical in R and P. `systems/improper_audit.json` |
| 4 | Reactive parameters | Morse (gas-phase first pass) + MM cutoff 1.0 nm only. Soft-pair, qm cutoff, alpha, H12 NOT set. |
| 5 | Endpoint validation | Map/bond-difference/mass/charge checks pass; R-state flexible reactive water added. Amber LJ mixing in the EVB setup NOT confirmed - see `BUILDER_CHANGES_REQUIRED.md`. |
| 6 | EVB profile | NOT run. Measured 0.33 s/step on 1 CPU: relaxation ~3.8 h/state; the FEP template (2.42 M steps) ~9 days even before the 2-diabat overhead. |

Files added: `structures/` (ion PDBs, map, ion_placement.json), `systems_ions/` (R/P System XML; use `*_R_ions_flexwater_system.xml` for R), `relax/` (minimised PDBs, logs, validation summary),
`configs/` (Amber-lane relax/FEP/calibration configs, all blocked), `BUILDER_CHANGES_REQUIRED.md`.
