# Running EVB on Pedro's structures (WT + 15 variants): same protocol as the Pinto-structure WT

Written 7 Dec 2026. Based on the repository scripts (RUN_STEPS.md, cluster/*.sbatch, structures/README.md) and on the 16 PDBs in all_structs.

## 0. What is in Pedro's PDBs (checked)
- 100 models (WT) or 50 models (each variant), full solvated system, CRYST1 truncated octahedron.
  WT: 73,608 atoms, box 98.5 A. Variants: about 62,870 atoms, box 93.4 A  (different system size: see risk 3).
- Residue 183 is SMT = acyl-Ser183 (our RS). His486 = HID, Asp450 = ASP, one Ca2+, 7-9 Na+ (net charge zero in each; the Na+ count follows the mutation).
- Local numbering = paper number - 42 (S131G = Gly89, E226T = Thr184, F415A/H = 373, F424N/Q = 382, R411A/Q = 369, W397A = 355, H488A = 446, F495A/I = 453, S416A/G = 374, S419G = 377). All confirmed in the files.
- Atom names of SMT: WT uses the lab naming (C1, O1, O2, ...). The variants use STP.lib-like names (C6, O3, O4, C13, O5, O6) with renamed backbone atoms (N1, C3, C5, C4, O2). They must be renamed to one scheme before the pipeline (step 2).
- F415H came as HIP (doubly protonated His): confirm it is intended.

## 1. One snapshot per PDB (done)
Rule, the same for all: nearest water to the acyl C; keep models with C1-Ow < 3.6 A, Hw-NE2 < 2.5 A, HD1-OD < 2.5 A; take the one closest to the median of the three distances. Scripts: metrics.py, select_snapshot.py; table: selection.csv. Passing models: WT 60/100; variants 6-50 of 50. Weak pre-organisation: R411Q 6, S131G 16, W397A 28.

## 2. Build R, I, P for each variant (new work; the existing scripts do this only for the one lab structure)
The existing pipeline (scripts/prepare_all.sh) builds R and P from lab endpoint PDBs, builds I from a path snapshot, solvates with shared TIP3P + ten Na+, and writes R->I and I->P index maps. For each variant:
 a. Dry reactant: protein + SMT + the reacting water (nearest water to C1) from the snapshot; rename SMT atoms to the lab/STP naming; keep the labels C1, O1, Ow, Hw2, NE2, ND1, HD1, OD2 in this dry PDB (the restraint and the reactive pairs read them).
 b. Calcium: the Pinto-structure run excluded Ca2+ by scope; Pedro's frames contain it. Decide once (keep it for all, or remove it for all).
 c. Solvent and ions: either keep Pedro's solvent from the snapshot or re-solvate; in both cases the same solvent/ions must be shared by R, I and P, and Na+ must neutralise each variant (R411A/Q: +1; E226T, F415H: -1). The old pipeline had ten Na+ hard-coded.
 d. I (TI2): HIE486 + ASH450, Ow bonded to C1, Hw2 on NE2, HD1 on OD2. Build it by moving the reacting atoms to the geometry of the WT I of the Pinto run (superpose on the protein backbone around the site), then the bounded relaxation (relax_I_bounded.py / relax_state.py), and the consistency check (two_leg_inputs_check). P (TPA + regenerated Ser) likewise.
 e. Scaffolds: build_two_leg_scaffolds.py --leg 1 and --leg 2 with --run-dir runs/<variant>.
Do WT first and check it against the Pinto-structure WT before building 15 variants (see 5).

## 3. Cluster run (as for the Pinto structure), one run directory per variant
All scripts take --run-dir; the sbatch files hard-code runs/classical, so add a RUN variable (RUN=runs/<variant>) before submitting.
 Setup on the cluster: git clone; bash cluster/setup_cluster.sh; python scripts/restore_prepared_structures.py --run-dir runs/<variant> (or put the prepared R/I/P there).
 Step 1 (R equilibration + 51 windows, 0.5 fs, 2,500 + 40,000 steps per window, C1-Ow and Hw2-NE2 restraints): sbatch --array=1 cluster/run_step1_restrained.sbatch
 Step 2 (I equilibration + sampling): STEP=2 sbatch --array=1 cluster/run_replica.sbatch   (use the same 0.5 fs / 51 windows as step 1)
 Analysis: LEG=1 sbatch --dependency=afterok:<jobid> cluster/analyze_leg.sbatch  (window check, grid fit); LEG=2 likewise.
 Gates: check_reactive_water.py after the R equilibration; check_windows.py after sampling; no fit on a WARN run.

## 4. alpha and H12: fixed, never refitted for a mutant
Fit them once on the reference WT, then for every variant run
  python scripts/eval_fixed_params.py --leg 1 --alpha <a1> --h12 <h1> runs/<variant>/leg1_R_I_fep/replica1 --reference <WT eval json> --out ...
and the same for leg 2 with the step 2 values. This gives the barrier and reaction energy and ddG against WT.

## 5. Order of work
 1. WT from Pedro's snapshot: full chain, then evaluate with the existing alpha/H12 (94.5/76.5 and -76.5/102.5). If the barriers are about 19.3 and 1.8 the old values hold; if not, refit on this WT and fix those values.
 2. One easy variant (e.g. F495I or R411A) to test the variant builder end to end.
 3. The remaining variants; then 3 replicas per step for WT and the variants that matter.

## 6. Risks to settle first
 1. The Hw2-NE2 restraint fixes the water pose; for R411Q, S131G and W397A the water is not well oriented in most frames, so the restraint can hide the mutation effect. Run these with and without it, or report the caveat.
 2. Only one frame per variant: the barrier will depend on the chosen frame. At least check 2-3 frames for a few variants.
 3. WT and variants differ in box and atom count (98.5 vs 93.4 A). For a clean WT-versus-variant comparison re-solvate WT in the 93.4 A setup or accept the difference as an uncertainty.
 4. The same restraint-gap check as before (do the restraints stay out of the gap on the real scaffold) is still open.
 5. Compute: 16 variants x 2 steps x 1 replica = 32 GPU jobs of 1.02 ns of production each; measure steps/s on your GPUs first, then set --time.
