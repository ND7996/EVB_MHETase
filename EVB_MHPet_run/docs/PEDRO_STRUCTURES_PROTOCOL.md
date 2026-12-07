# EVB on Pedro's structures (wildtype + 15 mutants): same protocol as the Pinto-structure wildtype

Status 7 Dec 2026: snapshots chosen, input builder, preparation script and cluster loop written and checked up to the scaffolds on the Pedro wildtype (details in "What has and has not been checked"). **No MD has been run on these structures.** Nothing here is a result.

## 1. Where things are
| What | Where |
|---|---|
| Pedro's full multi-model PDBs (WT 100 models, mutants 50) | `all_structs/all_structs/all_<name>.pdb` (Git LFS) |
| One snapshot per structure (16) | `all_structs/snapshots/<name>_model<N>.pdb` (plain git files) |
| Snapshot rule and the chosen models | `scripts/pedro/metrics.py`, `scripts/pedro/select_snapshot.py`, `docs/pedro_snapshot_selection.csv` |
| Input builder (snapshot -> dry R, P, path inputs and maps) | `scripts/pedro/make_inputs.py` |
| Preparation of one structure (CPU) | `scripts/pedro/prepare_variant.sh <name> [CPU\|OpenCL\|CUDA]` |
| Cluster loop (prep, step 1, step 2, analysis) | `cluster/submit_pedro_all.sh`, `cluster/prep_pedro.sbatch`, `cluster/run_pedro_step.sbatch`, `cluster/analyze_pedro.sbatch`, list in `cluster/pedro_variants.txt` |
| Everything produced | `runs/pedro/<name>/inputs` and `runs/pedro/<name>/classical` (git-ignored, never committed) |

## 2. Why the Pinto-WT pipeline can be reused
The Pedro wildtype protein plus acyl-Ser183 is atom for atom the lab reactant `mhetase_P3_reactant_endpoint.pdb` (same sequence and atoms; only the N-terminal H name, the reacting water and a Ca2+ differ). Each mutant differs from it by one residue (all point mutations, standard Amber atom names). So the lab files serve as templates for atom order, names, CONECT bonds and the R->P / R->path maps, and `make_inputs.py` changes only what must change:

1. **R**: Pedro snapshot coordinates in the lab R atom order. The reacting water is the water nearest to the acyl carbon C1; its hydrogen nearer to His NE2 is named H2 (the proton that moves to His in step 1). For a mutant the mutated residue block is Pedro's. The acyl-Ser (SMT) atoms of the mutants carry different names from the lab (N1, C3, C5, O3, ...): they are renamed to the lab names by graph isomorphism (backbone N and C fixed by their peptide neighbours).
2. **P and path (-> I)**: same atoms and order as the lab files. Non-reacting atoms take the Pedro R coordinates; the atoms of acyl-Ser183/TPA, the reacting water, His486 and Asp450 take the lab P / path coordinates after a rigid fit on the stable atoms of those same three residues (Ser183 N, CA, C, O, CB; His486 ring, CA, CB; Asp450 CA, CB, CG, OD1, OD2). Fit rms is 0.3 to 1.0 A for all 16 structures (`input_report.json`). The Pinto-WT intermediate was fitted on the 10 A shell instead; for the mutants that shell differs from the lab pocket by 1.0 to 3.6 A rms, so the active-site fit is used (`--fit shell` restores the old rule).
3. **Solvent**: calcium, Pedro's water and ions are dropped (as in the Pinto WT, where calcium was excluded by scope). The existing pipeline re-solvates R, I and P with the same TIP3P and neutralising Na+ in the same 96.13 A cubic box for every structure. The solute is centred in that box.
4. The unchanged scripts then run: `two_step_protocol.py --mode prepare`, `relax_state.py` for R, P and I, `build_provisional_I.py` (HIE486 + ASH450 microstate as in the Pinto WT), `build_two_leg_scaffolds.py --leg 1/2`. They find the per-structure folders through three environment variables (`MHPET_INPUT_DIR`, `MHPET_DOCS_MAP`, `MHPET_RUN_DIR`); without them every script behaves exactly as before.

## 3. Run it on the cluster
From `EVB_MHPet_run` after `git pull` and `git lfs pull` (the snapshots are plain files, so `git pull` is enough) and the one-time `bash cluster/setup_cluster.sh`:
```bash
bash cluster/submit_pedro_all.sh                       # all 16 structures
ONLY="wildtype" bash cluster/submit_pedro_all.sh       # wildtype only first (recommended: it is the reference)
SERIAL=1 MAXGPU=1 bash cluster/submit_pedro_all.sh     # step 2 waits for step 1, one GPU job per array at a time
```
It submits four arrays over the structures: preparation (CPU), step 1 (GPU), step 2 (GPU), analysis (CPU). Each task depends on the same structure in the previous array, so one failed structure does not stop the others. Settings are the Pinto ones, identical for both steps: 0.5 fs, heating 5 x 80,000 steps, NPT 2,000,000 steps (1 ns), 51 windows x (2,500 equilibration + 40,000 production) steps, seeds 10+replica and 100+replica, OpenCL. Step 1 uses the C1-Ow (4.0 A) and Hw2-NE2 (2.5 A) flat-bottom restraints exactly as `run_step1_restrained.sbatch`; step 2 has none, as in `run_replica.sbatch`. Set `REPLICA=2` (or 3) to add replicas.
Check a structure at any time: `cat runs/pedro/<name>/inputs/input_report.json`, `tail logs/pedro_*`.

## 4. alpha and H12
Not refitted for any mutant. `analyze_pedro.sbatch` evaluates the Pinto-WT values (leg 1: alpha 94.5, H12 76.5; leg 2: alpha -76.5, H12 102.5; override with A1 H1 A2 H2) on every structure and gives barrier, reaction energy and ddG against the Pedro wildtype. The wildtype task also grid-fits alpha/H12 on the Pedro wildtype (`plots/pedro_wildtype_leg*_grid`): if barriers differ clearly from about 19.3 and 1.8, decide whether to refit on this wildtype before reading any ddG.

## 5. What has and has not been checked
Checked on the Pedro wildtype with the complete `prepare_variant.sh` (CPU, no dynamics beyond the standard 200-step bounded relaxation): 84,856 particles, ten Na+, neutral; R, P and I relax to finite energies (max force 1.9, 2.5 and 1.3 x 10^3 kJ/mol/nm); R, I and P geometries are chemically consistent (C1-Ow 3.35 / 1.87 / 1.35 A in R / I / P); both scaffolds detect the 5 reactive pairs. Input build checked for all 16 structures (bijective maps, atom counts, 5 disulfides in each file). Mutant S131G was taken through preparation, relaxation of R and P, intermediate and both scaffolds (5 reactive pairs). **Not checked**: any GPU run, the relaxation of the other mutants, the restraint-gap question, and whether Pedro's wildtype reproduces the old barriers.

## 6. Risks and decisions still open
0. **Stretched disulfides in all 15 mutant snapshots**: the five Cys-Cys pairs are labelled CYX but their S-S distance is 3.3 to 7.5 A (wildtype 2.03 to 2.07 A), so the mutant simulations probably did not keep them bonded. The pipeline bonds them in every state (explicit CONECT in R, P and the path file; `make_I_optionB.py` keeps them), and the bounded minimisation pulls them to 2.05 A, which is a local deviation from Pedro's mutant frames (distances per structure in `input_report.json`, key `disulfide_SS_distance_A_in_snapshot`). Please confirm with Pedro how the mutants were run.
1. **Restraint hides effects**: the Hw2-NE2 restraint fixes the reactant water pose. In the snapshots of R411Q (6 of 50 models pass the geometry rule), S131G (16) and W397A (28) the water is mostly not oriented; the restraint can hide the mutation effect there. Report with and without it, or state the caveat.
2. **One frame per structure**: a barrier depends on the chosen frame. Check 2 to 3 frames for the mutants that matter (`select_snapshot.py` lists the passing models).
3. **Intermediate and product are lab geometries** transplanted onto each structure, not mutant-specific paths. They are provisional, as for the Pinto WT, and the mutation changes only the environment.
4. **Box**: all structures use the Pinto 96.13 A cubic box. The elongated mutants leave 10 to 15 A between periodic images along one axis (`periodic_image_gap_A` in `input_report.json`: S416A, S419G, R411Q, E226T, F415A are the tightest). Pedro's own boxes (93.4 A truncated octahedron) were no larger. If this matters, give all structures a larger box (change `box_vectors.json` for all, not for some).
5. **Calcium** is left out for all structures (as in the Pinto WT). **F415H** came as doubly protonated His (HIP) and is kept so: confirm. Whether 15 or 17 mutants are intended is open (15 files exist).
6. **Restraint-gap check** (do the restraints stay out of the energy gap on the real scaffold) is still open from the Pinto runs.
7. **Compute**: 16 structures x 2 steps = 32 GPU jobs of 1.02 ns production each, plus 16 CPU preparations (about 15 to 30 minutes each). Measure steps per second on the GPUs first and adjust `--time` in `run_pedro_step.sbatch`.
