# Where to run step 1 and step 2

**Run everything from `/home/hp/nayanika/github/EVB_MHETase/EVB_MHPet_run`.** This is the active directory containing `scripts/` and `environment.yml`; `EVB_MHPet_discard/` is the older archive. Runs are written to `EVB_MHPet_run/runs/classical/` (git-ignored). EVBOpenMM is already inside (`external/EVBOpenMM`, pinned `dedf301`); you do not install it.

| | Step 1 | Step 2 |
|---|---|---|
| Reaction | R (acyl-enzyme AEI) to I (tetrahedral intermediate TI2) | I (TI2) to P (TPA product) |
| Pinto reference | TS3, rate-limiting: barrier 19.35, reaction energy about +11.6 kcal/mol | TS4: barrier about 1.86, reaction energy about -22 kcal/mol |
| Leg / driver argument | `--leg 1` | `--leg 2` |
| State you equilibrate | R | I |
| Output folder | `runs/classical/leg1_R_I_fep/replica{1,2,3}` | `runs/classical/leg2_I_P_fep/replica{1,2,3}` |

## One-time setup on the GPU machine
```bash
cd /home/hp/nayanika/github/EVB_MHETase/EVB_MHPet_run
conda env create -f environment.yml
conda activate mhpet-two-step
python scripts/check_environment.py --platform CUDA     # must end with ALL CHECKS PASSED
python scripts/restore_prepared_structures.py           # R, I, P structures + maps from structures/ (hash-checked)
```

If `mhpet-two-step` already exists, skip environment creation. If states have already been restored, continue with the relevant next step without overwriting existing outputs.

## Step 1
```bash
bash scripts/run_step.sh 1 smoke  CUDA      # ~minutes; plumbing test only
bash scripts/run_step.sh 1 equil  CUDA 3    # 3 independent equilibrations of R (seeds 11-13)
bash scripts/run_step.sh 1 sample CUDA 3    # mapping-FEP, 3 replicas (seeds 101-103)
bash scripts/run_step.sh 1 analyze CUDA 3   # MBAR/BAR + overlap diagnostics; read the flags
bash scripts/run_step.sh 1 fit     CUDA 3   # alpha/H12 per replica vs Pinto targets
bash scripts/run_step.sh 1 plot    CUDA 3   # figures -> runs/classical/plots/leg1.png / .svg
```

## Step 2 (same commands, step number 2)
```bash
bash scripts/run_step.sh 2 smoke  CUDA
bash scripts/run_step.sh 2 equil  CUDA 3    # 3 independent equilibrations of I (seeds 21-23)
bash scripts/run_step.sh 2 sample CUDA 3    # seeds 201-203
bash scripts/run_step.sh 2 analyze CUDA 3
bash scripts/run_step.sh 2 fit     CUDA 3
bash scripts/run_step.sh 2 plot    CUDA 3   # -> runs/classical/plots/leg2.png / .svg
```
Steps 1 and 2 are independent of each other until the final assembly, so they can run on two GPUs at the same time. `bash scripts/run_step.sh N all CUDA 3` does setup, equilibration and sampling in one go.

## Where the plots are
There was no plotting step before; `scripts/plot_results.py` adds it. All figures land in `runs/classical/plots/` (PNG and SVG).
- **Per step** (`run_step.sh N plot`, needs the sampled replicas; the fitted EVB profile panel appears once `N fit` has produced `runs/classical/legN_fit.json`): gap histograms per window, mean gap vs lambda, neighbour-window overlap with the 0.03 heuristic gate, and the fitted EVB ground-state profile per replica with Pinto's barrier and reaction energy marked.
- **Both steps together** (after both fits; this needs your review of the shared-intermediate caveat in `RUN_ON_GPU.md` first):
```bash
python scripts/assemble_two_leg_profile.py runs/classical/leg1_fit.json runs/classical/leg2_fit.json --acknowledge-shared-intermediate-consistency --out runs/classical/two_step_profile.json
python scripts/plot_results.py levels runs/classical/two_step_profile.json --out runs/classical/plots/two_step_levels
```
The script was tested on synthetic records and a synthetic fit file only; it has not yet seen real EVBOpenMM fit output, so if the profile panel says "no profile found in the fit file", send me the fit JSON.

## What you will get, and what it is not
- Defaults: 51 windows, 2.5 ps equilibration and 20 ps production per window at 0.25 fs. For a longer run: `SAMPLE_ARGS="--equil-steps 40000 --prod-steps 400000" bash scripts/run_step.sh 1 sample CUDA 3`.
- This is a diagnostic workflow. alpha and H12 are not calibrated until the fit stage has been run on real data and reviewed, and the intermediate is a classical structure, not a QM-optimised one. See `RUN_ON_GPU.md` for the reviewed details and gates, and `docs/PINTO_STRUCTURE_CHECK.md` for how the structures compare with Pinto.
- Existing output folders are never overwritten; use a fresh name (or move the old folder) to repeat a run.
- Combine the two legs only after both are calibrated: `scripts/assemble_two_leg_profile.py` (see `RUN_ON_GPU.md`).
