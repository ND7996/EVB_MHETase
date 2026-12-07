# Running the full calculation on a SLURM cluster

Not yet tested on a cluster (the C1-Ow restraint has so far been tested only on a toy system and in short laptop runs): adjust partition, account, modules and time limits for yours. The calculation is the same as on the laptop:
equilibrate R (step 1) and I (step 2), run the mapping-FEP windows, then check, fit and plot. On a cluster the replicas run in parallel, one GPU each.

## 0. Push first (laptop)
The cluster clones from GitHub, so the restraint code must be there before you clone: scripts/water_restraint.py, scripts/check_reactive_water.py, scripts/equilibrate_state.py, scripts/run_leg_mapping_fep.py and this cluster/ folder.
## 1. Get the code (login node; `runs/` is not in git, so only scripts and prepared structures come over)
```bash
git clone git@github.com:ND7996/EVB_MHETase.git      # private repo: needs an SSH key or token registered on the cluster
cd EVB_MHETase/EVB_MHPet_run
bash cluster/setup_cluster.sh                          # conda env, restores prepared R/I/P structures, builds both scaffolds
```
## 2. Test CUDA and measure speed on a GPU node (a few minutes)
```bash
srun --gres=gpu:1 --time=00:30:00 --pty bash -lc 'conda activate mhpet-two-step; python scripts/check_environment.py --platform CUDA'
```
Wall time = windows x (equil + prod steps) / (steps per second). Laptop reference: 51 windows x 42,000 steps = 2.14 M steps at 50 to 65 steps/s = about 9 to 12 h.
## 3. Submit both steps (3 replicas each = 6 GPU jobs in parallel)
Step 1 equilibrates R with the C1-Ow restraint (--restrain-water, automatic in run_replica.sbatch), checks that the water is within 4 A of C1 and then samples with the restraint on (default in run_leg_mapping_fep.py). The dense window schedule of the earlier replicas is no longer needed: the hole came from the water leaving the pocket. Use the default 51 windows and add windows only if check_windows.py flags one.
```bash
mkdir -p logs
J1=$(STEP=1 SAMPLE_ARGS="--lambda-points 51 --equil-steps 2000 --prod-steps 40000" sbatch --parsable --job-name=evb_s1 cluster/run_replica.sbatch)
J2=$(STEP=2 SAMPLE_ARGS="--lambda-points 41 --equil-steps 5000 --prod-steps 40000" sbatch --parsable --job-name=evb_s2 cluster/run_replica.sbatch)
echo "step 1 array $J1, step 2 array $J2"
# analysis after each array finishes: window check, grid fit of alpha/H12, referenced plot
LEG=1 sbatch --dependency=afterok:$J1 --job-name=evb_an1 cluster/analyze_leg.sbatch
LEG=2 sbatch --dependency=afterok:$J2 --job-name=evb_an2 cluster/analyze_leg.sbatch
```
## 4. Watch
```bash
squeue -u $USER ; tail -f logs/evb_s1_*_1.out ; ls runs/classical/leg1_R_I_fep/
```
Results are written only at the end of a sampling run (no resume). A run killed by the time limit leaves a folder that the script renames to `*_unfinished_<time>` on resubmit; raise `--time` and resubmit with `--array=<failed replica>`.
## 5. Bring the small results home (not the big files)
```bash
rsync -av cluster_host:~/EVB_MHETase/EVB_MHPet_run/plots/ ./plots/
# records are needed locally only to re-run scans: rsync -av --include='*/' --include='records.pkl' --include='run_summary.json' --exclude='*' cluster_host:.../runs/classical/leg1_R_I_fep/ runs/classical/leg1_R_I_fep/
```
Then on the laptop: `python scripts/eval_fixed_params.py ...` for fixed-parameter evaluation, and commit plots, scripts and the proposal (not `runs/`).

## 6. Pedro's structures (wildtype + 15 mutants)
Same settings as the Pinto-structure wildtype, one array task per structure. Full description: `docs/PEDRO_STRUCTURES_PROTOCOL.md`.
```bash
git pull                                              # snapshots are in all_structs/snapshots (plain files)
bash cluster/submit_pedro_all.sh                      # prep (CPU) -> step 1 (GPU) -> step 2 (GPU) -> analysis (CPU), all 16 structures
ONLY="wildtype" bash cluster/submit_pedro_all.sh      # or the wildtype alone first
```
Options: `MAXGPU=2` (GPU tasks at a time per array), `SERIAL=1` (step 2 waits for step 1), `REPLICA=2`, `CPU_PARTITION=<name>`, `DRY_RUN=1`. Results stay in `runs/pedro/` (git-ignored).
