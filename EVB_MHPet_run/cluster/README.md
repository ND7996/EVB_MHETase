# Running the full calculation on a SLURM cluster

Not yet tested on a cluster: adjust partition, account, modules and time limits for yours. The calculation is the same as on the laptop:
equilibrate R (step 1) and I (step 2), run the mapping-FEP windows, then check, fit and plot. On a cluster the replicas run in parallel, one GPU each.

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
Wall time = windows x (equil + prod steps) / (steps per second). Laptop reference: 41 windows x 45,000 steps = 1.85 M steps at 50 steps/s = about 10 h.
## 3. Submit both steps (3 replicas each = 6 GPU jobs in parallel)
```bash
mkdir -p logs
# step 1: 41 windows with nine extra windows between lambda 0.725 and 0.70 (the region where replica 1 jumped)
export SCHED1='1,0.9643,0.9286,0.8929,0.8571,0.8214,0.7857,0.75,0.725,0.7225,0.72,0.7175,0.715,0.7125,0.71,0.7075,0.705,0.7025,0.7,0.675,0.6429,0.6107,0.5786,0.5464,0.5143,0.4821,0.45,0.4179,0.3857,0.3536,0.3214,0.2893,0.2571,0.225,0.1929,0.1607,0.1286,0.0964,0.0643,0.0321,0'
J1=$(STEP=1 SAMPLE_ARGS="--lambda-schedule $SCHED1 --equil-steps 2000 --prod-steps 40000" sbatch --parsable --job-name=evb_s1 cluster/run_replica.sbatch)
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
