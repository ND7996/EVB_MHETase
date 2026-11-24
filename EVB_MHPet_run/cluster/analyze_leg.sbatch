#!/bin/bash
# CPU job after the replicas finished: window check, grid fit and plot. Usage:
#   LEG=1 REPS="1 2 3" sbatch --dependency=afterok:<ARRAY_JOBID> --job-name=evb_an1 cluster/analyze_leg.sbatch
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"; module load conda/miniconda3; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate mhpet-two-step
LEG="${LEG:?set LEG=1 or 2}"; REPS="${REPS:-1 2 3}"; case "$LEG" in 1) D=leg1_R_I_fep;; 2) D=leg2_I_P_fep;; esac
dirs=(); for r in $REPS; do dirs+=("runs/classical/$D/replica$r"); done
mkdir -p plots
for d in "${dirs[@]}"; do python scripts/check_windows.py "$d" --suggest || echo "WARNING: $d has window problems (see above); do not trust its fit"; done
python scripts/fit_alpha_h12_grid.py --leg "$LEG" "${dirs[@]}" --out "plots/leg${LEG}_grid"
