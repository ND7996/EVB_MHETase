#!/bin/bash
# CPU job: prepare ONE Pedro structure (array index = line of cluster/pedro_variants.txt): dry inputs, solvation, relaxations, I, scaffolds. About 15-30 min.
# Normally submitted by cluster/submit_pedro_all.sh. Add --partition=<cpu partition> if your default partition has no CPUs for you.
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --job-name=prep
#SBATCH --output=logs/pedro_%x_%A_%a.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
set +u; module load conda/miniconda3; set -u
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate mhpet-two-step
IDX="${SLURM_ARRAY_TASK_ID:?submit with sbatch --array}"; V=$(sed -n "${IDX}p" cluster/pedro_variants.txt); [ -n "$V" ] || { echo "no variant at line $IDX"; exit 2; }
echo "host $(hostname) prepare $V $(date)"
bash scripts/pedro/prepare_variant.sh "$V" CPU
