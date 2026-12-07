#!/bin/bash
# CPU job: prepare ONE Pedro structure (array index = line of cluster/pedro_variants.txt): dry inputs, solvation, relaxations, I, scaffolds. About 15-30 min. Peak memory measured about 0.5 GB, so it asks for only 1200M (compute02 has little free memory while another job runs there).
# Normally submitted by cluster/submit_pedro_all.sh. Add --partition=<cpu partition> if your default partition has no CPUs for you.
#SBATCH --cpus-per-task=2
#SBATCH --mem=1200M
#SBATCH --time=04:00:00
#SBATCH --job-name=prep
#SBATCH --output=logs/pedro_%x_%A_%a.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source cluster/conda_init.sh; set +u; conda activate "${CONDA_ENV:-mhpet-two-step}"; set -u
IDX="${SLURM_ARRAY_TASK_ID:?submit with sbatch --array}"; V=$(sed -n "${IDX}p" cluster/pedro_variants.txt); [ -n "$V" ] || { echo "no variant at line $IDX"; exit 2; }
echo "host $(hostname) prepare $V $(date)"
bash scripts/pedro/prepare_variant.sh "$V" CPU
