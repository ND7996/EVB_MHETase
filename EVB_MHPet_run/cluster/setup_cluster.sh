#!/usr/bin/env bash
# One-time setup on a cluster LOGIN node. Run from EVB_MHPet_run/:   bash cluster/setup_cluster.sh
# Edit the module line for your cluster (names differ: `module avail cuda`, `module avail miniconda`).
set -euo pipefail
cd "$(dirname "$0")/.."
set +u; module load conda/miniconda3; set -u   # cluster module (found with: module avail conda)
command -v conda >/dev/null || { echo "conda not found: load your conda module first"; exit 1; }
source "$(conda info --base)/etc/profile.d/conda.sh"
if ! conda env list | grep -q '^mhpet-two-step '; then conda env create -f environment.yml; fi
conda activate mhpet-two-step
mkdir -p logs runs
[ -d runs/classical/solvated ] || python scripts/restore_prepared_structures.py     # verifies SHA-256 of every prepared file first
python scripts/build_two_leg_scaffolds.py --leg 1 || echo "(leg 1 scaffold exists; preserved)"
python scripts/build_two_leg_scaffolds.py --leg 2 || echo "(leg 2 scaffold exists; preserved)"
echo "Setup done. Now test CUDA on a GPU node:  srun --gres=gpu:1 --time=00:20:00 --pty bash -lc 'conda activate mhpet-two-step; python scripts/check_environment.py --platform CUDA'"
