#!/bin/bash
# Free-energy profile data of one structure (array index = line of cluster/pedro_variants.txt), both droplet steps, at the fixed droplet alpha / H12 (set A1 H1 A2 H2).
# Writes plots/droplet_profiles/<V>_leg<N>.{csv,json}. Overlay afterwards on the login node with scripts/droplet/plot_profiles.py combine (see scripts/droplet/README.md).
#SBATCH --cpus-per-task=4
#SBATCH --mem=3G
#SBATCH --time=02:00:00
#SBATCH --job-name=prof
#SBATCH --output=logs/pedro_%x_%A_%a.out
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source cluster/conda_init.sh; set +u; conda activate "${CONDA_ENV:-mhpet-two-step}"; set -u
IDX="${SLURM_ARRAY_TASK_ID:?submit with sbatch --array}"; V=$(sed -n "${IDX}p" cluster/pedro_variants.txt); R="${REPLICA:-1}"; RAD="${RAD:-25}"
A1="${A1:?set A1}"; H1="${H1:?set H1}"; A2="${A2:?set A2}"; H2="${H2:?set H2}"
RUN="runs/pedro/$V/classical"; B="runs/pedro/$V"; mkdir -p plots/droplet_profiles
export MHPET_INPUT_DIR="$PWD/$B/inputs" MHPET_DOCS_MAP="$PWD/$B/inputs/candidate_R_path_P_map.json.gz" MHPET_RUN_DIR="$PWD/$RUN"
for L in 1 2; do
  case "$L" in 1) D=leg1_R_I_fep; AL=$A1; HH=$H1;; 2) D=leg2_I_P_fep; AL=$A2; HH=$H2;; esac
  DROP="runs/spherical${TAG:-}/$V/droplet${RAD}_leg${L}"; REP="$DROP/$D/replica$R"; [ -f "$REP/records.pkl" ] || { echo "leg $L: no records in $REP"; continue; }
  python scripts/droplet/plot_profiles.py one "$REP" --leg "$L" --alpha "$AL" --h12 "$HH" --run-dir "$DROP" --label "$V" --out "plots/droplet_profiles/${V}_leg${L}"
done
