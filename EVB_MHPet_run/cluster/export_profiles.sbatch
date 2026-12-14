#!/bin/bash
# CPU job: free-energy profile CSVs (both legs) of one Pedro structure at the fixed alpha / H12, for the proposal figure. Array index = line of cluster/pedro_variants.txt.
#   sbatch --array=1-16 cluster/export_profiles.sbatch     (only structures whose runs are finished; others print "no records" and are skipped)
# Output: proposal/profile_data/pedro_<variant>_leg<L>_profile.csv (a few KB each; commit and push them).
#SBATCH --cpus-per-task=4
#SBATCH --mem=3G
#SBATCH --time=02:00:00
#SBATCH --job-name=prof
#SBATCH --output=logs/pedro_%x_%A_%a.out
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source cluster/conda_init.sh; set +u; conda activate "${CONDA_ENV:-mhpet-two-step}"; set -u
IDX="${SLURM_ARRAY_TASK_ID:?submit with sbatch --array}"; V=$(sed -n "${IDX}p" cluster/pedro_variants.txt); R="${REPLICA:-1}"
A1="${A1:-94.5}"; H1="${H1:-76.5}"; A2="${A2:--76.5}"; H2="${H2:-102.5}"
RUN="runs/pedro/$V/classical"; B="runs/pedro/$V"; mkdir -p proposal/profile_data
export MHPET_INPUT_DIR="$PWD/$B/inputs" MHPET_DOCS_MAP="$PWD/$B/inputs/candidate_R_path_P_map.json.gz" MHPET_RUN_DIR="$PWD/$RUN"
for L in 1 2; do
  case "$L" in 1) D=leg1_R_I_fep; AL=$A1; HH=$H1;; 2) D=leg2_I_P_fep; AL=$A2; HH=$H2;; esac
  REP="$RUN/$D/replica$R"; [ -f "$REP/records.pkl" ] || { echo "$V leg $L: no records in $REP"; continue; }
  python scripts/pedro/export_profile.py --leg "$L" --alpha "$AL" --h12 "$HH" --run-dir "$RUN" "$REP" --out "proposal/profile_data/pedro_${V}_leg${L}_profile.csv" || echo "$V leg $L: export failed"
done
