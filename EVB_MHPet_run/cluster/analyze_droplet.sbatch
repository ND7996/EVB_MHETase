#!/bin/bash
# CPU job after both droplet steps of one structure (array index = line of cluster/pedro_variants.txt): window check and fixed-parameter evaluation of both legs.
# Droplet results are kept apart from the periodic ones (runs/spherical${TAG:-}/<V>/leg<N>_eval.json). alpha / H12 MUST be the values fitted on the DROPLET wild type
# (set A1 H1 A2 H2); the defaults below are the periodic-box values and are only a placeholder until the droplet wild type has been fitted.
# The wildtype task also grid-fits alpha/H12 on the droplet wild type (plots/spherical_wildtype_leg*_grid) against the same Pinto targets as before.
#SBATCH --cpus-per-task=4
#SBATCH --mem=3G
#SBATCH --time=04:00:00
#SBATCH --job-name=dan
#SBATCH --output=logs/pedro_%x_%A_%a.out
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source cluster/conda_init.sh; set +u; conda activate "${CONDA_ENV:-mhpet-two-step}"; set -u
IDX="${SLURM_ARRAY_TASK_ID:?submit with sbatch --array}"; V=$(sed -n "${IDX}p" cluster/pedro_variants.txt); R="${REPLICA:-1}"; SUF=""; [ "$R" != 1 ] && SUF="_rep$R"; RAD="${RAD:-25}"
A1="${A1:-94.5}"; H1="${H1:-76.5}"; A2="${A2:--76.5}"; H2="${H2:-102.5}"
RUN="runs/pedro/$V/classical"; B="runs/pedro/$V"; mkdir -p plots
export MHPET_INPUT_DIR="$PWD/$B/inputs" MHPET_DOCS_MAP="$PWD/$B/inputs/candidate_R_path_P_map.json.gz" MHPET_RUN_DIR="$PWD/$RUN"
echo "droplet ${RAD} A analysis of $V replica $R   leg 1: alpha $A1 H12 $H1   leg 2: alpha $A2 H12 $H2   $(date)"
for L in 1 2; do
  case "$L" in 1) D=leg1_R_I_fep; AL=$A1; HH=$H1;; 2) D=leg2_I_P_fep; AL=$A2; HH=$H2;; esac
  DROP="runs/spherical${TAG:-}/$V/droplet${RAD}_leg${L}"; REP="$DROP/$D/replica$R"; [ -f "$REP/records.pkl" ] || { echo "leg $L: no records in $REP"; continue; }
  python scripts/check_windows.py "$REP" --suggest || echo "WARNING: $REP has window problems (see above); do not trust its numbers"
  REF=(); [ "$V" != wildtype ] && [ -f "runs/spherical${TAG:-}/wildtype/leg${L}_eval.json" ] && REF=(--reference "runs/spherical${TAG:-}/wildtype/leg${L}_eval.json")
  python scripts/eval_fixed_params.py --leg "$L" --alpha "$AL" --h12 "$HH" --run-dir "$DROP" "$REP" "${REF[@]}" --out "runs/spherical${TAG:-}/$V/leg${L}_eval${SUF}.json"
  if [ "$V" = wildtype ]; then python scripts/fit_alpha_h12_grid.py --leg "$L" --run-dir "$DROP" "$REP" --out "plots/spherical${TAG:-}_wildtype_leg${L}_grid${SUF}" || echo "grid fit leg $L: no valid pair"; fi
done
