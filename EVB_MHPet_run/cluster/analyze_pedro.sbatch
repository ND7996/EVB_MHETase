#!/bin/bash
# CPU job after both steps of one Pedro structure (array index = line of cluster/pedro_variants.txt): window check and fixed-parameter evaluation of both legs.
#   alpha / H12 are the values fitted on the Pinto-structure wildtype and are NOT refitted for any structure (override with A1 H1 A2 H2). The mutants are compared with
#   the Pedro wildtype (runs/pedro/wildtype/legN_eval.json, made by the wildtype task of this same script) when it exists. The wildtype task also grid-fits alpha/H12 on the
#   Pedro wildtype (plots/pedro_wildtype_leg*_grid) so you can see whether the old values still reproduce 19.35 / 1.86 before trusting the mutant numbers.
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=04:00:00
#SBATCH --job-name=an
#SBATCH --output=logs/pedro_%x_%A_%a.out
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
set +u; module load conda/miniconda3; set -u
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate mhpet-two-step
IDX="${SLURM_ARRAY_TASK_ID:?submit with sbatch --array}"; V=$(sed -n "${IDX}p" cluster/pedro_variants.txt); R="${REPLICA:-1}"
A1="${A1:-94.5}"; H1="${H1:-76.5}"; A2="${A2:--76.5}"; H2="${H2:-102.5}"
RUN="runs/pedro/$V/classical"; B="runs/pedro/$V"; mkdir -p plots
export MHPET_INPUT_DIR="$PWD/$B/inputs" MHPET_DOCS_MAP="$PWD/$B/inputs/candidate_R_path_P_map.json.gz" MHPET_RUN_DIR="$PWD/$RUN"
echo "analysis of $V replica $R   leg 1: alpha $A1 H12 $H1   leg 2: alpha $A2 H12 $H2   $(date)"
for L in 1 2; do
  case "$L" in 1) D=leg1_R_I_fep; AL=$A1; HH=$H1;; 2) D=leg2_I_P_fep; AL=$A2; HH=$H2;; esac
  REP="$RUN/$D/replica$R"; [ -f "$REP/records.pkl" ] || { echo "leg $L: no records in $REP"; continue; }
  python scripts/check_windows.py "$REP" --suggest || echo "WARNING: $REP has window problems (see above); do not trust its numbers"
  REF=(); [ "$V" != wildtype ] && [ -f "runs/pedro/wildtype/leg${L}_eval.json" ] && REF=(--reference "runs/pedro/wildtype/leg${L}_eval.json")
  python scripts/eval_fixed_params.py --leg "$L" --alpha "$AL" --h12 "$HH" --run-dir "$RUN" "$REP" "${REF[@]}" --out "$B/leg${L}_eval.json"
  if [ "$V" = wildtype ]; then python scripts/fit_alpha_h12_grid.py --leg "$L" --run-dir "$RUN" "$REP" --out "plots/pedro_wildtype_leg${L}_grid" || echo "grid fit leg $L: no valid pair"; fi
done
