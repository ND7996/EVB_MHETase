#!/bin/bash
# One replica of one step: equilibrate its start, then run the mapping-FEP sampling. Submit one array task per replica.
#   STEP=1 sbatch --job-name=evb_s1 cluster/run_replica.sbatch        (replicas 1-3 run in parallel, one GPU each)
#   STEP=2 sbatch --job-name=evb_s2 cluster/run_replica.sbatch
# ORIENT=1 (step 1 only): also restrain the water's Hw2-NE2 distance (flat bottom 2.5 A) in the R equilibration and in the sampling, so the water keeps its hydrogen toward His NE2.
# Optional environment: EQ_EXTRA="--heat-steps 160000 --npt-steps 4000000" (longer equilibration)  SAMPLE_ARGS="--lambda-schedule ... --equil-steps 5000 --prod-steps 40000"  PLAT=CUDA|OpenCL  REPLICAS="1 2 3"
# Adjust --time, --partition (and --account) for your cluster. Results are written only at the END of a sampling run (no resume),
# so choose --time with margin: steps = windows x (equil + prod); hours = steps / (steps per second) / 3600; measure steps/s first.
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=96:00:00
#SBATCH --array=1-3
#SBATCH --output=logs/%x_%A_%a.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
set +u; module load conda/miniconda3; set -u
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate mhpet-two-step
STEP="${STEP:?set STEP=1 or STEP=2}"; R="${SLURM_ARRAY_TASK_ID:?submit with sbatch --array}"; PLAT="${PLAT:-CUDA}"
# same seeds for both steps (equilibration seed 10+replica, sampling seed 100+replica)
EQ0=10; FEP0=100
case "$STEP" in 1) STATE=R; LEGDIR=leg1_R_I_fep;; 2) STATE=I; LEGDIR=leg2_I_P_fep;; *) echo "STEP must be 1 or 2"; exit 2;; esac
RUN=runs/classical; EQ="$RUN/eq/${STATE}_rep${R}"; OUT="$RUN/$LEGDIR/replica${R}"
echo "host $(hostname)  step $STEP  replica $R  platform $PLAT  $(date)"; nvidia-smi -L || true; echo "CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-unset} GPU_DEVICE_ORDINAL=${GPU_DEVICE_ORDINAL:-unset}"
# 1) equilibration (skipped if already finished; an unfinished folder is renamed, never deleted)
# Step 1: the reacting water must be held in the pocket (--restrain-water, flat bottom 4 A on C1-Ow), otherwise it drifts away from the carbon.
EQARGS=""; CHKARGS=""; ORIENTARGS=""
if [ "$STEP" = 1 ]; then EQARGS="--restrain-water"; fi
if [ "$STEP" = 1 ] && [ "${ORIENT:-0}" = 1 ]; then EQARGS="$EQARGS --restrain-orientation"; CHKARGS="--max-hw2-ne2 3.0"; ORIENTARGS="--restrain-orientation"; echo "orientation restraint ON (Hw2-NE2 <= 2.5 A flat bottom)"; fi
if [ ! -f "$EQ/equilibrated.cif" ]; then
  [ -d "$EQ" ] && mv "$EQ" "${EQ}_unfinished_$(date +%m%d_%H%M%S)"
  python scripts/equilibrate_state.py --state "$STATE" --seed "$((EQ0+R))" --platform "$PLAT" $EQARGS ${EQ_EXTRA:-} --out "$EQ"
fi
# step 1: stop here if the reacting water is not within 4 A of C1 (exit status 1 stops the job)
if [ "$STEP" = 1 ]; then python scripts/check_reactive_water.py "$EQ/equilibrated.cif" $CHKARGS; fi
# 2) sampling (skipped if records exist; an unfinished folder is renamed)
if [ -f "$OUT/records.pkl" ]; then echo "records already present in $OUT; nothing to do"; exit 0; fi
[ -d "$OUT" ] && mv "$OUT" "${OUT}_unfinished_$(date +%m%d_%H%M%S)"
# shellcheck disable=SC2086
python scripts/run_leg_mapping_fep.py --leg "$STEP" --replica "$R" --seed "$((FEP0+R))" --platform "$PLAT" --start-geometry "$EQ/equilibrated.cif" --equilibrated-start $ORIENTARGS ${SAMPLE_ARGS:-}
echo "done $(date)"
