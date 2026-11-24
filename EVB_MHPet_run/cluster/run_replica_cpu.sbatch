#!/bin/bash
# CPU-ONLY VERSION (no GPU on this cluster). Set --cpus-per-task and --time from the bench_cpu.py result (python cluster/bench_cpu.py).
# One replica of one step: equilibrate its start, then run the mapping-FEP sampling. Submit one array task per replica.
#   STEP=1 sbatch --job-name=evb_s1 cluster/run_replica.sbatch        (replicas 1-3 run in parallel, one GPU each)
#   STEP=2 sbatch --job-name=evb_s2 cluster/run_replica.sbatch
# Optional environment: SAMPLE_ARGS="--lambda-schedule ... --equil-steps 5000 --prod-steps 40000"  PLAT=CUDA|OpenCL  REPLICAS="1 2 3"
# Adjust --time, --partition (and --account) for your cluster. Results are written only at the END of a sampling run (no resume),
# so choose --time with margin: steps = windows x (equil + prod); hours = steps / (steps per second) / 3600; measure steps/s first.
#SBATCH --job-name=evb
#SBATCH --error=logs/%x_%A_%a.err.txt      # standard error  (run: mkdir -p logs   before sbatch)
#SBATCH --output=logs/%x_%A_%a.out.txt     # standard output
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16                 # CPU cores per replica: set from cluster/bench_cpu.py
#SBATCH --time=24:00:00                    # time limit hrs:min:sec: results are written ONLY at the end of a run (no resume), so this must cover the whole run
#SBATCH --mem=8G
#SBATCH --partition=normal1,normal2,normal3,normal4,normal5,highmem,gpu
#SBATCH --array=1-3                        # replicas 1 to 3
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
set +u; module load conda/miniconda3; set -u
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate mhpet-two-step
STEP="${STEP:?set STEP=1 or STEP=2}"; R="${SLURM_ARRAY_TASK_ID:?submit with sbatch --array}"; PLAT="${PLAT:-CPU}"; export OPENMM_CPU_THREADS="${SLURM_CPUS_PER_TASK:-1}"
case "$STEP" in 1) STATE=R; LEGDIR=leg1_R_I_fep; EQ0=10; FEP0=100;; 2) STATE=I; LEGDIR=leg2_I_P_fep; EQ0=20; FEP0=200;; *) echo "STEP must be 1 or 2"; exit 2;; esac
RUN=runs/classical; EQ="$RUN/eq/${STATE}_rep${R}"; OUT="$RUN/$LEGDIR/replica${R}"
echo "host $(hostname)  step $STEP  replica $R  platform $PLAT  $(date)"; 
# 1) equilibration (skipped if already finished; an unfinished folder is renamed, never deleted)
# Step 1: the reacting water must be held in the pocket (--restrain-water, flat bottom 4 A on C1-Ow), otherwise it drifts away from the carbon.
EQARGS=""; [ "$STEP" = 1 ] && EQARGS="--restrain-water"
if [ ! -f "$EQ/equilibrated.cif" ]; then
  [ -d "$EQ" ] && mv "$EQ" "${EQ}_unfinished_$(date +%m%d_%H%M%S)"
  python scripts/equilibrate_state.py --state "$STATE" --seed "$((EQ0+R))" --platform "$PLAT" $EQARGS --out "$EQ"
fi
# step 1: stop here if the reacting water is not within 4 A of C1 (exit status 1 stops the job)
if [ "$STEP" = 1 ]; then python scripts/check_reactive_water.py "$EQ/equilibrated.cif"; fi
# 2) sampling (skipped if records exist; an unfinished folder is renamed)
if [ -f "$OUT/records.pkl" ]; then echo "records already present in $OUT; nothing to do"; exit 0; fi
[ -d "$OUT" ] && mv "$OUT" "${OUT}_unfinished_$(date +%m%d_%H%M%S)"
# shellcheck disable=SC2086
python scripts/run_leg_mapping_fep.py --leg "$STEP" --replica "$R" --seed "$((FEP0+R))" --platform "$PLAT" --start-geometry "$EQ/equilibrated.cif" --equilibrated-start ${SAMPLE_ARGS:-}
echo "done $(date)"
