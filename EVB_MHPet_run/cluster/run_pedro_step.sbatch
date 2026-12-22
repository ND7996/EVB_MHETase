#!/bin/bash
# ONE step of ONE Pedro structure, with the SAME settings as the Pinto-structure runs (run_step1_restrained.sbatch for step 1, run_replica.sbatch for step 2).
# The array index selects the structure from cluster/pedro_variants.txt (1 = wildtype, 2 = E226T, ...). Use cluster/submit_pedro_all.sh rather than calling this directly.
#   STEP=1 sbatch --array=1-16%2 cluster/run_pedro_step.sbatch     (R -> I; both water restraints, as in run_step1_restrained.sbatch)
#   STEP=2 sbatch --array=1-16%2 cluster/run_pedro_step.sbatch     (I -> P; no restraints, as in run_replica.sbatch STEP=2)
# Fixed settings, identical for both steps: 0.5 fs, heating 5 x 80000 steps, NPT 2,000,000 steps (1 ns), 51 windows x (2500 equil + 40000 production) steps = 20 ps/window,
#   1.02 ns per replica; seeds: equilibration 10+REPLICA, sampling 100+REPLICA (REPLICA=1 unless set).
# Needs runs/pedro/<variant>/classical prepared first (bash scripts/pedro/prepare_variant.sh <variant>).
# Output: runs/pedro/<variant>/classical/eq/{R,I}_rep<N>  and  .../leg{1_R_I,2_I_P}_fep/replica<N>     Log: logs/pedro_<jobname>_<jobid>_<index>.out
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=96:00:00
#SBATCH --output=logs/pedro_%x_%A_%a.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source cluster/conda_init.sh; set +u; conda activate "${CONDA_ENV:-mhpet-two-step}"; set -u
STEP="${STEP:?set STEP=1 or STEP=2}"; IDX="${SLURM_ARRAY_TASK_ID:?submit with sbatch --array}"; R="${REPLICA:-1}"; PLAT="${PLAT:-OpenCL}"
V=$(sed -n "${IDX}p" cluster/pedro_variants.txt); [ -n "$V" ] || { echo "no variant at line $IDX of cluster/pedro_variants.txt"; exit 2; }
RUN="runs/pedro/$V/classical"
case "$STEP" in 1) STATE=R; LEGDIR=leg1_R_I_fep; SCAF=leg1_R_I_scaffold.xml;; 2) STATE=I; LEGDIR=leg2_I_P_fep; SCAF=leg2_I_P_scaffold.xml;; *) echo "STEP must be 1 or 2"; exit 2;; esac
[ -f "$RUN/$SCAF" ] || { echo "ERROR: $RUN is not prepared: bash scripts/pedro/prepare_variant.sh $V"; exit 3; }
export MHPET_INPUT_DIR="$PWD/runs/pedro/$V/inputs" MHPET_DOCS_MAP="$PWD/runs/pedro/$V/inputs/candidate_R_path_P_map.json.gz" MHPET_RUN_DIR="$PWD/$RUN"
[ "$PLAT" = CPU ] && export OPENMM_CPU_THREADS="${SLURM_CPUS_PER_TASK:-4}"   # OpenMM CPU platform: use exactly the cores SLURM gave this job
DT=0.5; HEAT=80000; NPT=2000000; WINDOWS=51; EQUIL=2500; PROD=40000; EQ0="${EQ0:-10}"; FEP0="${FEP0:-100}"   # EQ0/FEP0 (seed offsets) can be overridden in the environment, e.g. EQ0=20 to re-equilibrate with another seed
EQ="$RUN/eq/${STATE}_rep${R}"; OUT="$RUN/$LEGDIR/replica${R}"
echo "host $(hostname)  structure $V  STEP $STEP  replica $R  platform $PLAT  $(date)"; nvidia-smi -L || true
echo "CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-unset} GPU_DEVICE_ORDINAL=${GPU_DEVICE_ORDINAL:-unset}"
echo "dt $DT fs; $WINDOWS windows x $PROD steps = $(python -c "print($WINDOWS*$PROD*$DT/1000)") ps production; step 1 restraints: C1-Ow <= 4.0 A and Hw2-NE2 <= 2.5 A (flat bottom); step 2: none"
EQARGS=""; ORIENTARGS=""
if [ "$STEP" = 1 ]; then EQARGS="--restrain-water --restrain-orientation"; ORIENTARGS="--restrain-orientation"; fi
# 1) equilibration (skipped if finished; an unfinished folder is renamed, never deleted)
if [ -f "$EQ/equilibrated.cif" ]; then
  if [ "$STEP" = 1 ]; then grep -q '"orientation_restraint_A": 2.5' "$EQ/equilibration_summary.json" 2>/dev/null || { echo "ERROR: $EQ exists but was made WITHOUT the orientation restraint. Move it away."; exit 3; }; fi
else
  [ -d "$EQ" ] && mv "$EQ" "${EQ}_unfinished_$(date +%m%d_%H%M%S)"
  # shellcheck disable=SC2086
  python scripts/equilibrate_state.py --state "$STATE" --seed "$((EQ0+R))" --platform "$PLAT" --run-dir "$RUN" $EQARGS --heat-steps "$HEAT" --npt-steps "$NPT" --timestep-fs "$DT" --out "$EQ"
fi
# step 1: the reacting water must be within 4 A of C1 and Hw2 within 3 A of NE2 (exit status 1 stops the job)
if [ "$STEP" = 1 ]; then python scripts/check_reactive_water.py "$EQ/equilibrated.cif" --max-hw2-ne2 3.0; fi
# 2) sampling (skipped if records exist; an unfinished folder is renamed)
if [ -f "$OUT/records.pkl" ]; then echo "records already present in $OUT; nothing to do"; exit 0; fi
[ -d "$OUT" ] && mv "$OUT" "${OUT}_unfinished_$(date +%m%d_%H%M%S)"
# shellcheck disable=SC2086
python scripts/run_leg_mapping_fep.py --leg "$STEP" --replica "$R" --seed "$((FEP0+R))" --platform "$PLAT" --run-dir "$RUN" --start-geometry "$EQ/equilibrated.cif" --equilibrated-start $ORIENTARGS --lambda-points "$WINDOWS" --equil-steps "$EQUIL" --prod-steps "$PROD" --timestep-fs "$DT"
echo "done $(date)"
