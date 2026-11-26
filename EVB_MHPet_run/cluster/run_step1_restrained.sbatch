#!/bin/bash
# STEP 1 ONLY (R -> I): R equilibration + 51-window mapping-FEP sampling, with BOTH restraints on the reacting water:
#   C1-Ow  flat bottom 4.0 A  (the water stays in the pocket)
#   Hw2-NE2 flat bottom 2.5 A (the water keeps its hydrogen toward the His NE2 base)
# Both are in an unregistered force group: they act on the dynamics only, not on E_R, E_I or the gap.
# Fixed settings: 0.5 fs, heating 5 x 80000 steps (40 ps each), NPT 2,000,000 steps (1 ns), 51 windows x (2500 equilibration + 40000 production) steps
#                 = 20 ps production per window = 1.02 ns per replica; seeds: equilibration 10+replica, sampling 100+replica (same as step 2).
# Submit (from EVB_MHPet_run):   sbatch --array=1 cluster/run_step1_restrained.sbatch        (replica 1; --array=1-3 for three replicas, one GPU each)
# Output: runs/classical/eq/R_rep<N>  and  runs/classical/leg1_R_I_fep/replica<N>    Log: logs/evb_s1_<jobid>_<N>.out
#SBATCH --job-name=evb_s1
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=96:00:00
#SBATCH --array=1
#SBATCH --output=logs/%x_%A_%a.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
set +u; module load conda/miniconda3; set -u
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate mhpet-two-step
R="${SLURM_ARRAY_TASK_ID:?submit with sbatch}"; PLAT="${PLAT:-OpenCL}"
DT=0.5; HEAT=80000; NPT=2000000; WINDOWS=51; EQUIL=2500; PROD=40000; EQ0=10; FEP0=100
EQ="runs/classical/eq/R_rep${R}"; OUT="runs/classical/leg1_R_I_fep/replica${R}"
echo "host $(hostname)  STEP 1 (restrained)  replica $R  platform $PLAT  $(date)"; nvidia-smi -L || true
echo "CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-unset} GPU_DEVICE_ORDINAL=${GPU_DEVICE_ORDINAL:-unset}"
echo "orientation restraint ON (Hw2-NE2 <= 2.5 A flat bottom) + water restraint ON (C1-Ow <= 4.0 A flat bottom); dt $DT fs; $WINDOWS windows x $PROD steps = $(python -c "print($WINDOWS*$PROD*$DT/1000)") ps production"
# 1) equilibration (skipped if finished AND made with the orientation restraint; an unfinished folder is renamed, never deleted)
if [ -f "$EQ/equilibrated.cif" ]; then
  grep -q '"orientation_restraint_A": 2.5' "$EQ/equilibration_summary.json" 2>/dev/null || { echo "ERROR: $EQ exists but was made WITHOUT the orientation restraint. Move it away: mv $EQ runs_noorient/"; exit 3; }
else
  [ -d "$EQ" ] && mv "$EQ" "${EQ}_unfinished_$(date +%m%d_%H%M%S)"
  python scripts/equilibrate_state.py --state R --seed "$((EQ0+R))" --platform "$PLAT" --restrain-water --restrain-orientation --heat-steps "$HEAT" --npt-steps "$NPT" --timestep-fs "$DT" --out "$EQ"
fi
# the reacting water must be within 4 A of C1 and Hw2 within 3 A of NE2 (restraint 2.5 A + 0.5 A); exit status 1 stops the job
python scripts/check_reactive_water.py "$EQ/equilibrated.cif" --max-hw2-ne2 3.0
# 2) sampling (skipped if records exist and were made with the orientation restraint; an unfinished folder is renamed)
if [ -f "$OUT/records.pkl" ]; then
  grep -q '"orientation_restraint": {' "$OUT/run_summary.json" 2>/dev/null || { echo "ERROR: $OUT exists but was made WITHOUT the orientation restraint. Move it away: mv $OUT runs_noorient/leg1_replica${R}"; exit 3; }
  echo "records already present in $OUT; nothing to do"; exit 0
fi
[ -d "$OUT" ] && mv "$OUT" "${OUT}_unfinished_$(date +%m%d_%H%M%S)"
python scripts/run_leg_mapping_fep.py --leg 1 --replica "$R" --seed "$((FEP0+R))" --platform "$PLAT" --start-geometry "$EQ/equilibrated.cif" --equilibrated-start --restrain-orientation --lambda-points "$WINDOWS" --equil-steps "$EQUIL" --prod-steps "$PROD" --timestep-fs "$DT"
echo "done $(date)"
