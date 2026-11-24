#!/usr/bin/env bash
# Submit step 1 and step 2 (one replica each) with IDENTICAL settings, in parallel on two GPUs.
# Run from EVB_MHPet_run:   bash cluster/submit_both.sh [REPLICA]        (default replica 1)
#
# Fixed settings (same for both steps):
#   timestep 0.5 fs by default (flexible bonds, no constraints; the scripts refuse > 0.5 fs; DT=0.25 also works)
#   51 windows x 20 ps production = 1.02 ns per replica, plus 1.25 ps equilibration per window (at 0.5 fs: 40000 and 2500 steps)
#   classical equilibration: 5 x 40 ps heating + 1 ns NPT (at 0.5 fs: 5 x 80000 and 2000000 steps)
#   seeds: equilibration 10+REPLICA, sampling 100+REPLICA, for both steps (set in run_replica.sbatch)
#   memory 12 G per job (two jobs fit in the 32 GB of compute02)
#   DT=0.25 -> 0.25 fs (steps are scaled so the simulated times stay the same; double the cost). Larger than 0.5 is refused.
# Options (environment):  DT=0.5 WINDOWS=51 MEM=12G PARTITION=gpu PLAT=OpenCL ONLY=1|2 SERIAL=1 DRY_RUN=1
#   SERIAL=1 -> step 2 waits for step 1 (dependency afterany) instead of running in parallel.
# Safe to run again: a finished equilibration or sampling is skipped, an unfinished folder is renamed (never deleted).
set -euo pipefail
cd "$(dirname "$0")/.."
R="${1:-1}"; WINDOWS="${WINDOWS:-51}"; MEM="${MEM:-12G}"; DT="${DT:-0.5}"
PARTITION="${PARTITION:-gpu}"; PLAT="${PLAT:-OpenCL}"; ONLY="${ONLY:-both}"
# simulated times are fixed (20 ps production + 1.25 ps equilibration per window, 40 ps per heating stage, 1 ns NPT); steps = time / DT
read -r PROD EQUIL HEAT NPT < <(python3 -c "
dt=$DT
assert 0<dt<=0.5, 'DT must be > 0 and <= 0.5 fs (the scripts refuse more)'
print(round(20000/dt), round(1250/dt), round(40000/dt), round(1000000/dt))")
EQX="--heat-steps $HEAT --npt-steps $NPT --timestep-fs $DT"
SAMP="--lambda-points $WINDOWS --equil-steps $EQUIL --prod-steps $PROD --timestep-fs $DT"
run() { if [ "${DRY_RUN:-0}" = 1 ]; then echo "DRY RUN: $*" >&2; echo 0; else "$@"; fi; }
# --- checks: stop early with a clear message
for f in cluster/run_replica.sbatch scripts/water_restraint.py scripts/check_reactive_water.py runs/classical/leg1_R_I_scaffold.xml runs/classical/leg2_I_P_scaffold.xml runs/classical/solvated; do
  [ -e "$f" ] || { echo "MISSING: $f"; exit 1; }
done
grep -q water_restraint scripts/run_leg_mapping_fep.py || { echo "scripts/run_leg_mapping_fep.py has no water restraint: copy the new one"; exit 1; }
grep -q restrain_water scripts/equilibrate_state.py   || { echo "scripts/equilibrate_state.py has no --restrain-water: copy the new one"; exit 1; }
grep -q "^EQ0=10; FEP0=100" cluster/run_replica.sbatch || { echo "cluster/run_replica.sbatch is the old copy (different seeds per step): copy the new one"; exit 1; }
bash -n cluster/run_replica.sbatch
mkdir -p logs runs/classical/eq runs/classical/leg1_R_I_fep runs/classical/leg2_I_P_fep
PS=$(python3 -c "print($WINDOWS*$PROD*$DT/1000)")
echo "timestep $DT fs"
echo "replica $R | $WINDOWS windows x $PROD steps x $DT fs = $PS ps production | equilibration/window $EQUIL steps | $PLAT on $PARTITION | mem $MEM"
echo "classical equilibration args: $EQX"
J1=""
if [ "$ONLY" = both ] || [ "$ONLY" = 1 ]; then
  J1=$(STEP=1 PLAT="$PLAT" EQ_EXTRA="$EQX" SAMPLE_ARGS="$SAMP" run sbatch --parsable --partition="$PARTITION" --array="$R" --mem="$MEM" --job-name=evb_s1 cluster/run_replica.sbatch)
  echo "step 1 submitted: job $J1"
  [ "$ONLY" = both ] && [ "${DRY_RUN:-0}" != 1 ] && sleep 30   # lets step 1 take the first GPU (K20c) before step 2 starts
fi
if [ "$ONLY" = both ] || [ "$ONLY" = 2 ]; then
  DEP=(); [ "${SERIAL:-0}" = 1 ] && [ -n "$J1" ] && DEP=(--dependency="afterany:${J1}")
  J2=$(STEP=2 PLAT="$PLAT" EQ_EXTRA="$EQX" SAMPLE_ARGS="$SAMP" run sbatch --parsable --partition="$PARTITION" --array="$R" --mem="$MEM" --job-name=evb_s2 ${DEP[@]+"${DEP[@]}"} cluster/run_replica.sbatch)
  echo "step 2 submitted: job $J2 ${DEP[@]+(waits for step 1)}"
fi
[ "${DRY_RUN:-0}" = 1 ] || squeue -u "${USER:-$(whoami)}"
echo "check GPUs:  head -n 12 logs/evb_s1_*_${R}.out logs/evb_s2_*_${R}.out | grep -E 'host|CUDA_VISIBLE'"
echo "output: runs/classical/leg1_R_I_fep/replica${R}  runs/classical/leg2_I_P_fep/replica${R}"
