#!/usr/bin/env bash
# Quick (overnight) sampling for one step, all replicas in parallel (NREP, default 2; NREP=3 for three).
# Usage (from EVB_MHPet_run, env mhpet-two-step active):  bash scripts/quick_run.sh STEP [PLATFORM]
#   STEP 1 = R to I, STEP 2 = I to P.   Default (quick): 41 windows, 5,000 equil + 40,000 production steps per window (10 ps).
#   LONG=1 bash scripts/quick_run.sh STEP   uses the long protocol instead: 51 windows, 10,000 equil + 80,000 production steps (20 ps).
# - equilibrates any replica whose equilibrated.cif is missing (one after another), then starts its sampling in the background
# - leaves alone any replica that is already sampling or being equilibrated, and skips finished ones
# - moves an unfinished replica folder (no run_summary.json) aside as replicaN_interrupted_<time>; never touches finished ones
# - DRYRUN=1 prints what would run without running it
set -euo pipefail
cd "$(dirname "$0")/.."
STEP="${1:?usage: bash scripts/quick_run.sh STEP(1|2) [PLATFORM]}"; PLAT="${2:-CUDA}"
case "$STEP" in
  1) STATE=R; LEGDIR=leg1_R_I_fep; EQ0=10; FEP0=100; LOG=sample;;
  2) STATE=I; LEGDIR=leg2_I_P_fep; EQ0=20; FEP0=200; LOG=sample2;;
  *) echo "STEP must be 1 or 2" >&2; exit 2;;
esac
RUN=runs/classical
NREP="${NREP:-2}"
if [ "${LONG:-0}" = 1 ]; then WIN=51; EQS=10000; PRD=80000; else WIN=41; EQS=5000; PRD=40000; fi
run() { if [ "${DRYRUN:-0}" = 1 ]; then echo "[dry-run] $*"; else "$@"; fi; }
for r in $(seq 1 "$NREP"); do
  EQ="$RUN/eq/${STATE}_rep$r"; REP="$RUN/$LEGDIR/replica$r"
  if pgrep -f "run_leg_mapping_fep.py --leg $STEP --replica $r " >/dev/null; then echo "replica $r is already sampling: left alone"; continue; fi
  if pgrep -f "equilibrate_state.py --state $STATE --seed $((EQ0+r)) " >/dev/null; then echo "replica $r is being equilibrated by another process: skipped (rerun this script when it is done)"; continue; fi
  if [ ! -f "$EQ/equilibrated.cif" ]; then
    echo "equilibrating $STATE replica $r ..."
    run python scripts/equilibrate_state.py --state "$STATE" --seed $((EQ0+r)) --platform "$PLAT" --out "$EQ"
  fi
  if [ -d "$REP" ] && [ ! -f "$REP/run_summary.json" ]; then
    run mv "$REP" "${REP}_interrupted_$(date +%H%M%S)"
  fi
  if [ -f "$REP/run_summary.json" ]; then echo "replica $r already finished: skipped"; continue; fi
  echo "starting sampling, replica $r  (log: ${LOG}_rep$r.log)"
  if [ "${DRYRUN:-0}" = 1 ]; then
    echo "[dry-run] nohup python scripts/run_leg_mapping_fep.py --leg $STEP --replica $r --seed $((FEP0+r)) --platform $PLAT --start-geometry $EQ/equilibrated.cif --equilibrated-start --lambda-points $WIN --equil-steps $EQS --prod-steps $PRD > ${LOG}_rep$r.log 2>&1 &"
  else
    nohup python scripts/run_leg_mapping_fep.py --leg "$STEP" --replica "$r" --seed $((FEP0+r)) --platform "$PLAT" \
      --start-geometry "$EQ/equilibrated.cif" --equilibrated-start \
      --lambda-points $WIN --equil-steps $EQS --prod-steps $PRD > "${LOG}_rep$r.log" 2>&1 &
  fi
done
echo
echo "All launched ($WIN windows, $EQS + $PRD steps per window = $((WIN*(EQS+PRD))) steps per replica). Monitor:"
echo "  tail -qn1 $RUN/$LEGDIR/replica*/energies.csv"
echo "  ls $RUN/$LEGDIR/replica*/run_summary.json     # one file per replica = finished"
