#!/usr/bin/env bash
# Restart replicas of ONE step without touching anything else.
# Usage (from EVB_MHPet_run, env active):
#   bash scripts/clean_start.sh STEP            restart all replicas of that step (NREP, default 2)
#   bash scripts/clean_start.sh STEP 2 3        restart only replicas 2 and 3 (replica 1 keeps running)
#   LONG=1 bash scripts/clean_start.sh STEP ... long protocol instead of the quick one
#   DRYRUN=1 ...  show what would be stopped and moved, do nothing
#   NOLAUNCH=1 ... stop and tidy only, do not start anything
# Only processes of the named step AND the named replicas are stopped (exact match on step, replica and seed).
# The other step, and replicas you did not name, are never stopped or moved.
# Old replica folders are renamed replicaN_old_<time>, never deleted. Half-finished equilibrations (no equilibrated.cif) of THIS step's state are renamed <state>_repN_unfinished_<time>, never deleted. Nothing in the project deletes data.
set -uo pipefail
cd "$(dirname "$0")/.."
STEP="${1:?usage: bash scripts/clean_start.sh STEP(1|2) [replica numbers]}"; shift || true
case "$STEP" in 1) STATE=R; LEGDIR=leg1_R_I_fep; EQ0=10;; 2) STATE=I; LEGDIR=leg2_I_P_fep; EQ0=20;; *) echo "STEP must be 1 or 2" >&2; exit 2;; esac
NREP="${NREP:-2}"
REPS=("$@"); [ ${#REPS[@]} -gt 0 ] || REPS=($(seq 1 "$NREP"))
for r in "${REPS[@]}"; do case "$r" in 1|2|3) ;; *) echo "replica must be 1, 2 or 3 (got $r)" >&2; exit 2;; esac; done
RUN=runs/classical; DRY="${DRYRUN:-0}"
say() { echo "$*"; }
act() { if [ "$DRY" = 1 ]; then echo "   [dry-run] $*"; else "$@"; fi; }
mine() { pgrep -f "$1" | grep -v -x -e "$$" -e "$PPID" || true; }
echo "Step $STEP, replicas: ${REPS[*]}   (state $STATE)"
echo
echo "Processes that will be stopped:"
any=0
for r in "${REPS[@]}"; do
  for pat in "run_leg_mapping_fep.py --leg $STEP --replica $r " "equilibrate_state.py --state $STATE --seed $((EQ0+r)) "; do
    for pid in $(mine "$pat"); do ps -o pid=,args= -p "$pid" | cut -c1-150; any=1; done
  done
done
[ $any = 1 ] || echo "   (none running for these replicas)"
echo
echo "Processes that will NOT be touched (every other FEP / equilibration job):"
others=0
for pid in $(pgrep -f "run_leg_mapping_fep.py|equilibrate_state.py" | grep -v -x -e "$$" -e "$PPID" || true); do
  line=$(ps -o args= -p "$pid" | cut -c1-150); keep=1
  for r in "${REPS[@]}"; do
    case "$line" in *"run_leg_mapping_fep.py --leg $STEP --replica $r "*|*"equilibrate_state.py --state $STATE --seed $((EQ0+r)) "*) keep=0;; esac
  done
  if [ $keep = 1 ]; then echo "   $pid $line"; others=1; fi
done
[ $others = 1 ] || echo "   (none)"
echo
if [ "$DRY" != 1 ]; then echo "Starting in 5 s. Press Ctrl-C now to abort."; sleep 5; fi
echo "1. stopping the listed processes"
for r in "${REPS[@]}"; do
  for pat in "run_leg_mapping_fep.py --leg $STEP --replica $r " "equilibrate_state.py --state $STATE --seed $((EQ0+r)) "; do
    for pid in $(mine "$pat"); do act kill "$pid"; done
  done
done
if [ "$DRY" != 1 ]; then
  sleep 3
  for r in "${REPS[@]}"; do
    for pat in "run_leg_mapping_fep.py --leg $STEP --replica $r " "equilibrate_state.py --state $STATE --seed $((EQ0+r)) "; do
      for pid in $(mine "$pat"); do echo "   still running: forcing $pid"; kill -9 "$pid" 2>/dev/null || true; done
    done
  done
  sleep 1
fi
# if all three replicas are restarted, a launcher of this step that is still in the foreground must go too
if [ ${#REPS[@]} -eq "$NREP" ]; then for pid in $(mine "quick_run.sh $STEP"); do act kill "$pid"; done; fi
echo "2. moving old replica folders aside"
for r in "${REPS[@]}"; do
  d="$RUN/$LEGDIR/replica$r"
  if [ -d "$d" ]; then act mv "$d" "${d}_old_$(date +%m%d_%H%M%S)"; else echo "   replica$r: no sampling folder"; fi
done
echo "3. checking equilibrations"
for r in "${REPS[@]}"; do
  d="$RUN/eq/${STATE}_rep$r"
  if [ -f "$d/equilibrated.cif" ]; then echo "   ${STATE}_rep$r: finished, kept"
  elif [ -d "$d" ]; then echo "   ${STATE}_rep$r: unfinished, moved aside (not deleted) so it can be redone"; act mv "$d" "${d}_unfinished_$(date +%m%d_%H%M%S)"
  else echo "   ${STATE}_rep$r: not done yet, will be equilibrated"; fi
done
if [ "${NOLAUNCH:-0}" = 1 ]; then echo "4. NOLAUNCH=1: nothing started"; exit 0; fi
echo "4. starting (quick_run.sh skips replicas that are already running or finished)"
if [ "$DRY" = 1 ]; then DRYRUN=1 bash scripts/quick_run.sh "$STEP"; else exec bash scripts/quick_run.sh "$STEP"; fi
