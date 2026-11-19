#!/usr/bin/env bash
# STEP 1 (R to I).  Usage (from EVB_MHPet_run, env mhpet-two-step active):
#   bash scripts/step1.sh setup                 once: check GPU, restore structures, build the scaffold (calls run_step.sh)
#   bash scripts/step1.sh smoke                 optional 5-minute plumbing test (calls run_step.sh)
#   bash scripts/step1.sh start short            start / add replicas, quick protocol (41 windows, 10 ps); nothing running is stopped
#   bash scripts/step1.sh start long             same, long protocol (51 windows, 20 ps)
#   bash scripts/step1.sh restart short [R...]   stop and redo the named replicas only (default 1 2 3), then start
#   bash scripts/step1.sh restart long [R...]
#   bash scripts/step1.sh status short|long      progress of each replica and running jobs of this step
#   bash scripts/step1.sh finish                 when all replicas are finished (2 by default; NREP=3 for three): analyse, fit, plot
#   DRYRUN=1 in front previews start / restart.
set -uo pipefail
cd "$(dirname "$0")/.."
export NREP="${NREP:-2}"; STEP=1; LEGDIR=leg1_R_I_fep
MODE="${1:?usage: bash scripts/step1.sh setup|smoke|start|restart|status|finish [short|long] [replicas]}"; PROTO="${2:-short}"
case "$PROTO" in short) unset LONG; TOTAL=1845000;; long) export LONG=1; TOTAL=4590000;; *) echo "protocol must be short or long" >&2; exit 2;; esac
case "$MODE" in
  setup) exec bash scripts/run_step.sh "$STEP" setup CUDA;;
  smoke) exec bash scripts/run_step.sh "$STEP" smoke CUDA;;
  start) exec bash scripts/quick_run.sh "$STEP";;
  restart) shift; shift || true; exec bash scripts/clean_start.sh "$STEP" "$@";;
  status)
    echo "Step $STEP, $PROTO protocol ($TOTAL steps per replica)"
    for r in $(seq 1 "$NREP"); do
      d="runs/classical/$LEGDIR/replica$r"
      if [ -f "$d/run_summary.json" ]; then echo "  replica $r: FINISHED"
      elif [ -f "$d/energies.csv" ]; then s=$(tail -n1 "$d/energies.csv" | cut -d, -f1); echo "  replica $r: step $s of $TOTAL ($(( s * 100 / TOTAL )) %)"
      else echo "  replica $r: not started (still equilibrating, or not launched)"; fi
    done
    echo "Running jobs of this step:"; pgrep -af "run_leg_mapping_fep.py --leg $STEP |equilibrate_state.py --state R " | cut -c1-120 || true;;
  finish) exec bash scripts/finish_step.sh "$STEP";;
  *) echo "unknown mode: $MODE" >&2; exit 2;;
esac
