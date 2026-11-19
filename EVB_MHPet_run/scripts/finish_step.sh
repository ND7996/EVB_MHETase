#!/usr/bin/env bash
# After sampling: analyse, fit and plot one step.  Usage (from EVB_MHPet_run):  bash scripts/finish_step.sh STEP [PLATFORM]
set -euo pipefail
cd "$(dirname "$0")/.."
STEP="${1:?usage: bash scripts/finish_step.sh STEP(1|2) [PLATFORM]}"; PLAT="${2:-CUDA}"
case "$STEP" in 1) LEGDIR=leg1_R_I_fep;; 2) LEGDIR=leg2_I_P_fep;; *) echo "STEP must be 1 or 2" >&2; exit 2;; esac
NREP="${NREP:-2}"; missing=0
for r in $(seq 1 "$NREP"); do [ -f "runs/classical/$LEGDIR/replica$r/run_summary.json" ] || { echo "NOT FINISHED: replica $r"; missing=1; }; done
[ "$missing" = 0 ] || { echo "Wait for all $NREP replicas (see tail -qn1 runs/classical/$LEGDIR/replica*/energies.csv)."; exit 1; }
bash scripts/run_step.sh "$STEP" analyze "$PLAT" "$NREP" || echo "analyze raised flags (exit $?): read them in runs/classical/leg${STEP}_sampling_diagnostics.json before trusting the fit"
bash scripts/run_step.sh "$STEP" fit "$PLAT" "$NREP"
bash scripts/run_step.sh "$STEP" plot "$PLAT" "$NREP"
echo "plot: runs/classical/plots/leg${STEP}.png"
