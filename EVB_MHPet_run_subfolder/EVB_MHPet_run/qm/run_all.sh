#!/usr/bin/env bash
# Optimise I (TI2) first, then R, then P. Usage: bash qm/run_all.sh [RUN_DIR] ; resumable per state (a state with qm/results/<S>/summary.json showing both stages is skipped)
set -uo pipefail
cd "$(dirname "$0")/.."
RUN="${1:-runs/classical}"
for S in I R P; do
  if [ -f "qm/results/$S/stage2_final.xyz" ]; then echo "skip $S"; continue; fi
  python qm/qmmm_opt.py --state "$S" --run-dir "$RUN" --out "qm/results/$S" > "qm/results/$S.log" 2>&1 || true
done
