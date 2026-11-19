#!/usr/bin/env bash
# After both fits: assemble the two-step profile and plot the level diagram. Usage (from EVB_MHPet_run): bash scripts/combine_steps.sh
set -euo pipefail
cd "$(dirname "$0")/.."
NREP="${NREP:-2}"; diag=()
if [ "$NREP" -lt 3 ]; then diag=(--diagnostic); echo "NOTE: $NREP replicas per step -> profile is assembled with --diagnostic (labelled diagnostic, not production)."; fi
python scripts/assemble_two_leg_profile.py runs/classical/leg1_fit.json runs/classical/leg2_fit.json "${diag[@]}" \
  --acknowledge-shared-intermediate-consistency --out runs/classical/two_step_profile.json
python scripts/plot_results.py levels runs/classical/two_step_profile.json --out runs/classical/plots/two_step_levels
