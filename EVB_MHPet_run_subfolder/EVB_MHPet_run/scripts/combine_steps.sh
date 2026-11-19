#!/usr/bin/env bash
# After both fits: assemble the two-step profile and plot the level diagram. Usage (from EVB_MHPet_run): bash scripts/combine_steps.sh
set -euo pipefail
cd "$(dirname "$0")/.."
python scripts/assemble_two_leg_profile.py runs/classical/leg1_fit.json runs/classical/leg2_fit.json \
  --acknowledge-shared-intermediate-consistency --out runs/classical/two_step_profile.json
python scripts/plot_results.py levels runs/classical/two_step_profile.json --out runs/classical/plots/two_step_levels
