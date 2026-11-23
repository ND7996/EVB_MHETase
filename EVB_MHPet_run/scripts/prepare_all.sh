#!/usr/bin/env bash
# Rebuild every prepared state and both leg scaffolds from the committed lab inputs (CPU is sufficient; ~15 min). Alternative: restore_prepared_structures.py.
# Usage: bash scripts/prepare_all.sh [PLATFORM]    (PLATFORM for the bounded relaxations: CPU (default), CUDA)
set -euo pipefail
cd "$(dirname "$0")/.."
PLAT="${1:-CPU}"
python scripts/check_environment.py --platform "$PLAT"
python scripts/two_step_protocol.py --mode audit
python scripts/two_step_protocol.py --mode prepare --run
python scripts/relax_state.py --state R --platform "$PLAT"
python scripts/relax_state.py --state P --platform "$PLAT"
python scripts/build_provisional_I.py
python scripts/relax_state.py --state I --platform "$PLAT"
python scripts/build_two_leg_scaffolds.py --leg 1
python scripts/build_two_leg_scaffolds.py --leg 2
echo "Prepared. Next: RUN_ON_GPU.md (equilibration, sampling)."
