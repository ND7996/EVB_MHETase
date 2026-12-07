#!/usr/bin/env bash
# Prepare ONE Pedro structure (wildtype or mutant) exactly like scripts/prepare_all.sh does for the Pinto WT, in its own folder runs/pedro/<variant>/.
# Run from anywhere:  bash scripts/pedro/prepare_variant.sh <variant> [PLATFORM]       (PLATFORM for the bounded relaxations: CPU (default) or OpenCL/CUDA)
#   variant = wildtype | E226T | F415A | ...   (needs all_structs/snapshots/<variant>_model*.pdb)
# Steps: Pedro snapshot -> dry R/P/path inputs (make_inputs.py) -> prepare (solvate R and P with the shared TIP3P/Na+ in the Pinto 96.13 A cubic box) -> relax R, P
#        -> provisional I (HIE486 + ASH450) -> relax I -> scaffolds of leg 1 and leg 2.  Idempotent: stops at once if both scaffolds exist.
# Output: runs/pedro/<variant>/inputs (dry inputs + input_report.json)   runs/pedro/<variant>/classical (same layout as runs/classical)
set -euo pipefail
cd "$(dirname "$0")/../.."
V="${1:?variant name, e.g. wildtype or F415A}"; PLAT="${2:-CPU}"
SNAP=$(ls all_structs/snapshots/"${V}"_model*.pdb 2>/dev/null | head -n 1); [ -n "$SNAP" ] || { echo "no snapshot all_structs/snapshots/${V}_model*.pdb"; exit 1; }
BASE="runs/pedro/$V"; RUN="$BASE/classical"
export MHPET_INPUT_DIR="$PWD/$BASE/inputs" MHPET_DOCS_MAP="$PWD/$BASE/inputs/candidate_R_path_P_map.json.gz" MHPET_RUN_DIR="$PWD/$RUN"
if [ -f "$RUN/leg1_R_I_scaffold.xml" ] && [ -f "$RUN/leg2_I_P_scaffold.xml" ] && [ -f "$RUN/solvated/I/short_run/final.pdb" ]; then echo "$V already prepared"; exit 0; fi
[ -d "$RUN" ] && { echo "$RUN exists but is incomplete: move it away (mv $RUN ${RUN}_unfinished_\$(date +%m%d_%H%M)) and rerun"; exit 2; }
echo "== $V: snapshot $SNAP  platform $PLAT  $(date)"
python scripts/pedro/make_inputs.py --snapshot "$SNAP" --out "$BASE/inputs"
python scripts/two_step_protocol.py --mode prepare --run --output-dir "$RUN"
python scripts/relax_state.py --state R --platform "$PLAT"
python scripts/relax_state.py --state P --platform "$PLAT"
python scripts/build_provisional_I.py
python scripts/relax_state.py --state I --platform "$PLAT"
python scripts/build_two_leg_scaffolds.py --leg 1 --run-dir "$RUN"
python scripts/build_two_leg_scaffolds.py --leg 2 --run-dir "$RUN"
echo "== $V prepared $(date)"
