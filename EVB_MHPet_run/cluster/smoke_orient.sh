#!/usr/bin/env bash
# 2-minute plumbing test of the Hw2-NE2 orientation restraint (equilibration + sampling start). Results are NOT usable; they go to runs/smoke_orient_*.
# Run on a GPU node from EVB_MHPet_run:  srun -p gpu --gres=gpu:1 --cpus-per-task=2 --mem=8G --time=00:20:00 bash cluster/smoke_orient.sh
set -eo pipefail
cd "$(dirname "$0")/.."
module load conda/miniconda3; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate mhpet-two-step
rm -rf runs/smoke_orient_eq runs/smoke_orient_leg1
START=runs/classical/eq/R_rep1/equilibrated.cif; [ -f "$START" ] || START=runs_noorient/R_rep1/equilibrated.cif
[ -f "$START" ] || { echo "no equilibrated R structure found for the sampling smoke test"; exit 1; }
echo "== 1/2 equilibration smoke test"
python scripts/equilibrate_state.py --state R --seed 1 --platform OpenCL --smoke --restrain-water --restrain-orientation --out runs/smoke_orient_eq 2>&1 | grep -E "restraint|Hw2_NE2_A|wrote|Error|error" | cut -c1-200
echo "== 2/2 sampling smoke test (start: $START)"
python scripts/run_leg_mapping_fep.py --leg 1 --smoke --replica 9 --seed 9 --platform OpenCL --start-geometry "$START" --restrain-orientation --lambda-points 5 --equil-steps 10 --prod-steps 20 --out runs/smoke_orient_leg1 2>&1 | grep -E "restraint|Refusing|Error|error|complete" | cut -c1-250
echo "== done: if both parts showed 'orientation restraint on Hw2-NE2' and no error, the new restraint works on the real system"
