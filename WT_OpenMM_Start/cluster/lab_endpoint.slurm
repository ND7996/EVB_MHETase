#!/bin/bash
#SBATCH --job-name=mhetase-lab
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gpus=1
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=slurm-mhetase-lab-%j.out

# Submit from WT_OpenMM_Start after activating mhetase-lab-openmm.
# Set your site's account/partition/GPU directives before submission.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit this job with sbatch from WT_OpenMM_Start}"
[[ -f scripts/lab_openmm.py ]] || { echo 'Submit from WT_OpenMM_Start.' >&2; exit 1; }
PYTHON_BIN="${MHETASE_PYTHON:-python}"
RUN_DIR="${MHETASE_RUN_DIR:-runs/lab_cluster_10ps}"
STATE="${MHETASE_STATE:-R}"
CONFIG="${MHETASE_CONFIG:-cluster/lab_10ps.json}"
[[ "$STATE" == R || "$STATE" == P ]] || { echo 'MHETASE_STATE must be R or P.' >&2; exit 1; }
export OPENMM_CPU_THREADS=1
"$PYTHON_BIN" -c "import openmm; print('OpenMM', openmm.__version__); print('Platforms:', [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())])"
if [[ ! -e "$RUN_DIR" ]]; then
    "$PYTHON_BIN" -u scripts/lab_openmm.py --mode prepare --output-dir "$RUN_DIR"
fi
[[ -f "$RUN_DIR/setup_audit.json" ]] || { echo 'Preparation is incomplete or this is the wrong route. Inspect the existing folder; do not overwrite it.' >&2; exit 1; }
"$PYTHON_BIN" -u scripts/lab_openmm.py --mode run --state "$STATE" --config "$CONFIG" --output-dir "$RUN_DIR"
