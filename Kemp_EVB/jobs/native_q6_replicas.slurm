#!/usr/bin/env bash
#SBATCH --job-name=kemp-q6-reconstruction
#SBATCH --array=0-29
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G

# Submit from EVB_MHETase root. Set your account/partition/time at submission.
# Required environment variables: Q6_BIN and QFEP_BIN (absolute executable paths).
set -euo pipefail
: "${Q6_BIN:?Set Q6_BIN to the built Qdyn6 executable}"
: "${QFEP_BIN:?Set QFEP_BIN to the built Qfep6 executable}"
: "${SLURM_ARRAY_TASK_ID:?Use sbatch to submit this array job}"
kemp_repo="${EVB_REPO_DIR:-${SLURM_SUBMIT_DIR:?Submit from the repository root}}"
kemp_runs="${KEMP_Q6_RUN_ROOT:-$kemp_repo/Kemp_EVB/runs/native_q6_replicas}"
kemp_seed=$((101 + SLURM_ARRAY_TASK_ID))
kemp_replica="$kemp_runs/replica_$kemp_seed"
[[ "$Q6_BIN" = /* && "$QFEP_BIN" = /* && -x "$Q6_BIN" && -x "$QFEP_BIN" ]] || { echo 'Q6_BIN/QFEP_BIN must be executable'; exit 2; }
python "$kemp_repo/Kemp_EVB/scripts/native_q6.py" --output-dir "$kemp_replica" --seed "$kemp_seed" --resume --run --qdyn "$Q6_BIN"
cd "$kemp_replica"
# This input has related-GNCA provenance. Confirm applicability for exact Des27 parity.
"$QFEP_BIN" < qfep_related_protocol.inp > qfep.out
printf 'QFEP output: %s/qfep.out\nInspect sampling and every replica before reporting a barrier.\n' "$kemp_replica"
