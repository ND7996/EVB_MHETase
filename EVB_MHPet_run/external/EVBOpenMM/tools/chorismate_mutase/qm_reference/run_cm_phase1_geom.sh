#!/bin/bash
#SBATCH --job-name=cm_qm
#SBATCH --qos=gp_bscls
#SBATCH --time=24:00:00
#SBATCH --ntasks 16
#SBATCH --account=bsc72
#SBATCH --array=1-1
#SBATCH --output=cm_qm_%a_%A.out
#SBATCH --error=cm_qm_%a_%A.err

module unload impi

module load openmpi/4.1.5
module load orca/5.0.3

export ORCA_BIN=/apps/GPP/ORCA/5.0.3/OPENMPI/orca

export PATH=$PATH:/apps/GPP/ORCA/5.0.3/OPENMPI

if [[ $SLURM_ARRAY_TASK_ID = 1 ]]; then
cd ${SLURM_SUBMIT_DIR}/runs_phase1/prephenate_orderA_opt && bash run.sh
fi

