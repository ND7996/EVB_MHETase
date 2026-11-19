#!/bin/bash
#SBATCH --job-name=cm_qm
#SBATCH --qos=gp_bscls
#SBATCH --time=24:00:00
#SBATCH --ntasks 16
#SBATCH --account=bsc72
#SBATCH --array=1-4
#SBATCH --output=cm_qm_%a_%A.out
#SBATCH --error=cm_qm_%a_%A.err

module unload impi

module load openmpi/4.1.5
module load orca/5.0.3

export ORCA_BIN=/apps/GPP/ORCA/5.0.3/OPENMPI/orca

export PATH=$PATH:/apps/GPP/ORCA/5.0.3/OPENMPI

if [[ $SLURM_ARRAY_TASK_ID = 1 ]]; then
cd ${SLURM_SUBMIT_DIR}/runs_stageB/ts_gas && bash run.sh
fi

if [[ $SLURM_ARRAY_TASK_ID = 2 ]]; then
cd ${SLURM_SUBMIT_DIR}/runs_stageB/ts_cpcm && bash run.sh
fi

if [[ $SLURM_ARRAY_TASK_ID = 3 ]]; then
cd ${SLURM_SUBMIT_DIR}/runs_stageB/ts_smd && bash run.sh
fi

if [[ $SLURM_ARRAY_TASK_ID = 4 ]]; then
cd ${SLURM_SUBMIT_DIR}/runs_stageB/scan_O7C5_gas && bash run.sh
fi

