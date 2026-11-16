#!/bin/bash
#SBATCH -J g16_job   
#SBATCH --ntasks=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=4GB
#SBATCH --nodelist=methionine
#SBATCH --partition=cpu

g16root="/usr/local/g16"
    export g16root GAUSS_SCRDIR
    . $g16root/g16/bsd/g16.profile

#name of the input file
input=$1

#create scratch space for the job
export GAUSS_SCRDIR=/scratch/borrar/${USER}/${SLURM_JOB_ID}
tempdir=${GAUSS_SCRDIR}
mkdir -p ${tempdir}

g16 ${input}.inp > ${input}.log

exit 0





