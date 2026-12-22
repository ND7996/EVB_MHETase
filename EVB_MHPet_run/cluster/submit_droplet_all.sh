#!/bin/bash
# One SEPARATE job (own job number and name, e.g. F415A_s1) for every structure and step of the spherical-droplet runs.
# Usage: bash cluster/submit_droplet_all.sh [first_line] [last_line]   (lines of cluster/pedro_variants.txt; default 1 16)
# Order: for each structure step 1 then step 2, so both steps of a structure finish close together; the wild type goes first.
# Skips nothing by itself: a finished folder is recognised by the job ("records already present"), so resubmitting is safe.
# SKIP="wildtype:1 E226T:1" skips structure:step pairs that are already running.
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")/..}"
A="${1:-1}"; B="${2:-16}"
for i in $(seq "$A" "$B"); do
  V=$(sed -n "${i}p" cluster/pedro_variants.txt)
  for s in 1 2; do
    case " ${SKIP:-} " in *" $V:$s "*) echo "skip $V step $s"; continue;; esac
    id=$(STEP=$s VIDX=$i sbatch --parsable --job-name="${V}_s${s}" --export=ALL cluster/run_droplet_step.sbatch)
    echo "$V step $s -> job $id"
  done
done
