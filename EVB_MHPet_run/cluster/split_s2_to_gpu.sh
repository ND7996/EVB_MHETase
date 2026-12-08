#!/usr/bin/env bash
# Move STEP 2 of the mutants from the CPU chains to the GPU partition (step 1 stays on the CPU nodes). Only PENDING CPU step-2 jobs are touched; running jobs are never cancelled.
# For each pending CPU s2 job:  (1) the next job of its CPU slot gets its dependency moved to the s1 job of the same mutant (the slot is not freed early),
#                               (2) the CPU s2 and its CPU analysis job are cancelled,  (3) a GPU s2 job is submitted (4 GB, 4 CPUs, gpu partition; it waits for a free GPU),
#                               (4) the mutant's analysis is submitted again, after its s1 and the new GPU s2 (and WT_AN if set).
#   DRY_RUN=1 bash cluster/split_s2_to_gpu.sh              # print what would be done
#   WT_AN=39918 bash cluster/split_s2_to_gpu.sh            # do it
#   ONLY="S131G H488A" ...                                  # only these mutants (default: all pending CPU s2 jobs)
# Safe because step 1 and step 2 of a mutant are independent (each needs only the prepared inputs). Results stay in runs/ (not committed).
set -euo pipefail
cd "$(dirname "$0")/.."
LIST=cluster/pedro_variants.txt; ME="${USER:-$(whoami)}"; REPLICA="${REPLICA:-1}"
run() { if [ "${DRY_RUN:-0}" = 1 ]; then echo "DRY RUN: $*" >&2; echo 0; else "$@"; fi; }
dep_of() { scontrol show job "$1" 2>/dev/null | tr ' ' '\n' | grep -m1 '^Dependency=' | sed 's/^Dependency=//; s/([^)]*)//g' || true; }
part_of() { squeue -h -j "$1" -o "%P" | head -1; }
mapfile -t S2 < <(squeue -h -u "$ME" -t PD -n s2 -o "%A %K %P" | grep -E " (normal1|normal2|normal3|highmem)$" | sort -n)
[ "${#S2[@]}" -gt 0 ] || { echo "no pending CPU s2 jobs found"; exit 0; }
for line in "${S2[@]}"; do
  read -r S2ID IDX P <<< "$line"; V=$(sed -n "${IDX}p" "$LIST")
  if [ -n "${ONLY:-}" ] && ! echo " $ONLY " | grep -q " $V "; then continue; fi
  S1ID=$(dep_of "$S2ID" | sed -E 's/^[a-z]+://; s/[:,].*//')
  [ -n "$S1ID" ] || { echo "$V: cannot read the dependency of job $S2ID, skipping"; continue; }
  # next job in the same slot: a pending s1 whose dependency contains this s2
  NEXT=""; for y in $(squeue -h -u "$ME" -t PD -n s1 -p "$P" -o "%A"); do dep_of "$y" | grep -q "$S2ID" && { NEXT="$y"; break; }; done
  AN=""; for y in $(squeue -h -u "$ME" -t PD -n an -p "$P" -o "%A"); do dep_of "$y" | grep -q "$S2ID" && { AN="$y"; break; }; done
  echo "== $V (array index $IDX, partition $P): CPU s1 $S1ID -> CPU s2 $S2ID (cancel) | next in slot: ${NEXT:-none} | analysis: ${AN:-none}"
  [ -n "$NEXT" ] && run scontrol update JobId="$NEXT" Dependency=afterany:"$S1ID" >/dev/null
  run scancel "$S2ID"; [ -n "$AN" ] && run scancel "$AN"
  G=$(run sbatch --parsable --partition=gpu --gres=gpu:1 --cpus-per-task=4 --mem=4G --time=96:00:00 --array="$IDX" --job-name=s2 --export=ALL,STEP=2,PLAT=OpenCL,REPLICA="$REPLICA" cluster/run_pedro_step.sbatch)
  DA=afterany:"$S1ID":"$G"; [ -n "${WT_AN:-}" ] && DA="$DA:$WT_AN"
  NA=$(run sbatch --parsable --partition="$P" --array="$IDX" --dependency="$DA" --job-name=an cluster/analyze_pedro.sbatch)
  echo "   GPU s2 job $G; analysis job $NA"
done
[ "${DRY_RUN:-0}" = 1 ] || squeue -u "$ME" -o "%i %j %P %T %r" | head -80
