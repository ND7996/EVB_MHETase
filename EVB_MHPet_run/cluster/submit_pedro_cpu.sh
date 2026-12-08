#!/usr/bin/env bash
# Run Pedro mutants on the CPU partitions (OpenMM CPU platform), spread equally over several partitions, same settings as the GPU runs.
#   bash cluster/submit_pedro_cpu.sh                        # all 15 mutants over CPU_PARTS (default: normal1 normal2 highmem normal3), round robin
#   ONLY="F415A S131G" bash cluster/submit_pedro_cpu.sh     # a subset
#   DRY_RUN=1 bash cluster/submit_pedro_cpu.sh              # print the sbatch commands only
# Per mutant (one chain per structure, all on the SAME partition): prep -> step 1 -> step 2 -> analysis. SERIAL=1: step 2 waits for step 1 (default: both start once prep is done).
# Options (environment): CPU_PARTS="normal1 normal2 highmem normal3"  CPU_CPUS=<cores per job; default min(16, cores of the partition's smallest node)>  CPU_MEM=6G
#   CPU_TIME=<limit; default = the partition's time limit>  REPLICA=1  SERIAL=0|1  WT_AN=<job id of the wildtype analysis: mutant analysis then waits for it>
# The wildtype stays on the GPU (cluster/submit_pedro_all.sh). Results stay in runs/ (not committed). Safe to run again (finished work is skipped).
set -euo pipefail
cd "$(dirname "$0")/.."
LIST=cluster/pedro_variants.txt
read -r -a PARTS <<< "${CPU_PARTS:-normal1 normal2 highmem normal3}"
if [ -n "${ONLY:-}" ]; then MUT="$ONLY"; else MUT=$(grep -v -x wildtype "$LIST" | tr '\n' ' '); fi
REPLICA="${REPLICA:-1}"; CPU_MEM="${CPU_MEM:-6G}"
for f in cluster/prep_pedro.sbatch cluster/run_pedro_step.sbatch cluster/analyze_pedro.sbatch; do [ -e "$f" ] || { echo "MISSING $f"; exit 1; }; done
head -c 200 all_structs/snapshots/wildtype_model*.pdb | grep -q "^version https://git-lfs" && { echo "snapshots are Git LFS pointers: run git lfs pull"; exit 1; }
sb() { if [ "${DRY_RUN:-0}" = 1 ]; then echo "DRY RUN: sbatch $*" >&2; echo 0; else sbatch --parsable "$@"; fi; }
# resources per partition from sinfo (fallbacks when sinfo is not available)
cpus_of() { local c; c=$(sinfo -h -p "$1" -o %c 2>/dev/null | sort -n | head -1 | tr -dc 0-9); c=${c:-16}; [ "$c" -gt 16 ] && c=16; echo "${CPU_CPUS:-$c}"; }
time_of() { local t; t=$(sinfo -h -p "$1" -o %l 2>/dev/null | head -1 | tr -d ' '); case "$t" in ""|infinite|UNLIMITED) t=30-00:00:00;; esac; echo "${CPU_TIME:-$t}"; }
mkdir -p logs; k=0
for v in $MUT; do
  i=$(grep -n -x "$v" "$LIST" | cut -d: -f1); [ -n "$i" ] || { echo "unknown structure $v"; exit 1; }
  [ "$v" = wildtype ] && { echo "skipping wildtype (GPU)"; continue; }
  ls all_structs/snapshots/${v}_model*.pdb >/dev/null 2>&1 || { echo "MISSING snapshot for $v"; exit 1; }
  P="${PARTS[$((k % ${#PARTS[@]}))]}"; k=$((k+1)); C=$(cpus_of "$P"); T=$(time_of "$P")
  RES=(--partition="$P" --gres=none --cpus-per-task="$C" --mem="$CPU_MEM" --time="$T" --array="$i")
  PR=$(sb --partition="$P" --array="$i" cluster/prep_pedro.sbatch)
  S1=$(sb "${RES[@]}" --job-name=s1 --dependency=afterok:"$PR" --export=ALL,STEP=1,PLAT=CPU,REPLICA="$REPLICA" cluster/run_pedro_step.sbatch)
  D2=afterok:"$PR"; [ "${SERIAL:-0}" = 1 ] && D2=afterok:"$S1"
  S2=$(sb "${RES[@]}" --job-name=s2 --dependency="$D2" --export=ALL,STEP=2,PLAT=CPU,REPLICA="$REPLICA" cluster/run_pedro_step.sbatch)
  DA=afterany:"$S1":"$S2"; [ -n "${WT_AN:-}" ] && DA="$DA:$WT_AN"
  AN=$(sb --partition="$P" --array="$i" --dependency="$DA" cluster/analyze_pedro.sbatch)
  printf '%-6s idx %-2s %-8s %2s cores %s   prep %s  s1 %s  s2 %s  analysis %s\n' "$v" "$i" "$P" "$C" "$T" "$PR" "$S1" "$S2" "$AN"
done
[ "${DRY_RUN:-0}" = 1 ] || squeue -u "${USER:-$(whoami)}"
