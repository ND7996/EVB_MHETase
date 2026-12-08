#!/usr/bin/env bash
# Mutants on the CPU partitions, ONE JOB PER 14 CORES AT A TIME (the cluster oversubscribes CPUs: OverSubscribe=FORCE, so Slurm itself would stack many jobs on a node).
# The mutants are put, in PRIORITY order, on "slots" = chains of jobs that run strictly one after the other (afterany): normal1, normal2, normal3 one slot each, highmem three slots (42 cores).
# Each slot runs mutant A step 1, A step 2, A analysis-ready, then mutant B step 1, ... so complete mutants come out early. Priority 1..6 are the heads of the 6 slots (they start now); 7..12 second; 13..15 third.
#   bash cluster/submit_pedro_cpu.sh                                       # all 15 mutants in file order
#   PRIORITY="S131G H488A F415A R411A" bash cluster/submit_pedro_cpu.sh     # these first (in this order); the rest follow in file order
#   DRY_RUN=1 bash cluster/submit_pedro_cpu.sh                              # print the sbatch commands only
# Env: SLOTS="normal1 normal2 normal3 highmem highmem highmem"  CPU_CPUS=14  CPU_MEM=6G  REPLICA=1  WT_AN=<wildtype analysis job id (mutant analysis then waits for it)>  FORCE=1 (skip the busy check)
# Preparation is not repeated (done); a step skips finished work and renames unfinished folders (never deletes). Results stay in runs/ (not committed).
set -euo pipefail
cd "$(dirname "$0")/.."
LIST=cluster/pedro_variants.txt
read -r -a SLOTS <<< "${SLOTS:-normal1 normal2 normal3 highmem highmem highmem}"
ORDER=""; for v in ${PRIORITY:-}; do grep -q -x "$v" "$LIST" || { echo "unknown structure $v"; exit 1; }; ORDER="$ORDER $v"; done
for v in $(grep -v -x wildtype "$LIST"); do case " $ORDER " in *" $v "*) ;; *) ORDER="$ORDER $v";; esac; done
C="${CPU_CPUS:-14}"; M="${CPU_MEM:-6G}"; REPLICA="${REPLICA:-1}"
sb() { if [ "${DRY_RUN:-0}" = 1 ]; then echo "DRY RUN: sbatch $*" >&2; echo 0; else sbatch --parsable "$@"; fi; }
if [ "${DRY_RUN:-0}" != 1 ] && [ -z "${FORCE:-}" ] && command -v squeue >/dev/null; then
  for p in $(printf '%s\n' "${SLOTS[@]}" | sort -u); do n=$(squeue -h -u "${USER:-$(whoami)}" -p "$p" | wc -l); [ "$n" = 0 ] || { echo "you still have $n job(s) in partition $p: cancel them first (scancel -u \$USER --partition=$p) or set FORCE=1"; exit 1; }; done
fi
mkdir -p logs; declare -A LAST; k=0
for v in $ORDER; do
  i=$(grep -n -x "$v" "$LIST" | cut -d: -f1); s=$((k % ${#SLOTS[@]})); P="${SLOTS[$s]}"; k=$((k+1))
  [ -f "runs/pedro/$v/classical/leg2_I_P_scaffold.xml" ] || { echo "$v is not prepared: bash scripts/pedro/prepare_variant.sh $v CPU (or sbatch --array=$i cluster/prep_pedro.sbatch)"; exit 1; }
  RES=(--partition="$P" --gres=none --cpus-per-task="$C" --mem="$M" --time=30-00:00:00 --array="$i")
  D1=(); [ -n "${LAST[$s]:-}" ] && D1=(--dependency=afterany:"${LAST[$s]}")
  S1=$(sb "${RES[@]}" "${D1[@]}" --job-name=s1 --export=ALL,STEP=1,PLAT=CPU,REPLICA="$REPLICA" cluster/run_pedro_step.sbatch)
  S2=$(sb "${RES[@]}" --dependency=afterany:"$S1" --job-name=s2 --export=ALL,STEP=2,PLAT=CPU,REPLICA="$REPLICA" cluster/run_pedro_step.sbatch)
  DA=afterany:"$S1":"$S2"; [ -n "${WT_AN:-}" ] && DA="$DA:$WT_AN"
  AN=$(sb --partition="$P" --array="$i" --dependency="$DA" --job-name=an cluster/analyze_pedro.sbatch)
  LAST[$s]="$S2"
  printf '%2d. %-6s idx %-2s slot %d %-8s s1 %s -> s2 %s   analysis %s\n' "$k" "$v" "$i" "$s" "$P" "$S1" "$S2" "$AN"
done
[ "${DRY_RUN:-0}" = 1 ] || squeue -u "${USER:-$(whoami)}" -o "%i %j %P %T %r"
