#!/usr/bin/env bash
# Run EVB step 1 and step 2 for the Pedro wildtype and all mutants (cluster/pedro_variants.txt), with the same settings as the Pinto-structure wildtype.
#   bash cluster/submit_pedro_all.sh                      # all 16 structures
#   ONLY="wildtype F415A" bash cluster/submit_pedro_all.sh  # a subset (wildtype first is recommended: it sets the reference)
#   DRY_RUN=1 bash cluster/submit_pedro_all.sh              # print the sbatch commands only
# What is submitted (arrays over the structures; each task depends on the same-index task of the previous array, so one failed structure does not block the others):
#   1. prep      (CPU)  scripts/pedro/prepare_variant.sh      dry inputs, solvation, relaxations, intermediate, scaffolds          [MAXPREP at a time, default 4]
#   2. step 1    (GPU)  cluster/run_pedro_step.sbatch STEP=1  R equilibration + 51 windows, both water restraints                  [MAXGPU at a time, default 2]
#   3. step 2    (GPU)  cluster/run_pedro_step.sbatch STEP=2  I equilibration + 51 windows, no restraints                           [MAXGPU at a time, default 2; SERIAL=1 waits for step 1]
#   4. analysis  (CPU)  cluster/analyze_pedro.sbatch          window check + fixed alpha/H12 evaluation; the wildtype task runs first (reference + grid refit)
# Options (environment): MAXGPU=2 MAXPREP=4 REPLICA=1 PLAT=OpenCL SERIAL=0|1 GPU_PARTITION=gpu CPU_PARTITION=gpu DRY_RUN=1 (CPU jobs default to the gpu partition)
# Safe to run again: finished preparations, equilibrations and samplings are skipped; unfinished folders are renamed, never deleted. Results stay in runs/ (not committed).
set -euo pipefail
cd "$(dirname "$0")/.."
LIST=cluster/pedro_variants.txt; N=$(wc -l < "$LIST")
if [ -n "${ONLY:-}" ]; then ARR=""; for v in $ONLY; do i=$(grep -n -x "$v" "$LIST" | cut -d: -f1); [ -n "$i" ] || { echo "unknown structure $v (see $LIST)"; exit 1; }; ARR="$ARR,$i"; done; ARR="${ARR#,}"; else ARR="1-$N"; fi
MAXGPU="${MAXGPU:-2}"; MAXPREP="${MAXPREP:-4}"; export REPLICA="${REPLICA:-1}" PLAT="${PLAT:-OpenCL}"
GP=(--partition="${GPU_PARTITION:-gpu}"); CP=(--partition="${CPU_PARTITION:-gpu}")   # CPU jobs also go to the gpu partition (compute02): the conda module only exists there, vcompute* have none
for f in cluster/prep_pedro.sbatch cluster/run_pedro_step.sbatch cluster/analyze_pedro.sbatch scripts/pedro/prepare_variant.sh scripts/pedro/make_inputs.py; do [ -e "$f" ] || { echo "MISSING $f"; exit 1; }; done
for v in $(cat "$LIST"); do ls all_structs/snapshots/${v}_model*.pdb >/dev/null 2>&1 || { echo "MISSING snapshot for $v: git lfs/pull all_structs/snapshots"; exit 1; }; done
head -c 200 all_structs/snapshots/wildtype_model*.pdb | grep -q "^version https://git-lfs" && { echo "all_structs/snapshots files are Git LFS pointers: run git lfs pull"; exit 1; }
sb() { if [ "${DRY_RUN:-0}" = 1 ]; then echo "DRY RUN: sbatch $*" >&2; echo 0; else sbatch --parsable "$@"; fi; }
mkdir -p logs
echo "structures (array $ARR): $(tr '\n' ' ' < "$LIST")"
PREP=$(sb "${CP[@]}" --array="$ARR%$MAXPREP" cluster/prep_pedro.sbatch);                                                            echo "prep      job $PREP"
S1=$(STEP=1 sb "${GP[@]}" --array="$ARR%$MAXGPU" --job-name=s1 --dependency=aftercorr:"$PREP" cluster/run_pedro_step.sbatch);       echo "step 1    job $S1"
DEP2=aftercorr:"$PREP"; [ "${SERIAL:-0}" = 1 ] && DEP2=aftercorr:"$S1"
S2=$(STEP=2 sb "${GP[@]}" --array="$ARR%$MAXGPU" --job-name=s2 --dependency="$DEP2" cluster/run_pedro_step.sbatch);                  echo "step 2    job $S2 ${SERIAL:+(waits for step 1 when SERIAL=1)}"
# analysis: wildtype first (index of wildtype in the list), then the rest once the wildtype analysis has finished
WI=$(grep -n -x wildtype "$LIST" | cut -d: -f1)
if echo ",$ARR," | grep -q ",$WI,\|^,1-"; then
  AW=$(sb "${CP[@]}" --array="$WI" --dependency=afterany:"$S1":"$S2" cluster/analyze_pedro.sbatch);                                  echo "analysis  job $AW (wildtype)"
  REST=$(python3 - "$ARR" "$WI" "$N" <<'PY'
import sys
arr, wi, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); idx = set()
for p in arr.split(','):
    if '-' in p: a, b = map(int, p.split('-')); idx |= set(range(a, b + 1))
    else: idx.add(int(p))
print(','.join(str(i) for i in sorted(idx - {wi})))
PY
)
  [ -n "$REST" ] && { AR=$(sb "${CP[@]}" --array="$REST" --dependency=afterany:"$S1":"$S2":"$AW" cluster/analyze_pedro.sbatch);       echo "analysis  job $AR (mutants, after the wildtype analysis)"; }
else
  AR=$(sb "${CP[@]}" --array="$ARR" --dependency=afterany:"$S1":"$S2" cluster/analyze_pedro.sbatch);                                 echo "analysis  job $AR"
fi
[ "${DRY_RUN:-0}" = 1 ] || squeue -u "${USER:-$(whoami)}"
echo "logs: logs/pedro_*  results: runs/pedro/<structure>/classical/leg{1_R_I,2_I_P}_fep/replica$REPLICA and runs/pedro/<structure>/leg{1,2}_eval.json"
