#!/usr/bin/env bash
# Run one deacylation step end to end. Run it from the folder that contains this scripts/ directory (EVB_MHPet_run/).
#   Step 1 = leg 1 : R (acyl-enzyme, AEI) -> I (tetrahedral intermediate, TI2)   [Pinto TS3, rate-limiting]
#   Step 2 = leg 2 : I (TI2)              -> P (TPA product)                       [Pinto TS4]
# Usage: bash scripts/run_step.sh STEP STAGE [PLATFORM] [REPLICAS]
#   STEP      1 | 2
#   STAGE     setup   restore prepared structures if needed, check environment, build the step's scaffold
#             smoke   ~5 min plumbing test (tiny equilibration + 2 windows); output is NOT usable for fitting
#             equil   equilibrate REPLICAS independent starts (state R for step 1, state I for step 2)
#             sample  mapping-FEP, one run per replica (51 windows, 20 ps/window by default)
#             analyze sampling diagnostics (MBAR/BAR, overlap) over the replicas
#             fit     per-replica alpha/H12 fit to the Pinto enzyme targets (acknowledges that this is a target match, not a prediction)
#             plot    figures for this step: runs/classical/plots/legN.png (window overlap, mean gap, neighbour overlap and, if the fit exists, the fitted EVB profile)
#             all     setup, equil, sample
#   PLATFORM  CUDA (default) | OpenCL | CPU        REPLICAS  default 2 (env NREP). The normal fit needs >= 3: with fewer, the fit runs with --diagnostic (labelled, not production)
# Extra sampler arguments can be passed through SAMPLE_ARGS, e.g. SAMPLE_ARGS="--equil-steps 40000 --prod-steps 400000".
set -euo pipefail
cd "$(dirname "$0")/.."
STEP="${1:?step 1 or 2}"; STAGE="${2:?stage}"; PLAT="${3:-CUDA}"; NREP="${4:-${NREP:-2}}"
case "$STEP" in
  1) STATE=R; LEGDIR=leg1_R_I_fep; EQ0=10;  FEP0=100;;
  2) STATE=I; LEGDIR=leg2_I_P_fep; EQ0=20;  FEP0=200;;
  *) echo "STEP must be 1 or 2" >&2; exit 2;;
esac
RUN=runs/classical
reps() { seq 1 "$NREP"; }
setup() {
  python scripts/check_environment.py --platform "$PLAT"
  [ -d "$RUN/solvated" ] || python scripts/restore_prepared_structures.py
  python scripts/build_two_leg_scaffolds.py --leg "$STEP" || echo "(scaffold exists already; it is preserved)"
}
case "$STAGE" in
  setup) setup;;
  smoke)
    [ -d "$RUN/solvated" ] || python scripts/restore_prepared_structures.py
    python scripts/equilibrate_state.py --state "$STATE" --seed "$((EQ0+1))" --platform "$PLAT" --smoke --out "$RUN/eq/${STATE}_smoke_step$STEP"
    python scripts/run_leg_mapping_fep.py --leg "$STEP" --platform "$PLAT" --smoke --lambda-points 2 --equil-steps 10 --prod-steps 20 --sample-interval 2 --out "$RUN/smoke_leg$STEP";;
  equil)
    for r in $(reps); do python scripts/equilibrate_state.py --state "$STATE" --seed "$((EQ0+r))" --platform "$PLAT" --out "$RUN/eq/${STATE}_rep${r}"; done;;
  sample)
    for r in $(reps); do
      # shellcheck disable=SC2086
      python scripts/run_leg_mapping_fep.py --leg "$STEP" --replica "$r" --seed "$((FEP0+r))" --platform "$PLAT" --start-geometry "$RUN/eq/${STATE}_rep${r}/equilibrated.cif" --equilibrated-start ${SAMPLE_ARGS:-}
    done;;
  analyze)
    dirs=(); for r in $(reps); do dirs+=("$RUN/$LEGDIR/replica$r"); done
    python scripts/analyze_mapping_sampling.py "${dirs[@]}" --out "$RUN/leg${STEP}_sampling_diagnostics.json";;
  fit)
    dirs=(); for r in $(reps); do dirs+=("$RUN/$LEGDIR/replica$r"); done
    diag=(); if [ "$NREP" -lt 3 ]; then diag=(--diagnostic); echo "NOTE: $NREP replicas -> fit runs in --diagnostic mode (relaxes the replica-count, coverage and duration gates; result is labelled diagnostic, not production)."; fi
    python scripts/fit_leg_alpha_h12.py --leg "$STEP" --acknowledge-enzyme-target-fit "${diag[@]}" "${dirs[@]}";;
  plot)
    dirs=(); for r in $(reps); do dirs+=("$RUN/$LEGDIR/replica$r"); done
    fitargs=(); [ -f "$RUN/leg${STEP}_fit.json" ] && fitargs=(--fit "$RUN/leg${STEP}_fit.json")
    python scripts/plot_results.py leg --leg "$STEP" "${dirs[@]}" "${fitargs[@]}" --out "$RUN/plots/leg$STEP";;
  all) setup; "$0" "$STEP" equil "$PLAT" "$NREP"; "$0" "$STEP" sample "$PLAT" "$NREP";;
  *) echo "unknown stage: $STAGE" >&2; exit 2;;
esac
