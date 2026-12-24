#!/bin/bash
# ONE step of ONE structure in the SPHERICAL DROPLET (SCAAS) setup. Array index = line of cluster/pedro_variants.txt (1 = wildtype, ...).
#   STEP=1 VIDX=1 sbatch cluster/run_droplet_step.sbatch  (one job per structure and step; cluster/submit_droplet_all.sh submits them all; --array=N also still works)
#   STEP=1 sbatch --array=1 cluster/run_droplet_step.sbatch      (R -> I; water restraints C1-Ow <= 4.0 A and Hw2-NE2 <= 2.5 A, as in the periodic runs)
#   STEP=2 sbatch --array=1 cluster/run_droplet_step.sbatch      (I -> P; no restraints)
# Radius RAD (A, default 25) around C1. Needs the periodic equilibrated frame of the first state (runs/pedro/<V>/classical/eq/{R,I}_rep1/equilibrated.cif) to carve from.
# Stages: carve droplet (skipped if present) -> droplet equilibration (heat 5 x 20 ps, hold 400 ps, 0.5 fs) -> [step 1: reacting-water check] -> sampling
#   (51 windows x (2500 equilibration + 40000 production) steps of 0.5 fs, 303.15 K), the same protocol as the periodic runs.
# Output (own folder, apart from the periodic runs): runs/spherical/<V>/droplet<RAD>_leg<STEP>/{eq/<S>_rep<N>, leg<STEP>_*_fep/replica<N>}     Log: logs/pedro_<jobname>_<jobid>.out
# The periodic inputs under runs/pedro/<V>/ are only READ.
# Seeds: equilibration EQ0+REPLICA (EQ0 default 10), sampling FEP0+REPLICA (FEP0 default 100); override from the environment for a new seed.
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=96:00:00
#SBATCH --output=logs/pedro_%x_%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source cluster/conda_init.sh; set +u; conda activate "${CONDA_ENV:-mhpet-two-step}"; set -u
STEP="${STEP:?set STEP=1 or STEP=2}"; IDX="${VIDX:-${SLURM_ARRAY_TASK_ID:?set VIDX=<line of pedro_variants.txt> or submit with --array}}"; R="${REPLICA:-1}"; PLAT="${PLAT:-OpenCL}"; RAD="${RAD:-25}"
V=$(sed -n "${IDX}p" cluster/pedro_variants.txt); [ -n "$V" ] || { echo "no variant at line $IDX of cluster/pedro_variants.txt"; exit 2; }
RUN="runs/pedro/$V/classical"
case "$STEP" in 1) STATE=R; LEGDIR=leg1_R_I_fep;; 2) STATE=I; LEGDIR=leg2_I_P_fep;; *) echo "STEP must be 1 or 2"; exit 2;; esac
export MHPET_INPUT_DIR="$PWD/runs/pedro/$V/inputs" MHPET_DOCS_MAP="$PWD/runs/pedro/$V/inputs/candidate_R_path_P_map.json.gz" MHPET_RUN_DIR="$PWD/$RUN"
[ "$PLAT" = CPU ] && export OPENMM_CPU_THREADS="${SLURM_CPUS_PER_TASK:-4}"
EQ0="${EQ0:-10}"; FEP0="${FEP0:-100}"; DT=0.5; HEAT="${HEAT:-40000}"; HOLD="${HOLD:-800000}"; WINDOWS=51; EQUIL=2500; PROD=40000
SPH="runs/spherical${TAG:-}/$V"   # TAG=_neut for the neutralised-periphery test (with DROPLET_NEUTRALIZE=1)
[ "${DROPLET_NEUTRALIZE:-0}" = 1 ] && export MHPET_DROPLET_NEUTRALIZE=1; DROP="$SPH/droplet${RAD}_leg${STEP}"; EQ="$DROP/eq/${STATE}_rep${R}"; OUT="$DROP/$LEGDIR/replica${R}"
FRAME="$RUN/eq/${STATE}_rep1/equilibrated.cif"; [ -f "$FRAME" ] || FRAME="$RUN/eq/${STATE}_rep1_seed11_far/equilibrated.cif"   # fallback: the earlier periodic equilibration (S416A, W397A)
echo "host $(hostname)  structure $V  STEP $STEP  droplet radius ${RAD} A  replica $R  platform $PLAT  $(date)"; nvidia-smi -L || true
echo "dt $DT fs; heating 5 x $HEAT steps, hold $HOLD steps; $WINDOWS windows x $PROD steps = $(python -c "print($WINDOWS*$PROD*$DT/1000)") ps production"
# 0) carve the droplet from the periodic equilibrated frame
if [ ! -f "$DROP/droplet.json" ]; then
  [ -f "$FRAME" ] || { echo "ERROR: $FRAME not found (needs the periodic equilibration of this structure to carve from)"; exit 3; }
  mkdir -p "$SPH"; python scripts/droplet/carve_droplet.py --run-dir "$RUN" --leg "$STEP" --radius "$RAD" --frame "$FRAME" --out "$DROP"
fi
# 1) droplet equilibration (an unfinished folder is renamed, never deleted)
if [ ! -f "$EQ/equilibrated.cif" ]; then
  [ -d "$EQ" ] && mv "$EQ" "${EQ}_unfinished_$(date +%m%d_%H%M%S)"
  python scripts/droplet/equilibrate_droplet.py --leg "$STEP" --run-dir "$DROP" --seed "$((EQ0+R))" --platform "$PLAT" --timestep-fs "$DT" --heat-steps "$HEAT" --hold-steps "$HOLD" --out "$EQ"
fi
# step 1: reacting water within 4 A of C1 and Hw2 within 3 A of NE2 (exit status 1 stops the job)
if [ "$STEP" = 1 ]; then python scripts/check_reactive_water.py "$EQ/equilibrated.cif" --max-hw2-ne2 3.0; fi
# 2) sampling (skipped if records exist; an unfinished folder is renamed)
if [ -f "$OUT/records.pkl" ]; then echo "records already present in $OUT; nothing to do"; exit 0; fi
[ -d "$OUT" ] && mv "$OUT" "${OUT}_unfinished_$(date +%m%d_%H%M%S)"
python scripts/droplet/run_droplet_fep.py --leg "$STEP" --run-dir "$DROP" --replica "$R" --seed "$((FEP0+R))" --platform "$PLAT" --start-geometry "$EQ/equilibrated.cif" --lambda-points "$WINDOWS" --equil-steps "$EQUIL" --prod-steps "$PROD" --timestep-fs "$DT"
echo "done $(date)"
