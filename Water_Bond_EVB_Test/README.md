# Water-bond EVB smoke test

This Linux-first example checks whether the generic EVBOpenMM engine can represent a bond change. The reactant is two waters; the product is hydroxide plus hydronium. The mapped proton H2 transfers from O1 to O2, so O1-H2 breaks and O2-H2 forms.

This is a software smoke test, not a validated chemical model. Charges, harmonic terms, Morse parameters, soft-pair values, and adiabatic coupling are illustrative placeholders. Results must not be interpreted as a reaction barrier, reaction free energy, or chemical prediction.

The generic EVBSystem API is used here. The P3 scripts are tailored to MHETase structures and atom indices, so they cannot run unchanged on this six-atom example.

## Linux installation

These instructions target Ubuntu/Debian Linux, including WSL2. A CPU is sufficient; a GPU and CUDA are optional.

### 1. Install system tools

Open a Linux terminal. On Ubuntu/Debian, install Git and basic download tools:

```bash
sudo apt update
sudo apt install -y git curl ca-certificates
```

For WSL2 with the project on the Windows D: drive, Linux usually sees it at `/mnt/d/MHETase`. On native Linux, set `MHETASE_ROOT` to the directory where the project folder is available.

### 2. Install Micromamba

Install Micromamba using its Linux installer:

```bash
"$SHELL" <(curl -L micro.mamba.pm/install.sh)
```

Follow the installer's shell initialization instructions and reopen the terminal if requested. If you already have Linux Conda, you can use it instead; both command sets are shown below.

### 3. Create the project environment

```bash
export MHETASE_ROOT="/mnt/d/MHETase"  # edit to your actual Linux path
cd "$MHETASE_ROOT/Water_Bond_EVB_Test"
micromamba create -f environment.yml
micromamba activate water-evb-smoke
```

With Conda, replace the last two environment commands with:

```bash
conda env create -f environment.yml
conda activate water-evb-smoke
```

This installs Python 3.12, OpenMM 8.6.1, NumPy, SciPy, and pip from conda-forge.

### 4. Download and install EVBOpenMM

Install the engine in the active environment at the revision used when preparing these inputs:

```bash
mkdir -p "$HOME/src"
git clone https://github.com/Martin-Floor/EVBOpenMM.git "$HOME/src/EVBOpenMM"
cd "$HOME/src/EVBOpenMM"
git checkout dedf301eb9b0021a4be200327cea53f5b7f034c6
python -m pip install -e .
export EVBOPENMM_SRC="$HOME/src/EVBOpenMM"
```

If this checkout already exists, do not clone over it. Inspect its current state, check out the revision above if appropriate, install with `python -m pip install -e "$HOME/src/EVBOpenMM"`, and set `EVBOPENMM_SRC` to its actual source path.

### 5. Return to the trial folder and verify imports

The remaining commands use paths relative to the trial folder:

```bash
cd "$MHETASE_ROOT/Water_Bond_EVB_Test"
python -c "import openmm, evbopenmm; print('OpenMM', openmm.__version__, 'EVBOpenMM import OK')"
```

The one-line check imports packages only; it does not create an OpenMM simulation. In a new terminal, reactivate the environment and re-export both paths:

```bash
export MHETASE_ROOT="/mnt/d/MHETase"  # use your actual Linux path
export EVBOPENMM_SRC="$HOME/src/EVBOpenMM"
micromamba activate water-evb-smoke
cd "$MHETASE_ROOT/Water_Bond_EVB_Test"
```

## Inputs

- inputs/reactant.pdb and inputs/product.pdb: the six-atom water-transfer endpoints; PDB CONECT records encode each state's bond graph.
- inputs/atom_mapping.json: atom correspondence and O1-H2 broken / O2-H2 formed assignment.
- inputs/water_test_parameters.json: state force-field and reactive terms. All values are illustrative placeholders.
- configs/*.template.json: blocked templates for relaxation, replicated mapping FEP, target-based parameter fitting, and optional adiabatic production.
- scripts/water_evb_trial.py: tiny API smoke test only.
- scripts/water_protocol.py: staged workflow described below.
- environment.yml: Linux Python/OpenMM dependencies.

The separate water_protocol.py modes follow the Ptase workflow stages using EVBOpenMM APIs. They are not GPX genrelax/genfeps files. No preparation, relaxation, minimization, energy evaluation, FEP, fit, or production command has been run in preparing this folder.

## Staged protocol

Run commands from $MHETASE_ROOT/Water_Bond_EVB_Test after completing Linux installation above. Outputs and working configs go under outputs/, which is Git-ignored.

### 1. Prepare and audit (static; no dynamics)

    python scripts/water_protocol.py --mode prepare

This assembles the state-specific OpenMM Systems and EVB force scaffold, checks bonded topology and exclusions, and confirms the two changed O-H pairs. Expected outputs:

- outputs/prepare/reactant_system.xml
- outputs/prepare/product_system.xml
- outputs/prepare/prepare_summary.json

Check that both states have six atoms and the audit reports two reactive pairs before continuing.

### 2. Relax reactant and product independently

Copy the template to a working config and review the minimizer limit/status:

    mkdir -p outputs/configs
    cp configs/relax.template.json outputs/configs/relax.json
    nano outputs/configs/relax.json

Change status to reviewed_ready only after reviewing the setup. Then run:

    python scripts/water_protocol.py --mode relax --config outputs/configs/relax.json --run

This performs separate pure-state energy minimizations for reactant and product and writes relaxed PDBs, state System XMLs, and outputs/relax/relaxation_summary.json. This minimal two-water model has no bulk solvent, so this stage is energy minimization rather than the staged restrained solvent equilibration used for the enzyme endpoints.

### 3. Optional quick FEP API smoke check

This short mode is only an early code-path check; it does not use the relaxed endpoints or produce enough sampling for thermodynamics:

    python scripts/water_evb_trial.py --mode fep-smoke

Its output is outputs/fep-smoke/raw_fep_smoke.csv. Do not use it for fitting or conclusions.

### 4. Production-style replicated mapping-FEP sampling

The longer, multi-window stage corresponds to the Ptase mapping-FEP runner. Copy and review its config:

    cp configs/fep.template.json outputs/configs/fep.json
    nano outputs/configs/fep.json

The template proposes 11 lambda windows, two independent seeds, and pilot step counts. These are editable trial settings, not validated or converged values. Review temperature, timestep, friction, window count, equilibration/production lengths, sampling interval, and seeds; then set status to reviewed_ready. Run:

    python scripts/water_protocol.py --mode fep --config outputs/configs/fep.json --run

This requires the reviewed relaxation outputs. It writes one raw record JSON per replica under outputs/fep/, plus fep_run_summary.json. Each sample stores the two diabatic energies, mapping lambda, and O1-H2 distance. Review stability, window overlap, and agreement between replicas before fitting. A completed run with the illustrative model is still only a software trial.

### 5. Fit EVB parameters from reference targets

The repository does not provide barrier or reaction-free-energy targets for this water-transfer model. Do not use the MHETase paper's 18.22 kcal/mol barrier or MHETase reaction free energy here: they refer to a different reaction and model.

Copy the template, supply method-matched reference values for this exact water model, review their source and uncertainty, and set status to reviewed_ready:

    cp configs/fit_targets.template.json outputs/configs/fit_targets.json
    nano outputs/configs/fit_targets.json
    python scripts/water_protocol.py --mode fit --config outputs/configs/fit_targets.json --run

The fit uses the replicated raw FEP records to optimize the two-state coupling and product-state offset against the supplied activation and reaction free-energy targets. It writes outputs/fit/fit_candidate.json with status candidate_unreviewed. If no suitable reference targets are available, stop here: a scientific fit cannot be produced from the current files.

### 6. Review the fit and analyze the profiles

Inspect optimizer status/warnings, target provenance, replica consistency, and profile quality. Only after that review, change the fit file status from candidate_unreviewed to reviewed_candidate. Then analyze each saved replica with the candidate parameters:

    nano outputs/fit/fit_candidate.json
    python scripts/water_protocol.py --mode profile --fit outputs/fit/fit_candidate.json

Profile tables and thermochemistry summaries are written under outputs/profile/replica_*/. Check basin coverage, sampling and replica agreement; a numerical fit alone is not validation.

### 7. Optional adiabatic production follow-up

For the Ptase protocol, mapping-FEP sampling plus fit/profile review is the core production/analysis path. EVBOpenMM also supports direct adiabatic MD as a separate follow-up. Only proceed after the fit and protocol are reviewed:

    cp configs/production.template.json outputs/configs/production.json
    nano outputs/configs/production.json

Set its status to reviewed_ready, choose and justify production length and integration settings, then run:

    python scripts/water_protocol.py --mode production --fit outputs/fit/fit_candidate.json --config outputs/configs/production.json --run

It uses the reviewed candidate coupling/offset and the relaxed endpoint setup, and writes an adiabatic trace/summary under outputs/adiabatic_production/. This is optional and is not a replacement for replicated mapping-FEP convergence checks.

## Scope and interpretation

This folder now contains the staged code/config path: prepare/audit → independent endpoint relaxation → replicated mapping FEP → target-based fit → profile analysis → optional adiabatic follow-up. Calculation stages require an explicit --run and a config status changed from its blocked template value. The quick smoke script is intentionally separate.

All supplied reactive/force-field values remain toy inputs. The folder does not include method-matched QM reference scans/targets for this water reaction. A successful run can show that the generic EVBOpenMM stages are callable on the small mapped system; it cannot validate the chemistry, produce a publication-quality EVB model, or prove the MHETase P3 wrappers work on water. Replace and validate the model parameters and references before interpreting results.
