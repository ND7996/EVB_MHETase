# Water-bond EVB smoke test

This Linux-first example checks whether the generic EVBOpenMM engine can represent a bond change. The reactant is two waters; the product is hydroxide plus hydronium. The mapped proton H2 transfers from O1 to O2, so O1-H2 breaks and O2-H2 forms.

This is a software smoke test, not a validated chemical model. Charges, harmonic terms, Morse parameters, soft-pair values, and adiabatic coupling are illustrative placeholders. Results must not be interpreted as a reaction barrier, reaction free energy, or chemical prediction.

The generic EVBSystem API is used here. The P3 scripts are tailored to MHETase structures and atom indices, so they cannot run unchanged on this six-atom example.

## Linux installation and connecting your existing EVBOpenMM folder

These instructions are for Ubuntu or WSL2. Your Windows folders are visible inside WSL at Linux paths:

- Windows D:\MHETase becomes /mnt/d/MHETase
- Windows D:\EVBOpenMM becomes /mnt/d/EVBOpenMM

The EVBOpenMM folder can stay where it is. The steps below tell Python to install and use the code from that folder. Do not clone another copy.

### 1. Open a Linux terminal and install small system tools

In Ubuntu or WSL, run:

    sudo apt update
    sudo apt install -y git curl ca-certificates nano

These install Git, the download tool needed for Micromamba, certificates, and the simple text editor used later. They do not install or run EVB.

If you are on native Linux, the two /mnt/d paths will not apply. In the commands below, replace them with the actual Linux locations of your MHETase and EVBOpenMM folders.

### 2. Install Micromamba if you do not already have Conda or Micromamba

If you already use Conda or Micromamba, skip this step. Otherwise, run these two commands:

    curl -Ls https://micro.mamba.pm/install.sh -o /tmp/install-micromamba.sh
    bash /tmp/install-micromamba.sh

Follow any message printed by the installer. Close and reopen the Linux terminal if it asks you to.

### 3. Tell Linux where both existing project folders are

Run these commands in the Linux terminal:

    export MHETASE_ROOT="/mnt/d/MHETase"
    export EVBOPENMM_SRC="/mnt/d/EVBOpenMM"

MHETASE_ROOT points to the project. EVBOPENMM_SRC points to the separate EVBOpenMM checkout. The water workflow reads this variable to find the EVBOpenMM source code.

Check that the paths point to the expected folders:

    ls "$MHETASE_ROOT/Water_Bond_EVB_Test"
    ls "$EVBOPENMM_SRC/src/evbopenmm"

The second command should list the EVBOpenMM Python package files. If it says the path does not exist, change EVBOPENMM_SRC to the correct Linux path to your copied EVBOpenMM folder.

### 4. Create and activate the Python environment

Go to the water-trial folder and create its environment:

    cd "$MHETASE_ROOT/Water_Bond_EVB_Test"
    micromamba create -f environment.yml
    micromamba activate water-evb-smoke

This installs Python 3.12, OpenMM 8.6.1, NumPy, SciPy, and pip. If you use Conda instead of Micromamba, use these two environment commands:

    conda env create -f environment.yml
    conda activate water-evb-smoke

If the environment already exists, skip the create command and activate it.

### 5. Install EVBOpenMM from your existing folder

Stay in the water-trial folder. Run:

    python -m pip install -e "$EVBOPENMM_SRC"

The -e option installs the package from that folder while leaving its source files there. It does not copy or move the EVBOpenMM folder. You do not need to change into the EVBOpenMM folder or clone it again.

Check the package imports:

    python -c "import openmm, evbopenmm; print('OpenMM', openmm.__version__, 'EVBOpenMM import OK')"

This is only an import check; it does not create a simulation or calculate energies.

### 6. Keep the paths active and return to the water folder

All workflow commands later in this README assume the terminal is in the water-trial folder. If you changed folders, return with:

    cd "$MHETASE_ROOT/Water_Bond_EVB_Test"

If you close the terminal, open a new Linux terminal and repeat the path and environment setup:

    export MHETASE_ROOT="/mnt/d/MHETase"
    export EVBOPENMM_SRC="/mnt/d/EVBOpenMM"
    micromamba activate water-evb-smoke
    cd "$MHETASE_ROOT/Water_Bond_EVB_Test"

For Conda, use conda activate water-evb-smoke instead of the Micromamba activation command.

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
