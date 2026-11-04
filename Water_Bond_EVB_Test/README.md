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

- `inputs/reactant.pdb`, `inputs/product.pdb`: same six atoms and ordering: O1, H1, H2, O2, H3, H4. CONECT records encode the state-specific bonds.
- `inputs/atom_mapping.json`: atom correspondence and the intended O1-H2 break / O2-H2 formation.
- `inputs/water_test_parameters.json`: state charges, bond and angle terms, Lennard-Jones values, Morse values, soft-pair values, and optional adiabatic mixing values. All are marked as smoke-test placeholders.
- `scripts/water_evb_trial.py`: explicit modes for preparation, mapping-FEP sampling, and adiabatic sampling.
- `environment.yml`: Python/OpenMM dependencies.

No preparation script, OpenMM Context, energy evaluation, minimization, FEP sampling, or MD was run while assembling this folder.

## Run the protocol

Use these stages in order. Each command rebuilds the small model from the included inputs; you do not have to run a previous mode for the next mode to start.

### 1. Prepare and audit the model (no dynamics)

```bash
python scripts/water_evb_trial.py --mode prepare
```

The script builds state-specific OpenMM systems and the EVB force scaffold, checks the topology and exclusions, and confirms that EVBOpenMM detects two reactive pairs. It does not create a dynamics Context or run minimization. Expected outputs:

- `outputs/prepare/reactant_system.xml`
- `outputs/prepare/product_system.xml`
- `outputs/prepare/prepare_summary.json`

Check the summary for six atoms in each state and two reactive pairs. Stop if this audit fails.

### 2. Optional mapping-FEP API smoke test

After reviewing the preparation summary, run:

```bash
python scripts/water_evb_trial.py --mode fep-smoke
```

This makes three mapping windows (lambda 1.0, 0.5, 0.0), with 10 equilibration steps and 30 production steps per window, and writes `outputs/fep-smoke/raw_fep_smoke.csv`. It checks that the sampler creates windows and records energies. This tiny sample is not converged FEP and is not a reaction free energy.

### 3. Optional adiabatic MD API smoke test

Only run this if you intend to start a short MD test. It requires an explicit flag because the coupling inputs are placeholders:

```bash
python scripts/water_evb_trial.py --mode adiabatic-smoke --confirm-test-only-parameters
```

The script performs a short minimization, then 10 equilibration and 50 production steps, and writes the trace and summary under `outputs/adiabatic-smoke/`. Do not interpret these outputs chemically.

## What counts as success

Preparation should report six atoms per state and two reactive pairs. The optional FEP mode should record samples in all three windows. The optional adiabatic mode should produce its trace and summary.

A successful run confirms only that these generic EVBOpenMM/OpenMM code paths can build and sample this illustrative model. It does not validate proton-transfer physics, convergence, production EVB parameters, the MHETase/P3 model, or the P3-specific scripts. Replace the placeholders and validate against suitable QM references before attempting scientific interpretation. Generated `outputs/` are ignored by Git.
