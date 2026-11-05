# Water-bond EVB test

This example uses EVBOpenMM to model a proton moving between two water molecules. The six atoms keep the same identities in both states: the O1–H2 bond breaks and the O2–H2 bond forms, producing hydroxide and hydronium.

The supplied parameters are illustrative. Use this example to check software installation and bond-change handling. Scientific calculations require validated force-field parameters and reference data for this reaction.

## Requirements

- Ubuntu or WSL2 with a Linux installation of Conda (Miniconda, Anaconda, or Miniforge).
- This repository and a separate EVBOpenMM source checkout.
- Python 3.12, OpenMM 8.6.1, NumPy, SciPy, and pip, installed by `environment.yml`.

A CPU is sufficient. You can use your existing EVBOpenMM folder.

## 1. Open Conda in your Linux terminal

Check that Conda is available:

```bash
conda --version
```

If you installed Miniconda in its default location but Conda is unavailable, load it with:

```bash
source "$HOME/miniconda3/etc/profile.d/conda.sh"
```

For Anaconda or Miniforge, replace `miniconda3` with your installation directory. If Conda is not installed, follow the official [Miniconda installation instructions](https://www.anaconda.com/docs/getting-started/miniconda/install#linux). In WSL2, install Conda inside Linux.

## 2. Set your folder paths

Use these Linux checkout paths throughout this guide:

- MHETase project: `/home/hp/nayanika/github/EVB_MHETase`
- EVBOpenMM source: `/home/hp/nayanika/github/EVBOpenMM`

```bash
export MHETASE_ROOT="/home/hp/nayanika/github/EVB_MHETase"
export EVBOPENMM_SRC="/home/hp/nayanika/github/EVBOpenMM"

cd "$MHETASE_ROOT/Water_Bond_EVB_Test"
ls environment.yml
ls "$EVBOPENMM_SRC/pyproject.toml"
ls "$EVBOPENMM_SRC/src/evbopenmm"
```

`MHETASE_ROOT` must contain `Water_Bond_EVB_Test`. For this example, `EVBOPENMM_SRC` must point to the EVBOpenMM checkout root containing `pyproject.toml` and `src/evbopenmm`. Do not append `/src` to the variable.

All remaining commands run from `Water_Bond_EVB_Test`.

## 3. Create and activate the environment

```bash
conda env create --name water-evb-smoke --file environment.yml
conda activate water-evb-smoke
```

Use the complete `conda env create` command, including the explicit environment name. The YAML uses conda-forge and `nodefaults` to avoid mixing in packages from the defaults channel.

If the environment already exists, update it instead:

```bash
conda env update --name water-evb-smoke --file environment.yml
conda activate water-evb-smoke
```

Check the selected Python:

```bash
python -c "import sys; print(sys.executable)"
```

The path should belong to `water-evb-smoke`.

## 4. Install EVBOpenMM

Install from your existing checkout:

```bash
python -m pip install -e "$EVBOPENMM_SRC"
python -m pip check
```

Check the imports and source location:

```bash
python - <<'PY'
import evbopenmm
import numpy
import openmm
import scipy

print("OpenMM:", openmm.__version__)
print("NumPy:", numpy.__version__)
print("SciPy:", scipy.__version__)
print("EVBOpenMM:", evbopenmm.__file__)
PY
```

The EVBOpenMM path should be inside your checkout. The working checks below were tested with EVBOpenMM commit `dedf301eb9b0021a4be200327cea53f5b7f034c6`, the baseline recorded in the project's Linux guide. Other revisions may have different APIs.

## 5. Run the installation checks

### Prepare and audit the two states

```bash
python scripts/water_evb_trial.py --mode prepare
```

This builds the state systems and audits their topology without running dynamics. It writes:

```text
outputs/prepare/
├── reactant_system.xml
├── product_system.xml
└── prepare_summary.json
```

The summary should report six atoms in each state, two reactive pairs, and topology audits for both states.

### Run a short mapping-FEP check

```bash
python scripts/water_evb_trial.py --mode fep-smoke
```

This runs three short mapping windows and writes `outputs/fep-smoke/raw_fep_smoke.csv`. The tested run produced nine sample rows with finite energies. This checks the sampling code; the short run does not provide converged thermodynamic results.

Both checks, fresh Conda environment creation, activation, and `pip check` passed on Linux x86-64 with the versions described above.

## Returning to the project

In a new Linux terminal, load Conda if necessary, then run:

```bash
export MHETASE_ROOT="/home/hp/nayanika/github/EVB_MHETase"
export EVBOPENMM_SRC="/home/hp/nayanika/github/EVBOpenMM"
conda activate water-evb-smoke
cd "$MHETASE_ROOT/Water_Bond_EVB_Test"
```

These are the same checkout paths used during setup. Environment creation and the editable installation only need repeating when you recreate or update the setup.

## Files

| Path | Purpose |
| --- | --- |
| `environment.yml` | Conda environment definition. |
| `inputs/reactant.pdb` | Two-water reactant structure and connectivity. |
| `inputs/product.pdb` | Hydroxide/hydronium product structure and connectivity. |
| `inputs/atom_mapping.json` | Atom correspondence and changed bonds. |
| `inputs/water_test_parameters.json` | Illustrative charges, bonded terms, reactive terms, and coupling. |
| `scripts/water_evb_trial.py` | Working preparation and short sampling checks. |
| `scripts/water_protocol.py` | Staged workflow; preparation and endpoint relaxation verified. |
| `configs/*.template.json` | Templates for relaxation, FEP, fitting, and production. |
| `outputs/` | Generated files and working configurations; ignored by Git. |

## Staged workflow

Preparation and endpoint relaxation have been verified with the Conda setup above. The runner now imports the parameter dictionary and builder using the names defined in `water_evb_trial.py`.

Original and relaxed endpoints now use the same atom-mapping helper. Replicated FEP also completed with the template settings using the saved relaxed structures and state systems: 11 windows, seeds 101 and 202, 1,000 equilibration steps and 10,000 production steps per window. Each replica produced 11,000 samples with finite energies and distances. This verifies execution, not sampling convergence. Fitting, profile analysis, and adiabatic production remain unvalidated.

### Endpoint relaxation

Copy the relaxation template into the output directory:

```bash
mkdir -p outputs/configs
cp configs/relax.template.json outputs/configs/relax.json
```

Open `outputs/configs/relax.json` in a text editor. Review the minimizer settings, then change `"status": "blocked_pending_input_review"` to `"status": "reviewed_ready"`. Leave the template unchanged. Run:

```bash
python scripts/water_protocol.py --mode relax --config outputs/configs/relax.json --run
```

This stage minimizes reactant and product independently and saves structures, system XML files, and `relaxation_summary.json` under `outputs/relax/`. Both endpoints completed minimization with finite, decreased potential energies during validation. The two-water model has no bulk solvent, so this is endpoint minimization.

### Replicated mapping FEP

```bash
cp configs/fep.template.json outputs/configs/fep.json
```

Review temperature, timestep, friction, lambda windows, sampling lengths, intervals, and seeds. The template proposes 11 windows and two seeds with pilot sampling lengths. Set `status` to `reviewed_ready` after review. Once relaxation outputs are available:

```bash
python scripts/water_protocol.py --mode fep --config outputs/configs/fep.json --run
```

This stage writes replica records and `fep_run_summary.json` under `outputs/fep/`. Check energy stability, window overlap, and agreement between replicas before fitting.

### Parameter fitting

```bash
cp configs/fit_targets.template.json outputs/configs/fit_targets.json
```

The template includes a user-selected activation target of **20 kcal/mol for software testing**. This is a synthetic target, not a QM/literature reference. The reaction free-energy target, `target_dg0_kcal_mol`, remains `null` and must be supplied before fitting. For scientific use, replace both targets with method-matched reference values for this exact water model and record their source and uncertainty. The MHETase barrier describes a different reaction.

If you already copied the template, edit `outputs/configs/fit_targets.json` and set `"target_dg_dagger_kcal_mol": 20.0`; pulling updates does not change ignored working configurations.

After reviewing the targets and setting `status` to `reviewed_ready`:

```bash
python scripts/water_protocol.py --mode fit --config outputs/configs/fit_targets.json --run
```

The intended output is `outputs/fit/fit_candidate.json` with status `candidate_unreviewed`. Without suitable reference targets, stop before fitting.

### Exploratory fitting when sampling checks fail

To attempt optimization for testing despite missing sampling coverage, add `--exploratory`:

```bash
python scripts/water_protocol.py --mode fit --config outputs/configs/fit_targets.json --run --exploratory
python scripts/water_protocol.py --mode profile --exploratory
xdg-open outputs/exploratory_profile/exploratory_profile.svg
```

This writes `outputs/fit/fit_exploratory.json` with status `exploratory_unvalidated` and plots the returned parameters separately under `outputs/exploratory_profile/`. It keeps sampling failures, optimizer warnings and target errors; it does not interpolate missing bins, invent undefined energies or mark the fit as accepted. Finite targets are still required. A completed attempt may fail to match the targets or leave the barrier undefined. Exploratory results can be inspected without changing their status, but are not accepted by the normal production workflow.

### Profile analysis

Review the fitted parameters, optimizer warnings, reference sources, and replica consistency. Change the fit file's status to `reviewed_candidate` only after review:

```bash
python scripts/water_protocol.py --mode profile --fit outputs/fit/fit_candidate.json
```

The intended outputs are profile tables and thermochemistry summaries under `outputs/profile/replica_*/`. A numerical fit alone does not establish sampling convergence or chemical accuracy.

### Optional adiabatic simulation

After reviewing the fit and sampling protocol:

```bash
cp configs/production.template.json outputs/configs/production.json
```

Review integration settings and simulation length, then set `status` to `reviewed_ready`:

```bash
python scripts/water_protocol.py --mode production --fit outputs/fit/fit_candidate.json --config outputs/configs/production.json --run
```

This stage is intended to write a trace and summary under `outputs/adiabatic_production/`. It requires relaxed endpoints and reviewed fit parameters.

## Troubleshooting

| Message or symptom | Action |
| --- | --- |
| `ArgumentError: ... -n/--name -p/--prefix is required` | Use `conda env create --name water-evb-smoke --file environment.yml`. |
| Warning about implicitly adding `defaults` | This is separate from the missing-name error. Use the supplied YAML with `conda-forge` and `nodefaults`. Older Conda versions may still warn while reading global settings. |
| Conda is unavailable or activation asks for initialization | Source your installation's `etc/profile.d/conda.sh`, then activate again. |
| Environment already exists | Use `conda env update --name water-evb-smoke --file environment.yml`. |
| `EnvironmentFileNotFound` | Change to `Water_Bond_EVB_Test` or pass the full YAML path. |
| `PackagesNotFoundError` or `LibMambaUnsatisfiableError` | Check `conda --version`, `conda info`, and `conda config --show channels channel_priority pinned_packages`. Keep the complete solver error for diagnosis. |
| `ModuleNotFoundError: evbopenmm` | Activate the environment and repeat `python -m pip install -e "$EVBOPENMM_SRC"`. |
| Error requesting `EVBOPENMM_SRC` | Set it to the checkout root and verify that `src/evbopenmm` exists there. |
| Import error for `PARAMS` or `_build_evb` | Update this repository with `git pull --ff-only` from the checkout root; the runner imports have been corrected. Preserve any local edits before updating. |
| Config must have `status=reviewed_ready` | Review the copied working config and update its status; leave the source template unchanged. |

## Record the software versions

After successful setup, save the resolved Conda packages and EVBOpenMM revision:

```bash
mkdir -p outputs
conda list --explicit > outputs/conda-linux-explicit.txt
git -C "$EVBOPENMM_SRC" rev-parse HEAD > outputs/evbopenmm-commit.txt
```

The package list is platform-specific. Keep the EVBOpenMM checkout and its recorded revision alongside it, since the editable source installation is separate from the Conda package list.
