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

Run these commands from `Water_Bond_EVB_Test` with `water-evb-smoke` activated and `EVBOPENMM_SRC` set as above. Use the same `outputs/` directory throughout.

**If endpoint relaxation already completed, restart at Replicated mapping FEP with the updated settings below.** Keep a backup of results you want to retain before rerunning a stage into the same directory.

### Endpoint relaxation

```bash
mkdir -p outputs/configs
cp configs/relax.template.json outputs/configs/relax.json
```

Review `outputs/configs/relax.json` and change its `status` to `reviewed_ready`. Then run:

```bash
python scripts/water_protocol.py --mode relax --config outputs/configs/relax.json --run
```

This minimizes both endpoints and writes relaxed PDBs, system XML files, and `relaxation_summary.json` under `outputs/relax/`.

### Replicated mapping FEP

**If you already completed FEP**, use the updated `outputs/configs/fep.json` from GitHub directly. Do not copy the fresh-run template over it. The working config now reuses your completed records and adds sampling only at four windows identified by the diagnostics:

```json
"equilibration_steps": 2000,
"production_steps": 50000,
"sample_interval": 10,
"refine_lambdas": [1.0, 0.48, 0.465, 0.445],
"bridge_steps": 1000,
"max_runtime_seconds": 10800,
"plot_preview": true
```

Run the same command:

```bash
python scripts/water_protocol.py --mode fep --config outputs/configs/fep.json --run
```

With `refine_lambdas` present, this adds 50,000 production steps at each selected window per replica. It preserves all existing samples and appends the new samples instead of repeating or discarding the entire 66-window run. Skipped windows are traversed briefly for preparation using `bridge_steps`, without collecting replacement data. The estimated new MD work is 244,000 steps per replica, about one-third of repeating your 1,000/10,000-step full run. Actual runtime varies. Both replicas must finish before the refined records replace the originals, and original files are backed up under `outputs/fep/refinement_*/original_records/`.

The refinement simulation budget is **three hours maximum** (`max_runtime_seconds: 10800`), shared across both replicas. Budget checks run between small batches of at most 100 MD steps. It finishes earlier if the requested windows complete. Saving and plotting happen afterward and add processing time. At the limit, completed windows are saved and unchanged original windows are retained; an unfinished window's new samples are discarded. The script then generates an unfitted preview even if sampling is not fit-ready.

These are targeted trial settings; they do not guarantee fit-ready coverage. New segments use new recorded random seeds. Repeating refinement adds another independent sampling segment. The raw JSON's `run_settings` still describes the original run; added segment settings are recorded under `refinements`.

You can edit `production_steps` to change how much sampling is added at the selected windows. For refinement, keep it divisible by twice `sample_interval` (20 with the current settings). Keep temperature, timestep, and friction the same as the original run. Changing a file does not affect a process already running.

**For a fresh run without existing records**, copy the normal template instead:

```bash
mkdir -p outputs/configs
cp configs/fep.template.json outputs/configs/fep.json
```

Review the config and set `status` to `reviewed_ready`, then use the same FEP command above. The template has no `refine_lambdas`, so it runs all scheduled windows. Its short defaults are software checks, not a converged fitting protocol.

### Plot now, without fitting

You can view the existing sampling immediately, even when diagnostics fail:

```bash
python scripts/water_protocol.py --mode preview
xdg-open outputs/preview/unfitted_profile.svg
```

This uses fixed illustrative coupling/offset values and labels the plot **UNFITTED diagnostic preview**. It does not require a fitted candidate or bypass fitting checks. Missing bins remain gaps; if no bins are resolved, the image explains that no curve can be estimated. Refinement also writes this preview automatically when `plot_preview` is `true`.

### Check sampling before fitting

Create the fitting config if you do not already have it:

```bash
cp configs/fit_targets.template.json outputs/configs/fit_targets.json
```

Then run:

```bash
python scripts/water_protocol.py --mode diagnose --config outputs/configs/fit_targets.json
```

Read `outputs/diagnostics/sampling.json`. Continue only when `ready_for_fit` is `true` for both replicas. If missing bins or large forward/reverse differences remain, longer runs alone may be insufficient and enhanced sampling will be needed. Do not interpolate across missing bins or lower the sample threshold to force the fit.

### Parameter fitting

Edit the existing `outputs/configs/fit_targets.json`. For the software test, use:

```json
"status": "reviewed_ready",
"target_dg_dagger_kcal_mol": 20.0,
"target_dg0_kcal_mol": 0.0
```

These are synthetic targets. The previous 20/60 combination is incompatible with a single-barrier profile. Scientific fitting requires reference values for this exact model. Keep `n_gap_bins` at 40 and `min_points_per_bin` at 20.

After sampling diagnostics pass, run:

```bash
python scripts/water_protocol.py --mode fit --config outputs/configs/fit_targets.json --run
```

A usable result is saved as `candidate_unreviewed` in `outputs/fit/fit_candidate.json`. A failed result is marked `fit_failed`. The fitted barrier and reaction free energy must be finite and match the targets within the configured tolerance; optimizer success alone is insufficient.

### Profile analysis

Review the fit, warnings, target residuals, and replica consistency. Change a usable candidate's status to `reviewed_candidate`. Do not approve a failed fit or one containing `null` fitted energies.

```bash
python scripts/water_protocol.py --mode profile --fit outputs/fit/fit_candidate.json
```

Profile tables and thermochemistry summaries are written under `outputs/profile/replica_*/`.

### View the profile

```bash
python scripts/plot_water_profile.py --profile-dir outputs/profile
xdg-open outputs/profile/evb_profile.svg
```

The SVG plot needs no Matplotlib or `six`. It preserves missing bins and shifts each replica to its own minimum. Read the thermochemistry summaries for barriers measured from the reactant minimum.

### Optional adiabatic simulation

```bash
cp configs/production.template.json outputs/configs/production.json
```

Review integration settings and simulation length, then change `status` to `reviewed_ready`:

```bash
python scripts/water_protocol.py --mode production --fit outputs/fit/fit_candidate.json --config outputs/configs/production.json --run
```

This requires relaxed endpoints and a usable, reviewed fit. Outputs go under `outputs/adiabatic_production/`.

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
| Import error for `PARAMS`, `_build_evb`, or `_atom_mapping` | Update the repository with `git pull --ff-only`; these imports have been fixed. |
| Config must have `status=reviewed_ready` | Review the copied working config and update its status; leave the source template unchanged. |

## Record the software versions

After successful setup, save the resolved Conda packages and EVBOpenMM revision:

```bash
mkdir -p outputs
conda list --explicit > outputs/conda-linux-explicit.txt
git -C "$EVBOPENMM_SRC" rev-parse HEAD > outputs/evbopenmm-commit.txt
```

The package list is platform-specific. Keep the EVBOpenMM checkout and its recorded revision alongside it, since the editable source installation is separate from the Conda package list.
