# Two-water EVB software trial

This folder is a small **software trial** for the EVBOpenMM reaction-state mapping and FEP workflow. It is not a validated physical model and it does not reproduce the Guthrie proton-switch reaction or the MHETase reaction.

## What this trial represents

The six mapped atoms describe water autoionization:

```text
Reactant: H2O(O1; H1,H2) + H2O(O2; H3,H4)
Product:  OH−(O1; H1) + H3O+(O2; H2,H3,H4)
Bond broken: O1–H2       Bond formed: O2–H2
```

The transfer moves a proton from one water oxygen to another and creates hydroxide and hydronium. It is therefore not a neutral-water proton relay. Product charges are set to sum to zero in the trial input, matching the neutral reactant total. All other force-field, reactive-bond, and coupling values remain illustrative software-test values. Charge balance makes the input internally consistent at the net-charge level; it does **not** make it a validated water potential. Do not interpret its fitted barrier or reaction free energy as a physical result.

## Files supplied

- `inputs/reactant.pdb`, `inputs/product.pdb`: endpoint geometries and connectivity, with identical atom names/order.
- `inputs/atom_mapping.json`: correspondence and the one broken/one formed bond.
- `inputs/water_test_parameters.json`: toy state parameters, including charge-balanced endpoint totals.
- `configs/trial_relax.json`: runnable endpoint-minimization settings.
- `configs/trial_fep.json`: runnable two-replica mapping-FEP trial settings.
- `configs/trial_diagnostics.json`: profile-coverage and hysteresis checks.
- `scripts/water_evb_trial.py`, `scripts/water_protocol.py`: EVBOpenMM trial and staged workflow drivers.
- `environment.yml`: Linux Conda environment.

The trial ends at FEP diagnostics. Fitting an EVB profile requires an appropriate reference barrier and reaction free energy for the **same model, species, and conditions**, plus adequate sampling. The current two-water inputs have no validated matching reference set, so there is no physical fit-target file and no justified “correct profile” to generate yet. The Guthrie ~1 and ~5 kcal/mol values describe selected intrinsic/apparent activation barriers in specified contexts; they are not reaction free energies or universal targets. They cannot be inserted as this cluster's targets without matching the reaction and conditions.

## Linux setup

Install Conda in Linux (or inside WSL2), then open a Linux terminal. Replace the example checkout paths below. `EVBOPENMM_SRC` must point to the separate EVBOpenMM checkout root, not its `src` subfolder.

```bash
export MHETASE_ROOT="/path/to/EVB_MHETase"
export EVBOPENMM_SRC="/path/to/EVBOpenMM"
cd "$MHETASE_ROOT/Water_Bond_EVB_Test"
conda env create --name water-evb-trial --file environment.yml
conda activate water-evb-trial
python -m pip install -e "$EVBOPENMM_SRC"
python -m pip check
```

If the environment already exists, use `conda env update --name water-evb-trial --file environment.yml` and then activate it. The environment file installs Python, OpenMM, NumPy, SciPy, and pip; the editable pip command installs the separate EVBOpenMM source checkout.

Confirm that imports resolve to the intended environment and source checkout:

```bash
python -c 'import openmm, evbopenmm; print("OpenMM", openmm.__version__); print("EVBOpenMM", evbopenmm.__file__)'
```

## Run the trial in order

All outputs below go to a new `outputs/water_trial/` directory so the earlier diagnostic records are left untouched. These commands are provided for you to run; they have not been run as part of preparing this folder.

### 1. Build and audit both endpoint systems

```bash
python scripts/water_protocol.py --mode prepare --output-dir outputs/water_trial
```

Check `outputs/water_trial/prepare/prepare_summary.json`. Confirm both states have six atoms, both are listed as audited, and the reactive pairs correspond to O1–H2 breaking and O2–H2 forming.

### 2. Minimize reactant and product separately

```bash
python scripts/water_protocol.py --mode relax --output-dir outputs/water_trial --config configs/trial_relax.json --run
```

Inspect `outputs/water_trial/relax/relaxation_summary.json`, both relaxed PDBs, and the serialized state systems. Stop if either endpoint fails, has non-finite energy, or the atom mapping/connectivity is unexpected.

### 3. Sample the mapping-FEP windows

```bash
python scripts/water_protocol.py --mode fep --output-dir outputs/water_trial --config configs/trial_fep.json --run
```

This creates two raw replica files under `outputs/water_trial/fep/`. The included settings are a pilot execution setup, not established convergence settings. A completed run only shows that the calculation path executes; it does not establish adequate overlap or thermodynamic convergence.

### 4. Check sampling coverage

```bash
python scripts/water_protocol.py --mode diagnose --output-dir outputs/water_trial --config configs/trial_diagnostics.json
```

Read `outputs/water_trial/diagnostics/sampling.json`. It must report no unresolved internal energy-gap bins and acceptable forward/reverse agreement before a fit is attempted. If it fails, increase sampling and/or improve window placement, then rerun FEP and diagnose again. More lambda windows alone may not solve poor sampling in the transition region.

## After the trial

Do not use a convenient barrier number to force a profile. First define whether the intended scientific system is an isolated cluster, bulk aqueous autoionization, or a specified solute-to-solute proton switch. Then obtain a reference barrier **and** reaction free energy for that same system and conditions, parameterize the states with a validated model, and demonstrate sampling convergence. Only then create a reviewed fit-target configuration and proceed to fitting/profile analysis. The separate `fit_targets.template.json` is synthetic software-test material, not a valid physical target for this two-water calculation.

The trial is deliberately not a production run. It does not include an accepted EVB fit, a physical profile, or a chemistry claim.
