# Previous water model — no Voth compiler

This preserves the seven-atom symmetric H₃O⁺ + H₂O exchange software test from commit `eb04176`, before the Voth implementation. It uses illustrative EVBOpenMM parameters and constant coupling. It needs OpenMM and EVBOpenMM, but does not download or compile RAPTOR/LAMMPS. Its energies and barriers are uncalibrated software-test outputs.

## Setup

Use the existing environment if OpenMM and EVBOpenMM are installed:

```bash
conda activate water-evb-trial
cd /home/hp/nayanika/github/EVB_MHETase/Water_Bond_EVB_Test/old_water
```

For a new environment:

```bash
cd /home/hp/nayanika/github/EVB_MHETase/Water_Bond_EVB_Test/old_water
conda env create --name old-water --file environment.yml
conda activate old-water
python -m pip install -e /home/hp/nayanika/github/EVBOpenMM
```

## Run

```bash
python scripts/water_protocol.py --mode prepare --output-dir outputs/proton_exchange_trial
python scripts/water_protocol.py --mode relax --output-dir outputs/proton_exchange_trial --config configs/trial_relax.json --run
python scripts/water_protocol.py --mode fep --output-dir outputs/proton_exchange_trial --config configs/trial_fep.json --run
python scripts/water_protocol.py --mode diagnose --output-dir outputs/proton_exchange_trial --config configs/trial_diagnostics.json
python scripts/water_protocol.py --mode preview --output-dir outputs/proton_exchange_trial
xdg-open outputs/proton_exchange_trial/preview/unfitted_profile.svg
```

The trial uses 11 windows, 500 equilibration steps, 4,000 production steps, 0.5 fs and one replica (101). Edit `configs/trial_fep.json` for longer simulations; `configs/convergence_fep.json` provides the previous 21-window configuration.

## DCD trajectories

FEP automatically saves these files for each seed (101 by default):

- `outputs/proton_exchange_trial/fep/replica_101.dcd` — trajectory, every `sample_interval` MD steps.
- `outputs/proton_exchange_trial/fep/replica_101.pdb` — matching atom order and initial topology for a molecular viewer.
- `outputs/proton_exchange_trial/fep/replica_101.trajectory.json` — timestep, frame interval, lambda schedule and expected frame count.
- `outputs/proton_exchange_trial/fep/replica_101_raw.json` — production energy samples, as before; no Q-style `.en` file is generated.

Load the PDB first, then the DCD in VMD or another DCD-capable viewer. The topology has reactant connectivity for visualization; its bond list does not change with the mapping window. DCD frames include **equilibration and production**, whereas raw energy records contain production samples only. Refinement saves separate DCD/PDB/metadata files in its `fep/refinement_<id>/` directory and includes bridge segments; it does not overwrite the base trajectory.

Previous energy-only runs cannot be converted into DCDs. To save trajectories in a fresh directory without replacing existing results, run from `old_water`:

```bash
python scripts/water_protocol.py --mode prepare --output-dir outputs/proton_exchange_dcd
python scripts/water_protocol.py --mode relax --output-dir outputs/proton_exchange_dcd --config configs/trial_relax.json --run
python scripts/water_protocol.py --mode fep --output-dir outputs/proton_exchange_dcd --config configs/trial_fep.json --run
```

The new DCD will be `outputs/proton_exchange_dcd/fep/replica_101.dcd`, with its matching `replica_101.pdb`. Generated trajectories stay in ignored `outputs/` and are not pushed to GitHub.

## Compare illustrative couplings

```bash
python scripts/scan_water_couplings.py --run-dir outputs/proton_exchange_trial --couplings 12 14 16 18 20 22 24 --open
```

These scans reuse the same FEP records. They are sensitivity checks, not physical calibration, and inadequate overlap can make reweighting unreliable. Missing bins remain gaps. The unfitted preview works with one replica; scientific fitting requires appropriate reference targets and sampling checks.

Outputs stay inside `old_water/outputs/`; the Voth workflow remains in `Water_Bond_EVB_Test/`. Previous profiles, raw records where available, figures, fits and diagnostics are preserved in [results/README.md](results/README.md). Inputs under `inputs/legacy_autoionization/` are historical six-atom inputs and are not used by the commands above.

## Tests

```bash
python -m unittest discover -s tests -v
```

## Saved profiles and results

Open the [results index](results/README.md) for all recovered profile images, CSVs, raw FEP records, diagnostics, fit outputs and historical versions.

The [11 archived coupling case studies](case_studies/README.md) include individual plots, CSVs, metadata, thermochemistry and an HTML viewer. A [full compilation and provenance audit](case_studies/COUPLING_SCAN_COMPILATION.md) compares all profiles and records the current hash mismatch.
