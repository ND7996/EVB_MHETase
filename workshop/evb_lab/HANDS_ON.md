# Thirty-minute practical: a Voth-reference-matched OpenMM water model

Install before class. The primary exercise uses the **seven-atom, two-state restriction** of Voth EVB3.2 through the original staged commands. Its sampled PMF is conditional on a fixed spectator framework; it is not a liquid-water activation free energy or spectrum.

## Before class: installation

Required for the fast exercise: Conda, Git, Python 3.12, OpenMM 8.6.1, NumPy, SciPy, the existing EVBOpenMM installation used by the shared workflow helpers, and an SVG-capable browser/viewer. No GPU, Q, Matplotlib or `six` is needed. Linux is the tested environment; prepare a tested lab/WSL installation in advance for other systems.

Existing working environment:

```bash
conda activate water-evb-trial
cd /home/hp/nayanika/github/EVB_MHETase/Water_Bond_EVB_Test
python -c "import openmm, evbopenmm; print(openmm.__version__); print(evbopenmm.__file__)"
```

Replace the path and environment name with your own. `water-evb-smoke` is also suitable if that is your working environment. A healthy environment need not be recreated.

For a new Linux installation, from a fresh directory:

```bash
mkdir -p "$HOME/evb-lab"
cd "$HOME/evb-lab"
git clone https://github.com/ND7996/EVB_MHETase.git
git clone https://github.com/Martin-Floor/EVBOpenMM.git
cd EVBOpenMM
git checkout dedf301eb9b0021a4be200327cea53f5b7f034c6
cd ../EVB_MHETase/Water_Bond_EVB_Test
conda env create --name water-evb-trial --file environment.yml
conda activate water-evb-trial
python -m pip install -e "$HOME/evb-lab/EVBOpenMM"
python -m pip check
```

### Optional pre-work: repeat native-reference calibration

Preparation/FEP can use the checked calibration in Git; the explicit fit stage should use a cached native build prepared before class. To reproduce the actual fitting/validation, install build tools if necessary, then run:

```bash
conda install -c conda-forge cxx-compiler make git
python scripts/calibrate_voth_water.py --open
```

This downloads pinned RAPTOR/LAMMPS sources, compiles a serial native reference once, fits against native energies and validates held-out energies/forces. Initial compilation takes minutes and should be completed **before** the 30-minute practical. Build logs/source licenses and the documented gas-route compatibility patch remain under `outputs/voth_reference_tools`. This is not a Q installation or a full bulk-water OpenMM model. The build helper honors Conda's `CXX` setting and needs no MPI/GPU development packages.

## 0–5 minutes: define the model

Seven atoms: O1, H1, H2, H3, O2, H4, H5; total charge +1. Alternative diabatic descriptions:

```text
R: H3O+(O1; H1,H2,H3) + H2O(O2; H4,H5)
P: H2O(O1; H1,H3)    + H3O+(O2; H2,H4,H5)
```

H2 is the bridging proton. These are bonding descriptions, not proof of separate physical basins. The real coordinate used in this exercise is:

```text
delta = r(O1,H2) - r(O2,H2)
R_OO  = r(O1,O2)
```

Delta=0 means equal proton–oxygen distances; it need not be a transition state. The relative state offset is zero by exchange symmetry.

## 5–15 minutes: the same staged commands, now Voth

Run from `Water_Bond_EVB_Test` with the environment active. First clear old generated results (configs/native caches are preserved):

```bash
python scripts/clean_water_results.py
python scripts/water_protocol.py --mode prepare
python scripts/water_protocol.py --mode relax --run
python scripts/water_protocol.py --mode fep --run
```

Voth is the default; no `--model` argument is required. `prepare` writes a Voth mapping System and provenance, `relax` minimizes the diabatic starting positions, and `fep` runs dynamics. The old toy backend requires `--model legacy` explicitly; its configs/records do not work with the Voth backend.

The default pilot has 21 windows, 1,000 equilibration + 8,000 production steps per window, interval10, 300 K, 0.25 fs, friction5/ps and seed101. It requests 47.25 ps and 16,800 production records. The oxygen separation is fixed at 0.27 nm and the native-geometry spectator framework is frozen; **only H2 moves in three dimensions**. This is a conditional named-proton test, not a flexible cluster or bulk-water transport model. A declared finite-cluster far wall was inactive in the recorded pilot.

The sampler adds a coupling-assisted bias to improve central-region support. That bias is removed by MBAR using the actual per-frame variable-coupling target energy. It is not a modification of the target barrier. Missing bins are never filled by interpolation.

## 15–23 minutes: diagnose, fit, and view the sampled PMF

```bash
python scripts/water_protocol.py --mode diagnose
python scripts/water_protocol.py --mode fit --run
python scripts/water_protocol.py --mode profile --open
```

Prepare the native build as pre-work so `fit` does not compile during class. This stage fits **native-reference energies**, not the FEP barrier. It tests 15 optimizer-start combinations, selects by training cost and checks held-out energies/forces. All starts recovered the same native amplitude in the recorded run. Forces are never fitted. The common energy origin is not the relative state offset, which remains zero.

Inspect:

- `outputs/diagnostics/sampling.json`: overlap, bins, source closure and sampling screens.
- `outputs/fit/calibration.json`: optimizer starts, selected solution, native-reference checks and scope flags.
- `outputs/profile/evb_profile.svg` and `replica_101/evb_profile.csv`: sampled conditional energy-gap PMF.

The executed pilot resolved 39/40 bins without internal gaps, with minimum neighboring overlap ~0.104, no detected extra-state violations and zero wall energy. This is still one seed: sampling screens and importance-weight ESS do not establish independent repeatability or correct for time correlation. Profile plotting remains possible when screens fail, retaining gaps and warnings.

The sampled PMF is **not** the relaxed potential scan from `run_voth_water.py`. The coordinate, constraints and entropy differ, so their heights are not identical observables. A marked x=0 is a reference, not a forced peak position. No bulk-water or experimental activation barrier is fitted or claimed.

## 23–30 minutes: longer runs and different fit starts

For longer dynamics, edit `configs/voth_fep.json`:

| Key | Default | Example change |
| --- | --- | --- |
| `production_steps` | 8,000/window | 16,000/window |
| `equilibration_steps` | 1,000/window | 2,000/window |
| `lambda_windows` | 21 | Add windows where overlap is insufficient |
| `replica_seeds` | `[101]` | `[101, 202]` for another run |

`sample_interval` changes recording frequency, not integration length. Keep 0.25 fs unless a changed timestep is separately checked. An explicit `lambda_schedule` overrides `lambda_windows`. After changing the physical/sampling experiment, rerun from cleanup/prepare in a fresh directory.

For additional fitting combinations, edit `configs/voth_fit.json`:

```json
{
  "model_id": "voth_msevb32_two_water_restriction_v1",
  "initial_amplitudes_kcal_mol": [5, 10, 15, 25, 35],
  "initial_energy_origins_kcal_mol": [-5, 0, 5]
}
```

These are optimizer starts for a fixed native reference, not chosen physical barriers or relative state offsets. The same native model should be recovered from different starts. Do not select the lowest-looking PMF or tune against held-out data.

The separate `configs/voth_water_scan.json` controls the optional **static** OO/delta coordinate scan; it does not control staged MD duration. See [SETTINGS.md](SETTINGS.md).

## Saved-result fallback

If installation or post-processing stalls for more than five minutes, use `assets/voth_reference_calibration.png`, `data/voth_calibration.json`, `data/voth_scan_summary.json`, `data/voth_potential_scan.csv` and `data/voth_reference_validation.csv`; the staged pilot is in `assets/voth_mapping_fep.png`, `data/voth_fep_profile.csv` and `data/voth_fep_sampling.json`. No simulation installation is needed to inspect these. They are recorded outputs, not invented curves.

## Optional mapping-FEP exercise

The old `trial_fep.json` and `convergence_fep.json` commands still run the historical toy model only. They illustrate sampling windows and diagnostics but **do not run the new Voth force model**. See the [historical workflow](../../Water_Bond_EVB_Test/docs/LEGACY_MAPPING_WORKFLOW.md). Do not combine those raw records or fitted constants with the new model.

## Troubleshooting

| Problem | Action |
| --- | --- |
| Missing Python modules | Activate the working environment and use `python -m pip check`; install EVBOpenMM into that same Python. |
| Native tools unavailable | Use the checked fast demo; install compiler/make/Git only for native calibration pre-work. |
| Hash mismatch or failed/incomplete calibration | Use the matching checkout or repeat `calibrate_voth_water.py`; do not change status flags manually. |
| Browser unavailable on a cluster | Open the saved SVG on a desktop computer. |
| Failed minimization or a grid-edge minimum | Inspect optimizer status/gradient and grid coverage before interpreting a height. |
| Old six/toy-model results | Keep them historical; the new backend does not reuse their FEP data. |

Scope: native gas comparison requires the explicitly documented compatibility patch and retains the upstream gas-mode warning. Full experimental cluster calibration and complete multistate bulk-water validation remain separate. See [the calibration record](../../Water_Bond_EVB_Test/docs/VOTH_REFERENCE_CALIBRATION.md).
