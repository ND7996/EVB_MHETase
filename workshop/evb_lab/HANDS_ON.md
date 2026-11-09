# Thirty-minute practical: a Voth-reference-matched OpenMM water model

Install before class. The primary exercise uses the **seven-atom, two-state restriction** of Voth EVB3.2, not the earlier toy FEP model. The plotted quantities are constrained potential energies, not liquid-water free energies or spectra.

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

The fast demo below reuses the checked calibration in Git and needs no native build. To reproduce the actual fitting/validation, install build tools if necessary, then run:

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

## 5–15 minutes: run and view

From `Water_Bond_EVB_Test` with the environment active:

```bash
python scripts/run_voth_water.py --open
```

The script loads the checked calibration, verifies model/parameter hashes, performs the configured constrained minimizations, saves a numbered `outputs/voth_water` folder and opens `proton_sharing.svg`. It runs no FEP, native compilation or molecular dynamics. There is no `RUN_DIR` to set and no completed old FEP data is needed.

The new force model uses native charges, water harmonic/hydronium Morse bonds, angle terms, LJ rules/special pair, switched repulsions and **geometry-dependent coupling**. The reference fit recovered amplitude −21.064268 kcal/mol. This amplitude is neither a constant H12 nor a barrier.

Oxygens and axial proton are fixed at each grid point; spectator H atoms relax. The generous spectator bounds are inactive at all recorded optima. Each curve is zeroed at its own slice minimum. The x=0 reference is shown without translating the data or forcing a peak there.

## 15–23 minutes: inspect and interpret

Open the printed output directory and inspect:

- `potential_scan_summary.json`: center curvature/height, minimum location, grid-edge and convergence flags.
- `potential_scan.csv`: actual delta values and potential energies.
- `calibration.json`: native source/build provenance, fitted amplitude, held-out errors and scope flags.
- `voth_cluster_system.xml`: serialized two-state OpenMM model, not a complete bulk-water model.

Recorded results:

| Fixed O–O | Interpretation |
| --- | --- |
| 0.24 nm | Shared-proton center is the slice minimum. |
| 0.27 nm | Center lies about 2.542 kcal/mol above off-center minima. |
| 0.30 nm | Center lies about 18.225 kcal/mol above off-center minima. |

All minima lie within their grids. These are model-derived potential differences at different constraints, not a universal activation free energy for water. No few-kcal target was fitted. The larger height at stretched O–O does not contradict the smaller height at 0.27 nm: they are different constrained slices.

The native fit used **15 energy configurations**. **12 separate perturbed configurations** were held out and their forces were never fitted. Maximum held-out energy and force errors were ~4.6e−14 kcal/mol and ~5.3e−13 kcal mol−1 Å−1; five relaxed checkpoints also agree. This establishes implementation/reference agreement, not experimental accuracy or statistical parameter uncertainty.

## 23–30 minutes: change the scan and discuss transfer

Open `configs/voth_water_scan.json`. It controls O–O distances, matching delta extents, an odd number of grid points, optimizer limits and spectator bounds. It does **not** control MD time.

For a controlled comparison, copy it locally, change `delta_points` from 61 to 81, then run:

```bash
mkdir -p outputs/configs
cp configs/voth_water_scan.json outputs/configs/voth_scan.json
# Edit outputs/configs/voth_scan.json before the next command.
python scripts/run_voth_water.py --config outputs/configs/voth_scan.json --open
```

Do not alter published coefficients or coupling to make a curve look attractive. Read [SETTINGS.md](SETTINGS.md) for the exact file map and separate historical mapping-FEP duration controls.

Discuss: Why can the symmetric point be a minimum? Why does O–O distance matter? What is the difference between matching a native model, matching an experimental spectrum and validating a liquid-water PMF? Which additional terms/state-selection machinery would be needed for bulk solvent or MHETase?

## Saved-result fallback

If installation or post-processing stalls for more than five minutes, use `assets/voth_reference_calibration.png`, `data/voth_calibration.json`, `data/voth_scan_summary.json`, `data/voth_potential_scan.csv` and `data/voth_reference_validation.csv`. No simulation installation is needed to inspect these. They are recorded outputs, not invented curves.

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
