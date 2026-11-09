# Hands-on: audit, sample and view an EVB software test

**Duration: 30 minutes, after installation.** Work in pairs if needed. Aim to understand the reaction, run one small replica, interpret diagnostics, and find the settings for longer runs. This is a numerical/software exercise, not a physical water-barrier measurement.

## Before the workshop: install once

Required: a Linux machine or the lab's prepared Linux environment, Git, Conda, a terminal and an SVG-capable browser/viewer. Windows participants should use the instructor's tested Linux/WSL environment rather than translating commands during class. Internet access is needed for installation. A GPU is not required.

| Component | Why it is needed | How installed |
| --- | --- | --- |
| Python 3.12 | Workflow scripts | Conda environment YAML |
| OpenMM 8.6.1 | Forces, integration and simulation Contexts | Conda environment YAML |
| NumPy | Numeric operations | Conda environment YAML |
| SciPy | Fitting support and dependency consistency | Conda environment YAML |
| pip | Install the separate EVB package | Conda environment YAML |
| EVBOpenMM | State construction, mapping sampling and EVB analysis | Editable pip install below |
| SVG viewer | View the unfitted result | Browser or operating-system viewer |

Q is not required to run this exercise. Matplotlib is only needed to regenerate the optional saved-data figure; PowerPoint-generation packages are for the material author only. There is no `six.moves` dependency in the main SVG workflow. Do not install GPU drivers or CUDA for this small Reference-platform practical.

### Existing working installation

If the existing `water-evb-smoke` environment already works:

```bash
conda activate water-evb-smoke
cd /home/hp/nayanika/github/EVB_MHETase/Water_Bond_EVB_Test
python -m pip check
python -c "import openmm, evbopenmm; print('OpenMM:', openmm.__version__); print('EVBOpenMM:', evbopenmm.__file__)"
```

Other participants must replace the checkout path with their own. Use `conda env list` to find available environments. You do not need to recreate a healthy environment.

### Fresh installation for participants

The following creates a dedicated workshop checkout under `$HOME/evb-lab`. Use another new directory if that directory already exists. Install Miniconda/Miniforge and Git beforehand using your lab's approved instructions. Conda must be initialized in the shell.

```bash
mkdir -p "$HOME/evb-lab"
cd "$HOME/evb-lab"
git clone https://github.com/ND7996/EVB_MHETase.git
git clone https://github.com/Martin-Floor/EVBOpenMM.git
cd EVBOpenMM
git checkout dedf301eb9b0021a4be200327cea53f5b7f034c6
cd ../EVB_MHETase/Water_Bond_EVB_Test
conda env create --name evb-lab --file environment.yml
conda activate evb-lab
python -m pip install -e "$HOME/evb-lab/EVBOpenMM"
python -m pip check
python -c "import openmm, evbopenmm; print('OpenMM:', openmm.__version__); print('EVBOpenMM:', evbopenmm.__file__)"
```

`--name evb-lab` explicitly names the environment. The YAML uses conda-forge and nodefaults. The pinned EVBOpenMM commit is the revision tested for this workflow; newer revisions need rechecking. The upstream source used here is Martin-Floor/EVBOpenMM. An existing local EVBOpenMM checkout at the same tested revision can be installed instead. Once installed, runtime commands do not require `EVBOPENMM_SRC`.

Pre-work is successful when imports and `pip check` pass. Make sure you can open the supplied [saved profile image](assets/recorded_profiles.png) before class. Instructor: test installation on the teaching machines in advance; dependency downloads do not belong in the 30-minute practical.

## 0–5 minutes: identify the chemistry and audit

Activate your installed environment. Every simulation command below is run from **`Water_Bond_EVB_Test`**, not the repository root. Use the appropriate path:

```bash
# Original project machine:
conda activate water-evb-smoke
cd /home/hp/nayanika/github/EVB_MHETase/Water_Bond_EVB_Test
```

For the fresh installation instead:

```bash
conda activate evb-lab
cd "$HOME/evb-lab/EVB_MHETase/Water_Bond_EVB_Test"
```

Record versions and inspect the fast config:

```bash
python -c "import openmm, evbopenmm; print(openmm.__version__); print(evbopenmm.__file__)"
git rev-parse HEAD
python -m json.tool configs/trial_fep.json
```

The same seven atoms occur in both states:

```text
R: H3O+(O1; H1,H2,H3) + H2O(O2; H4,H5)
P: H2O(O1; H1,H3)    + H3O+(O2; H2,H4,H5)

H2 moves from O1 to O2. Charge = +1 e in both states.
```

Open `../workshop/evb_lab/assets/mechanism.png` or the slide showing the mechanism. The model is an isolated cluster, not a simulation of bulk water. Because endpoint environments are equivalent, the model fixes the state offset α to zero.

```bash
python scripts/water_protocol.py --mode prepare --output-dir outputs/lab_demo
python scripts/audit_water_model.py --output outputs/lab_demo/model_audit.json
```

Use a new output directory for a new experiment; if `outputs/lab_demo` already contains earlier work, replace that directory name in **every** command with a new name. Do not delete or overwrite someone else's results.

**Check:** seven atoms per state, conserved charge +1, two reactive pairs, and agreement under endpoint exchange. Endpoint energy symmetry tests the implementation, not chemical accuracy.

Before treating an endpoint as a physical basin, run the structural-coordinate check:

```bash
python scripts/check_proton_sharing.py --open
```

It needs no FEP records. The plot evaluates delta = r(O1,H2) − r(O2,H2) at fixed O–O distances, with spectator relaxation. It is a **potential-energy diagnostic**, not an activation free energy or IR spectrum. The current illustrative model still has an unfavorable center; this is recorded as a physical-model failure, not fixed by selecting a convenient coupling. Failed optimizations and grid-edge minima must be inspected. R/P remain diabatic descriptions; symmetry does not prove separate stable basins.

The following mapping exercise remains a software practical. A real liquid-water benchmark instead needs a validated reference model; the [Voth native-source route](../../Water_Bond_EVB_Test/docs/WATER_BENCHMARK_REVISION.md) has been inspected but not run or ported to OpenMM.

## 5–15 minutes: relax and run one replica

```bash
python scripts/water_protocol.py --mode relax --output-dir outputs/lab_demo --config configs/trial_relax.json --run
python -m json.tool outputs/lab_demo/relax/relaxation_summary.json
python scripts/water_protocol.py --mode fep --output-dir outputs/lab_demo --config configs/trial_fep.json --run
```

Review finite, decreasing minimization energies before proceeding with sampling. The fast run uses 11 windows, 500 equilibration + 4,000 production steps **per window**, 0.5 fs and one seed, 101. It requests 4,400 production frames. That is 24.75 ps total integration, not an estimate of physical proton-transfer time.

A measured validation-machine run took about 33 seconds; this is not a promise for your hardware. If computation or installation consumes more than five minutes, use the saved-result route below and return to debugging later. Do not launch MHETase as an alternative demo.

The optional NVE timestep experiment in the water README is not required during this practical. Discuss its saved result: 0.5 fs passed a short screen; 1 fs failed at the endpoints for this model. This is not a general prescription for other systems.

## 15–23 minutes: diagnose and view

```bash
python scripts/water_protocol.py --mode diagnose --output-dir outputs/lab_demo --config configs/trial_diagnostics.json
python -m json.tool outputs/lab_demo/diagnostics/sampling.json
python scripts/water_protocol.py --mode preview --output-dir outputs/lab_demo
xdg-open outputs/lab_demo/preview/unfitted_profile.svg
```

If `xdg-open` is unavailable, open the SVG with a browser or transfer the file to the local computer from a cluster. The browser does not need an internet connection to view a local SVG.

**Interpretation:**

- `internal_missing_bins`: unresolved interior profile bins. Do not fill them with interpolation.
- `max_edge_hysteresis_kcal_mol`: neighboring-window forward/reverse disagreement screen. Lower is helpful but is not a confidence interval or proof of convergence.
- Top-level `sampling_checks_passed`: the available records passed the configured screens.
- Top-level `ready_for_fit`: requires at least two replicas as well as screens. It stays **false** in this single-replica class, even if sampling checks pass. Individual-replica readiness fields do not replace the top-level decision.

An unfitted preview is allowed with one replica and incomplete sampling. A smooth curve or plausible barrier does not establish physical validity. The fixed coupling here is illustrative; the physical calibration target remains unset. No fitting is required for this exercise.

## 23–30 minutes: compare couplings and find run-length settings

Run one command on the samples you just collected:

```bash
python scripts/scan_water_couplings.py --run-dir outputs/lab_demo --open
```

This tests 11 H12 values: **2.390057, 5, 10, 12, 14, 15, 16, 18, 20, 22, 24 kcal/mol**, always with alpha zero. It adds no dynamics and makes no model-file changes. A new numbered `coupling_scan` folder contains a gallery and `summary.csv`. Using `--run-dir outputs/lab_demo` avoids ambiguity if several experiments exist.

The horizontal axis explicitly marks **gap = 0** with a dashed line and symmetric display limits; the samples and detected peak are not moved. A small nonzero peak coordinate can reflect finite sampling and bin resolution. The vertical curve is referenced to its own minimum; use the summary CSV for reactant-referenced barriers. A low barrier from changing coupling is a sensitivity result, not evidence of a physically validated parameter.

For a custom combination, the only change is the list:

```bash
python scripts/scan_water_couplings.py --run-dir outputs/lab_demo --couplings 12 14 16 18 20 22 24 --open
```

Then inspect run-length settings:

Open **`configs/trial_fep.json`**. Find these keys:

| Key | Fast trial | Supplied longer comparison | Meaning |
| --- | ---: | ---: | --- |
| `lambda_windows` | 11 | 21 | Intermediate mapping states, including endpoints |
| `equilibration_steps` | 500 | 1,000 | Discarded equilibration per window |
| `production_steps` | 4,000 | 8,000 | Recorded dynamics per window |
| `sample_interval` | 10 | 10 | Steps between saved samples |
| `timestep_fs` | 0.5 | 0.5 | Integration step; do not increase without validation |
| `replica_seeds` | `[101]` | `[101]` | One run; add 202 for another replica |

Use the already supplied `configs/convergence_fep.json` for the longer comparison rather than editing during class. It increases requested integration to 94.5 ps and frames to 16,800. If time remains, run the optional comparison in a fresh directory:

```bash
python scripts/water_protocol.py --mode prepare --output-dir outputs/lab_demo_longer
python scripts/water_protocol.py --mode relax --output-dir outputs/lab_demo_longer --config configs/trial_relax.json --run
python scripts/water_protocol.py --mode fep --output-dir outputs/lab_demo_longer --config configs/convergence_fep.json --run
python scripts/water_protocol.py --mode diagnose --output-dir outputs/lab_demo_longer --config configs/trial_diagnostics.json
python scripts/water_protocol.py --mode preview --output-dir outputs/lab_demo_longer
xdg-open outputs/lab_demo_longer/preview/unfitted_profile.svg
```

Otherwise inspect the saved comparison. Do not wait for it at the expense of interpretation. Read [SETTINGS.md](SETTINGS.md) for precise editing examples, explicit-schedule precedence and two-replica settings.

**Answer together:** Which changes increase simulation time? Why does reducing `sample_interval` not add dynamics? Why can the reaction difference approach zero while the barrier remains unphysical? What additional checks would you require for an enzyme?

## Saved-result route: no MD installation required

From the workshop folder, open `assets/recorded_profiles.png` in any viewer and inspect:

- `data/pilot_11_windows.csv` and `data/longer_21_windows.csv` in a spreadsheet/text editor.
- `data/pilot_sampling.json` and `data/longer_sampling.json` in a text editor.
- `data/coupling_scan/index.html` for the recorded 11-value sensitivity gallery and `data/coupling_scan/summary.csv` for barriers, reaction differences and TS coordinates.

CSV values are recorded simulation outputs, not invented points. The PNG subtracts each profile's reactant-basin minimum for the overlay and leaves missing bin indices disconnected. Its ~16 kcal/mol barrier is labeled **unfitted**, not a valid physical water result. Profiles use the same fixed illustrative coupling and zero state offset. Seed 101 in the two different schedules is a sensitivity comparison, not two independent replicas.

Optional regeneration, if Matplotlib is installed in a separate plotting environment:

```bash
# From repository root:
python workshop/evb_lab/scripts/plot_saved_profiles.py
```

## Troubleshooting

| Symptom | Action |
| --- | --- |
| `No module named openmm` or `evbopenmm` | Activate the intended environment, check `which python`, then repeat import and pip checks. Install EVBOpenMM into that same Python with `python -m pip install -e /path/to/EVBOpenMM`. |
| `Set EVBOPENMM_SRC` on an old checkout | Update the project to the workshop revision and install the pinned EVBOpenMM package. Setting a path alone does not install a missing package. |
| `six.moves` / Matplotlib error | Main preview uses standard-library SVG. It does not import Matplotlib; use the provided `preview` command. |
| JSON `Extra data` | Run `python -m json.tool your_config.json`; keep one JSON object with no stray `]`, trailing comma or conflict markers. |
| Model fingerprint mismatch | Use a fresh output directory and rerun prepare, relax and FEP with the same model. |
| Single-replica `ready_for_fit: false` | Expected in this class. Use preview and discuss missing repeatability; do not alter readiness flags. |
| Missing bins | Inspect coverage, add windows and/or equilibration/production; keep gaps visible. |
| High barrier after coverage improves | Review chemistry, force field and matched reference. More frames alone do not calibrate the potential. |
| Runtime exceeds class budget | Use saved results, record the machine/config and debug after class. |

Keep output folders and edited run configs local. Do not force-add generated output to Git or resolve a Git conflict during the practical.
