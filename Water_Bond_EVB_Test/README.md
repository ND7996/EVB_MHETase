# Symmetric water proton-exchange software test

This revised test follows the water-specific feedback in `WT_OpenMM_Start/project_docs/MHETase_proposal_comment_ranges_yellow.docx`. It uses **seven atoms and one excess proton**:

```text
R: H3O+(O1; H1,H2,H3) + H2O(O2; H4,H5)
P: H2O(O1; H1,H3)    + H3O+(O2; H2,H4,H5)

Break O1–H2; form O2–H2. Total charge = +1 e in both states.
```

![Seven-atom reaction and atom labels](docs/figures/symmetric_proton_exchange.png)

The composition is H5O2+ (a hydronium–water dimer). This is an isolated, nonperiodic **illustrative cluster**, not bulk water or a calibrated proton-transfer benchmark. The two endpoints have equivalent oxygen environments under an atom permutation. Equal endpoint energies are a symmetry check; a sampled reaction free energy approaching zero is a qualitative control, not a measured bulk-water property. The force constants, hydronium charges/angles, Morse terms, soft-pair terms and coupling remain toy values.

The old six-atom reaction made hydroxide and hydronium from two neutral waters (autoionization). That is a different reaction. Its latest inputs are archived under `inputs/legacy_autoionization/`; its old results and fit files do not apply to this model. No enzyme files were changed for this revision.

## Atom identities

| Label | Role |
| --- | --- |
| O1 | Initial hydronium oxygen; becomes the water oxygen. |
| O2 | Initial water oxygen; becomes the hydronium oxygen. |
| H2 | Transferred excess proton, bonded to O1 in R and O2 in P. |
| H1, H3 | Remain bonded to O1. |
| H4, H5 | Remain bonded to O2. |

These water-test labels are unrelated to the enzyme's acyl-carbon/carbonyl atom names.

## Conda setup

Use your existing Conda environment if it already imports OpenMM and EVBOpenMM. For a new setup:

```bash
export MHETASE_ROOT="/home/hp/nayanika/github/EVB_MHETase"
export EVBOPENMM_SRC="/home/hp/nayanika/github/EVBOpenMM"
cd "$MHETASE_ROOT/Water_Bond_EVB_Test"
conda env create --name water-evb-trial --file environment.yml
conda activate water-evb-trial
python -m pip install -e "$EVBOPENMM_SRC"
python -m pip check
```

For an existing environment, activate it; environment recreation is unnecessary. `EVBOPENMM_SRC` identifies the checkout for installation. Once the package is installed correctly, running the scripts no longer requires that variable to be set.

Validation used Python 3.12, OpenMM 8.6.1 and EVBOpenMM commit `dedf301eb9b0021a4be200327cea53f5b7f034c6`. Other revisions may differ.

## Run the revised test

All commands below run from `Water_Bond_EVB_Test`. Use the **new output directory** shown here. Input/driver hashes now stop old six-atom records or old relaxed systems from being mixed with the seven-atom model.

### 1. Prepare and audit

```bash
python scripts/water_protocol.py --mode prepare --output-dir outputs/proton_exchange_trial
python scripts/audit_water_model.py --output outputs/proton_exchange_trial/model_audit.json
```

Confirm seven atoms in each state, two reactive pairs, charge +1 in each endpoint, and matching exchange energies. The audit constructs OpenMM Contexts to compare energies but runs no dynamics.

### 2. Minimize the endpoints

```bash
python scripts/water_protocol.py --mode relax --output-dir outputs/proton_exchange_trial --config configs/trial_relax.json --run
```

Review `relax/relaxation_summary.json` and the relaxed PDBs. Both endpoint energies should be finite and decrease. Matching energies are expected from the symmetric parameter definition; they do not prove physical accuracy.

### 3. Check the timestep

```bash
python scripts/check_water_timestep.py --output outputs/proton_exchange_trial/timestep_check.json
```

This compares 0.25, 0.5 and 1 fs for the same 1 ps physical duration at three fixed mapping weights, after minimization and 300 K velocity initialization. It uses NVE dynamics to screen total-energy error; the pilot below uses Langevin dynamics.

The saved check supports **0.5 fs** for this toy model: it passed the chosen energy-deviation screen at all three weights. At 1 fs, both endpoint weights failed. This short integration screen is not a production timestep-convergence study or chemistry validation.

![Timestep screen](docs/figures/timestep_screen.png)

### 4. Run the fast mapping-FEP pilot

```bash
python scripts/water_protocol.py --mode fep --output-dir outputs/proton_exchange_trial --config configs/trial_fep.json --run
```

Current trial settings: 11 windows, 500 equilibration and 4,000 production steps per window, 0.5 fs, 300 K, interval 10, **one seed (101)**, Reference platform. This requests 4,400 frames and 24.75 ps total integration for the single replica. Recorded frames are correlated; their count is not an effective sample size.

The current small software trial should finish well within a night on a working installation; exact runtime depends on the machine. For two independent replicas, change `replica_seeds` to `[101, 202]`.

For longer sampling, edit `configs/trial_fep.json`. Preserve the reaction definition and validate any changed integration settings. No simulation duration by itself guarantees convergence.

### 5. Diagnose and view the unfitted result

```bash
python scripts/water_protocol.py --mode diagnose --output-dir outputs/proton_exchange_trial --config configs/trial_diagnostics.json
python scripts/water_protocol.py --mode preview --output-dir outputs/proton_exchange_trial
xdg-open outputs/proton_exchange_trial/preview/unfitted_profile.svg
```

Diagnostics and preview support one replica. `sampling_checks_passed: true` means that replica passed the bin/overlap screen. `ready_for_fit` remains false until at least two independent replicas pass. You can still generate the unfitted preview immediately.

The preview needs no Matplotlib or `six`. It uses the fixed illustrative coupling and zero state offset, leaves missing bins disconnected, and is labeled unfitted. A successful coverage check is a minimum data-quality screen, not permission to claim a physical barrier.

## What was verified

- Seven mapped atoms, correct molecular identities, charge +1 in R and P, and no angle across a broken bond.
- Pure endpoint energies agree within numerical precision; three mirrored mapping-energy checks also agree.
- Both endpoints minimized from about −102.769 to −108.211 kJ/mol.
- The 0.5 fs integration screen passed; 1 fs failed at the endpoints.
- Earlier two-replica validation completed: 4,400 frames each, 36 resolved bins, **no internal missing bins**. Maximum neighboring-window forward/reverse disagreement was 0.541 and 0.516 kcal/mol.
- 31 regression tests pass, including single-replica handling, prevention of old/new model mixing, and rejection of invalid charges or angles.
- The current single-replica FEP pilot completed in approximately 33 seconds on the validation machine; diagnostics and preview plotting also passed. This is a measured example, not a runtime guarantee for another machine. Evidence: `docs/validation/single_replica_sampling.json`.

Evidence is in `docs/validation/`. This pilot's fixed-parameter preview has numerical barrier estimates near 16 kcal/mol. **Those are uncalibrated toy-model outputs, not physical water barriers** and not agreement with the supervisor's literature recommendation. Do not tune them to a convenient number just to make the plot look right.

## More windows and longer sampling

To check numerical sensitivity, keep the model unchanged and run the denser configuration in a fresh directory:

```bash
python scripts/water_protocol.py --mode prepare --output-dir outputs/proton_exchange_convergence
python scripts/water_protocol.py --mode relax --output-dir outputs/proton_exchange_convergence --config configs/trial_relax.json --run
python scripts/water_protocol.py --mode fep --output-dir outputs/proton_exchange_convergence --config configs/convergence_fep.json --run
python scripts/water_protocol.py --mode diagnose --output-dir outputs/proton_exchange_convergence --config configs/trial_diagnostics.json
python scripts/water_protocol.py --mode preview --output-dir outputs/proton_exchange_convergence
```

This uses 21 windows and 1,000 equilibration / 8,000 production steps per window, still with one seed and 0.5 fs. Compare with the fast pilot using the same fixed preview parameters. The executed comparison improved maximum edge disagreement from 0.541 to 0.143 kcal/mol and moved the diagnostic reaction difference from −0.308 to −0.075 kcal/mol. The unfitted barrier remained ~16 kcal/mol. More sampling does not make an unvalidated high barrier physically correct; see the reference-requirements document below.

## Compare multiple couplings without rerunning dynamics

This is a **diagnostic sensitivity scan**, not a fit or physical calibration. It reuses the completed mapping records, keeps the symmetric state offset exactly zero, and writes separate profile CSVs/SVGs, a summary CSV and an offline HTML gallery. It does not change model parameters or the original records. No Matplotlib is needed.

With the environment already active, run this **one command** from `Water_Bond_EVB_Test`:

```bash
python scripts/scan_water_couplings.py --open
```

The script finds a compatible completed FEP run under the project's `outputs/`, checks its model fingerprint, and scans **2.390057, 5, 10 and 15 kcal/mol** with offset zero. It prints the selected run, creates a new numbered `coupling_scan` folder inside it, and opens the results in your browser. You do not need to set `RUN_DIR`, find raw files manually, or supply an output folder. Repeating the command preserves earlier scans. On a cluster without a browser, the saved HTML/SVG files can be opened on your own computer.

For another combination, change only the numbers:

```bash
python scripts/scan_water_couplings.py --couplings 12 14 16 18 20 --open
```

If several compatible runs exist, the script lists a ready-to-copy command for each rather than silently choosing one. Select the experiment you intended, for example:

```bash
python scripts/scan_water_couplings.py --run-dir outputs/proton_exchange_convergence --open
```

`--run-dir outputs` is also valid for records directly in `outputs/fep/`; the script accepts the `fep/` folder itself too. For outputs stored outside the project, supply their path explicitly. Old-model or incomplete runs are rejected; auto-discovery cannot create missing FEP samples. If the selected run has sparse coverage, the scan remains an incomplete diagnostic, not a repaired or validated profile.

Every listed coupling is combined with every replica in the selected run. All coupling arguments are **kcal/mol**, whereas `inputs/water_test_parameters.json` stores the illustrative H12 in **kJ/mol**. For reference, 10 kJ/mol = 2.390057 kcal/mol. These lists are illustrative choices, not recommended physical parameters. You may still supply `--output-dir` explicitly; an existing explicit destination is refused.

Look in `summary.csv` for `barrier_kcal_mol`, `reaction_dg_kcal_mol`, `ts_gap_kcal_mol`, `has_barrier` and warnings. Each case includes raw profile CSVs and thermochemistry text for every replica. Blank transition-state coordinates mean **no TS was detected**, not a peak at zero. The gallery plots set each curve's own minimum to zero; use the summary for reactant-referenced barriers.

Keep binning and sampling thresholds unchanged across coupling comparisons. The horizontal gap is not shifted to force a peak to zero, and missing bins remain disconnected. In the recorded 21-window run, the TS gap is about +0.063 kcal/mol within bins approximately 4.28 kcal/mol wide, already consistent with zero at that resolution. Symmetry alone does not guarantee a central maximum: the calibrated model might instead favor a shared-proton minimum.

This scan adds **no dynamics**, so it should be much faster than another FEP run. Changing H12 in post-processing is possible because these records were sampled on the diagonal mapping potentials. Large changes can still produce unreliable reweighting or different basin shapes; inspect coverage, warnings and independent results rather than selecting the smallest barrier. Physical selection of H12 still requires a matched reference and validated diagonal potentials. Do not change charges, reactive terms, temperature or offsets and reuse these samples as if the model were unchanged.

## Before scientific fitting

For this symmetric model, the fitter now holds the state offset at exactly zero rather than optimizing an inherited large shift. Only the coupling is varied. Exploratory analysis can use one replica, but this cannot establish independent repeatability.

There is no default physical barrier target. `configs/fit_targets.template.json` leaves it unset. Its zero reaction-energy entry records the symmetry expectation only; it is not a fitted or experimentally validated observable.

A quantitative benchmark needs a validated reactive model and reference calculations for the same cluster or bulk system, environment, coordinate and thermodynamic definition. The Guthrie paper suggested in the comments concerns intrinsic proton-transfer barriers; its values cannot be treated as universal targets for any water model. Voth's review discusses proton solvation/transport and multistate EVB in aqueous systems; this seven-atom toy is not an implementation of that bulk-water model.

The requested Guthrie supplementary table has not yet been verified because publisher access returned 403. Required species/conditions/barrier-definition checks are recorded in [PHYSICAL_WATER_REFERENCE_REQUIREMENTS.md](docs/PHYSICAL_WATER_REFERENCE_REQUIREMENTS.md). No arbitrary few-kcal/mol target is substituted.

Supervisor-comment mapping, remaining work and source references: [SUPERVISOR_WATER_REVIEW.md](docs/SUPERVISOR_WATER_REVIEW.md). For the full comment inventory and the distinction between runnable software and unresolved scientific/proposal items, see [COMMENT_READINESS_CHECK.md](docs/COMMENT_READINESS_CHECK.md).

## Tests

```bash
python -m unittest discover -s tests -v
```

The optional `tests/validate_analytic_workflow.py` uses its own explicitly synthetic harmonic data and 20/0 targets to test optimizer plumbing. Those targets are not water or enzyme references.

## Teaching materials

For a lab demonstration, use the [30-minute introduction and 30-minute practical](../workshop/evb_lab/README.md), including installation, Q/OpenMM comparison, speaker notes and exact sampling-config edits.
