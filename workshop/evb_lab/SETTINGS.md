# Exactly which file and parameters to change

Run commands from `Water_Bond_EVB_Test`. **The file passed after `--config` controls that command.** Editing a different JSON file changes nothing about that run. Sampling settings are separate from chemical-model parameters.

## File map

| File, relative to Water_Bond_EVB_Test | Purpose | Edit for a longer FEP run? |
| --- | --- | --- |
| `environment.yml` | Python/OpenMM/dependency installation | No |
| `configs/trial_fep.json` | Fast single-replica run settings | Yes, or copy it first |
| `configs/convergence_fep.json` | Supplied denser, longer comparison | Already configured |
| `configs/trial_relax.json` | Endpoint minimization iterations/platform | No; minimization is not sampling time |
| `configs/trial_diagnostics.json` | Bin count and minimum sampling/overlap screens | Keep unchanged for a controlled comparison |
| `inputs/water_test_parameters.json` | Atoms, charges, bonds and illustrative reactive/coupling terms | No; this changes the model |
| `inputs/reactant.pdb`, `inputs/product.pdb`, `inputs/atom_mapping.json` | Endpoint coordinates and atom identities | No; this changes the model/inputs |
| `configs/fit_targets.template.json` | Calibration targets and their provenance | No; physical barrier is currently unset |
| `outputs/configs/fep.json`, if you explicitly pass it | A local run-config copy from an older workflow | Only controls runs that name this exact path |

Never change a target, force constant, sample threshold or smoothing option just to get an attractive curve. Changing the chemical model requires rebuilding and revalidating the inputs; model fingerprints reject reuse of incompatible records.

## What each sampling setting does

- `production_steps`: increases sampled dynamics **per window per replica**. This is the primary run-length control.
- `equilibration_steps`: increases discarded equilibration before each window's recorded dynamics.
- `lambda_windows`: increases the number of intermediate mappings and total cost. It is used only when no explicit `lambda_schedule` is supplied.
- `lambda_schedule`: optional explicit list, strictly decreasing from 1 to 0. **It overrides `lambda_windows`.** More points can be placed where neighboring distributions overlap poorly. Adding windows elsewhere may waste compute.
- `replica_seeds`: distinct seeds request separate runs. Longer runs of one seed do not establish independent repeatability. Independent initialization and sufficiently sampled trajectories also matter.
- `sample_interval`: recording frequency in integration steps. Smaller values produce more correlated records at the same dynamics length; this is not a substitute for longer sampling.
- `timestep_fs`: simulated time per integration step. Keep 0.5 fs for this exercise. Changing it changes accuracy; the short toy-model screen did not support 1 fs at the endpoints.
- `friction_per_ps` and `temperature_kelvin`: thermostat settings. Hold them fixed when comparing sampling lengths.
- `platform`: `Reference` for this exercise. CPU/GPU choices require availability and result validation; they do not fix a physical force model.

Production and equilibration step counts must be positive integer multiples of `sample_interval`. JSON has no comments or trailing commas.

## Full fast configuration: the file already supplied

`configs/trial_fep.json` requests 11 equally spaced mappings from 1 to 0:

```json
{
  "schema": "water_evb_mapping_fep_v1",
  "status": "reviewed_ready",
  "lambda_windows": 11,
  "equilibration_steps": 500,
  "production_steps": 4000,
  "sample_interval": 10,
  "temperature_kelvin": 300.0,
  "timestep_fs": 0.5,
  "friction_per_ps": 1.0,
  "replica_seeds": [101],
  "note": "Fast single-replica software exercise; not physical barrier validation.",
  "model_id": "symmetric_excess_proton_exchange_v1",
  "platform": "Reference"
}
```

## Full longer example with two seeds

For an experiment after class, copy the fast config to a **local** file:

```bash
mkdir -p outputs/configs
cp configs/trial_fep.json outputs/configs/lab_longer.json
```

Edit `outputs/configs/lab_longer.json` to contain this single JSON object:

```json
{
  "schema": "water_evb_mapping_fep_v1",
  "status": "reviewed_ready",
  "lambda_windows": 21,
  "equilibration_steps": 1000,
  "production_steps": 8000,
  "sample_interval": 10,
  "temperature_kelvin": 300.0,
  "timestep_fs": 0.5,
  "friction_per_ps": 1.0,
  "replica_seeds": [101, 202],
  "note": "Longer two-seed numerical comparison; not a calibrated physical model or a guarantee of convergence.",
  "model_id": "symmetric_excess_proton_exchange_v1",
  "platform": "Reference"
}
```

Validate and use **that exact file** in a fresh run directory:

```bash
python -m json.tool outputs/configs/lab_longer.json
python scripts/water_protocol.py --mode prepare --output-dir outputs/lab_longer_two_seeds
python scripts/water_protocol.py --mode relax --output-dir outputs/lab_longer_two_seeds --config configs/trial_relax.json --run
python scripts/water_protocol.py --mode fep --output-dir outputs/lab_longer_two_seeds --config outputs/configs/lab_longer.json --run
python scripts/water_protocol.py --mode diagnose --output-dir outputs/lab_longer_two_seeds --config configs/trial_diagnostics.json
python scripts/water_protocol.py --mode preview --output-dir outputs/lab_longer_two_seeds
xdg-open outputs/lab_longer_two_seeds/preview/unfitted_profile.svg
```

These commands start a fresh experiment. They do not append to or resume existing records. The two-seed example requests twice the dynamics and samples of `configs/convergence_fep.json`, whose supplied default is one seed. Passing diagnostics still does not supply a physical barrier reference. Do not run scientific fitting until targets and model are reviewed.

## Calculate the cost before launching

```text
Total simulated time (ps)
  = number_of_windows × number_of_replicas
    × (equilibration_steps + production_steps) × timestep_fs / 1000

Requested saved production frames
  = number_of_windows × number_of_replicas
    × production_steps / sample_interval
```

| Run | Total integration | Requested production frames |
| --- | ---: | ---: |
| Fast, 11 windows / one seed / 500 + 4,000 | 24.75 ps | 4,400 |
| Supplied longer, 21 windows / one seed / 1,000 + 8,000 | 94.5 ps | 16,800 |
| Longer example above, same settings / two seeds | 189 ps | 33,600 |

Wall-clock time depends on atom count, compute platform, hardware, force complexity and analysis overhead. The seven-atom validation examples took about 33 and 115 seconds for the one-seed runs. This provides no enzyme runtime estimate or fixed three-hour guarantee.

## Coupling sensitivity without new dynamics

From `Water_Bond_EVB_Test`:

```bash
python scripts/scan_water_couplings.py --run-dir outputs/lab_demo --open
```

`--couplings` overrides the default 11-value list (2.390057, 5, 10, 12, 14, 15, 16, 18, 20, 22, 24 kcal/mol). The symmetric offset stays zero. This changes post-processing assumptions only; it is not longer sampling or a calibrated parameter change. Each scan preserves earlier results in a new numbered folder. Explicit run selection avoids mixing the pilot and convergence experiments. Saved SVGs include the true gap-zero tick/line without translating data or the peak.

## Structural proton-sharing check

```bash
python scripts/check_proton_sharing.py --open
```

`configs/proton_sharing_scan.json` controls `oo_distances_nm`, `delta_max_nm`, odd `delta_points`, spectator relaxation and optimizer limits. These grid choices are diagnostics, not paper-derived physical parameters. The actual charge/bond/coupling model remains unchanged. Outputs are potential-energy slices, not free-energy barriers; never force a central minimum, infer a basin from a grid-edge minimum or claim spectral agreement from this plot. A bulk Voth MS-EVB benchmark is a distinct model/workflow and remains pending.
