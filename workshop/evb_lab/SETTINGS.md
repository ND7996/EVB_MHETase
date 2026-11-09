# Which file controls which calculation?

All commands run from `Water_Bond_EVB_Test` with the environment active.

## Current Voth-reference-matched cluster

```bash
python scripts/run_voth_water.py --open
```

| File | Meaning |
| --- | --- |
| `inputs/voth_msevb32_cluster_parameters.json` | Source coefficients, units, model scope and source-file hashes. Not a run-length file. |
| `docs/validation/voth_calibration/calibration.json` | Checked native-reference amplitude fit and held-out errors. Loaded by the quick demo. |
| `configs/voth_water_scan.json` | Coordinate grids and constrained minimization settings. |
| `outputs/voth_water*/` | New quick-demo results; each run gets a new directory. |

Scan fields:

- `oo_distances_nm`: the fixed oxygen separations.
- `delta_max_by_oo_nm`: one matching proton-distance-difference extent for each O–O value.
- `delta_points`: odd number of points per slice; 61 by default.
- `max_iterations` and `spectator_gradient_tolerance_kcal_mol_nm`: minimizer controls, not sampling time.
- `spectator_coordinate_bound_nm`: generous bounds around the assigned oxygens, to keep line searches within the reference domain. Check that final bounds are inactive.

These settings add **no molecular dynamics time**. A denser scan resolves the potential curve more finely; it is not longer equilibrium sampling. Do not replace geometry-dependent coupling with a constant or select a target height by appearance.

Repeat actual native-reference fitting/validation:

```bash
python scripts/calibrate_voth_water.py --open
```

Optional controls: `--jobs 2` sets compiler parallelism; `--tools-dir` chooses the cached source/build directory; `--output-dir` chooses a new calibration destination. First build requires Git, make, C++ and network access. Existing explicit destinations are refused. No physical barrier target is accepted.

## Historical toy mapping-FEP: longer simulation settings

This is a separate software exercise. It does not use the new Voth model. The **file after `--config` controls that FEP run**.

| File | Purpose |
| --- | --- |
| `configs/trial_fep.json` | Legacy toy pilot: 11 windows, 500 equilibration and 4,000 production steps/window, seed101. |
| `configs/convergence_fep.json` | Legacy toy comparison: 21 windows, 1,000 equilibration and 8,000 production steps/window, seed101. |
| `configs/trial_diagnostics.json` | Legacy FEP bin/overlap checks; keep unchanged for comparisons. |
| `outputs/configs/fep.json`, if explicitly passed | Local settings; editing another file does not change that run. |

For longer legacy dynamics, increase `production_steps` and, where needed, `equilibration_steps`, per window and replica. `lambda_windows` adds intermediate mapping states unless `lambda_schedule` overrides it. `[101, 202]` requests two seeds. `sample_interval` changes saving frequency, not dynamics length. Keep validated `timestep_fs=0.5`; increasing timestep is not a free speed improvement.

```text
Time (ps) = windows × replicas × (equilibration + production steps) × timestep_fs / 1000
Frames = windows × replicas × production_steps / sample_interval
```

The legacy pilot requests 24.75 ps and 4,400 production records; the longer single-seed example 94.5 ps and 16,800. These counts do not describe the new coordinate scan or imply independent sample sizes/physical convergence. For complete optional commands see [the historical workflow](../../Water_Bond_EVB_Test/docs/LEGACY_MAPPING_WORKFLOW.md).

## Relation to the full Voth liquid-water model

The cluster backend has two states and no environment. It does not implement dynamic solvent-state search, the general exchange-charge/environment terms, or the complete bulk Hamiltonian. The short native periodic control is not a production transport calculation. There is no supported “longer Voth bulk OpenMM simulation” config in this repository yet. Water coefficients must not be transferred to MHETase.
