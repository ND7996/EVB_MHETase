# Which file controls which calculation?

All commands run from `Water_Bond_EVB_Test` with the environment active.

## Current staged Voth model

The default command style is `python scripts/water_protocol.py --mode prepare/relax/fep/diagnose/fit/profile` (choose one mode per command). Use `--run` for relaxation, dynamics and fitting, and `--open` for the profile.

| File | Controls |
| --- | --- |
| `configs/voth_fep.json` | Current Voth windows, MD lengths, seed(s), temperature/timestep, fixed-framework settings and PMF screens. |
| `configs/voth_fit.json` | Amplitude/common-origin optimizer starts for native-reference fitting. No target barrier. |
| `inputs/voth_msevb32_cluster_parameters.json` | Native source coefficients and units. |
| `configs/voth_water_scan.json` | Optional standalone relaxed potential scan only; no MD time. |

For longer Voth MD, increase `production_steps` (default8,000/window) and `equilibration_steps` (default1,000/window). `lambda_windows=21` adds intermediate mappings unless `lambda_schedule` overrides it. `replica_seeds=[101,202]` adds an independent seed. Smaller `sample_interval` records more correlated frames without adding dynamics. Keep `timestep_fs=0.25` until another setting is checked.

```text
Total integration (ps) = windows × seeds × (equilibration + production steps) × timestep_fs / 1000
Production records = windows × seeds × production_steps / sample_interval
```

The default requests 47.25 ps and 16,800 records for one seed. `freeze_spectators=true` fixes the native-geometry spectator framework; O positions are fixed at `oo_distance_nm=0.27`. Only H2 moves. This conditional cluster is not full bulk water. Changing those physical constraints requires fresh preparation/relaxation and reassessment of native state closure.

`mapping_coupling_bias_scale=1` adds the recorded coupling-assisted sampling bias, which MBAR removes when estimating the real variable-coupling target. The declared finite-cluster wall is included in both potentials; it was inactive in the pilot. Do not change sampling equations or target coefficients just to lower a barrier.

Fit starts default to amplitude magnitudes `[5,10,15,25,35]` crossed with common origins `[-5,0,5]`: 15 combinations. Their objective is native reference energy agreement. The relative state offset remains zero; held-out energies/forces are not used for selecting/tuning starts. All starts should recover the same native model, not different preferred physical barriers.

The static `run_voth_water.py` command still uses `configs/voth_water_scan.json` (odd OO/delta grids, minimizer settings and inactive spectator bounds). It yields potential slices and must not be confused with the staged sampled PMF.

## Retired toy settings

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

The Voth backend has two states and no solvent environment. The staged default additionally fixes the spectator framework. It does not implement dynamic solvent-state search, the general exchange-charge/environment terms, or the complete bulk Hamiltonian. The short native periodic control is not a production transport calculation. There is no supported “longer Voth bulk OpenMM simulation” config in this repository yet. Water coefficients must not be transferred to MHETase.
