# Short WT settings

Edit `WT_OpenMM_Start/amber_lane/configs/wt_short.json`.

| Setting | Default | Change |
| --- | --- | --- |
| `steps` | 2000 | 1 ps at 0.5 fs; 20,000 gives 10 ps. Longer is not automatically equilibrated. |
| `timestep_fs` | 0.5 | Keep initially. Runner rejects values above 0.5 fs. |
| `temperature_kelvin` | 300 | Bath temperature, not a reaction target. |
| `friction_per_ps` | 5 | Langevin thermostat friction. |
| `minimize_max_iterations` | 200 | Bounded PME minimization budget; inspect forces before increasing/releasing restraints. |
| `minimize_tolerance_kj_mol_nm` | 10 | OpenMM minimizer tolerance; iteration cap may stop before meeting it. |
| `restraint_k_kj_mol_nm2` | 1000 | Protein/ligand heavy-atom positional restraint; remains active throughout. |
| `report_interval` | 100 | CSV/DCD and finite-state check interval. |
| `checkpoint_interval` | 100 | Checkpoint reporter interval; extra checkpoints saved at checked chunks. |
| `platform` / `cpu_threads` | CPU / 2 | Portable default; use `--platform CUDA` for a verified GPU setup. |
| `seed` | 1001 | R seed; P uses seed + 1. One run is not a replica study. |

Use `--steps 20 --minimize-iterations 20` for an initial benchmark. Approximate MD time is `steps × md_seconds_per_step`; minimization, initialization, reporting and output add overhead. NVT keeps the supplied box fixed. No pressure relaxation, restraint release, reaction sampling or free-energy analysis is performed.

All generated files belong under `WT_OpenMM_Start/runs/`, excluded from Git. Inputs are compressed; the runner reads them directly without a decompression command.

For the **separate provisional reactive mapping test**, edit `WT_OpenMM_Start/amber_lane/configs/evb_trial.json`: `lambda_schedule`, `equilibration_steps`, `production_steps`, `sample_interval` and `minimize_iterations`. The default three-window test is only 0.0225 ps. Do not change classical `wt_short.json` expecting it to control the EVB run.
