# Current lab-route settings

Edit `WT_OpenMM_Start/templates/lab_amber_short.json`.

| Setting | Default | Meaning |
|---|---:|---|
| steps |200|0.05 ps at 0.25 fs;4000 steps = 1 ps|
| timestep_fs |0.25|Conservative limit enforced for these flexible-water initialization candidates|
| minimize_max_iterations |200|Bounded minimization; inspect convergence and residual forces|
| minimize_tolerance_kj_mol_nm |50|Iteration cap may stop before this tolerance|
| report_interval |20|DCD/energy reporting interval in steps|
| temperature_kelvin |300|Langevin bath temperature|
| friction_per_ps |5|Langevin friction|
| restraint_k_kj_mol_nm2 |1000|Heavy-solute restraints remain active|
| platform / cpu_threads |CPU /1|Use an installed, validated OpenMM platform|
| seed |1101|R; P uses seed + 100|

Outputs are independent initialized checks, not checkpoint continuations. Repeating into an existing state output directory stops to preserve files. Build a new preparation directory for a fresh run. Increase duration only after reviewing calcium/protonation, minimization, geometry and stability. These settings control classical endpoint MD; they do not enable reactive EVB/FEP.

For cluster resources, a SLURM GPU pilot, duration examples and current restart limitations, see [the MHETase cluster guide](../../WT_OpenMM_Start/cluster/README.md). A longer classical endpoint run does not supply the missing reactive EVB/FEP model.
