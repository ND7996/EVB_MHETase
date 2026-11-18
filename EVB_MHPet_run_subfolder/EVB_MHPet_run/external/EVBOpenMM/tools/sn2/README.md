# SN2 transferability study — simulation pipeline

Operational scripts for the Cl⁻ + CH₃Cl identity SN2 study described in
[`docs/sn2_transferability_study.md`](../../docs/sn2_transferability_study.md).

The cluster runs on **MareNostrum-5 ACC** via
[`bsc_calculations`](https://pypi.org/project/bsc-calculations/)'s
`mn5.jobArrays` helper. The cluster-side replicas use **only OpenMM +
EVBOpenMM** at runtime — no openff-toolkit / rdkit / openmmforcefields
dependency — by loading a **PreparedBundle** built once locally on a
machine that has the openff stack.

## Architecture note (Q6-parity default)

Since the engine refactor, **the EVB build always behaves like Q6**: the
Q6-binary-accurate reactive soft-pair on forming/breaking bonds is part
of the base `EVBSystem.__init__` whenever the system has reactive pairs.
The choice of force field (currently OpenFF) only governs the bonded and
non-reactive non-bonded baseline; the EVB layer is parity-fixed. As a
result the SN2 study currently runs with a single FF lane (OpenFF) until a
second baseline (OPLS via Antechamber, Q6 .fep import, etc.) is wired in.

| File | Purpose |
|------|---------|
| `prepare_sn2_bundle.py` | **Run locally, once.** Parameterises CH₃Cl + Cl⁻ via openff and emits a PreparedBundle (gas + aqueous variants). Bakes the SN2 `(C, Cl)` Q6 soft-pair values from `ccl_cl.fep`. |
| `build_sn2_system.py` | Direct-build helper for ad-hoc local runs (not used by the cluster pipeline). Holds the canonical SN2 atom mapping + Q6 soft-pair parameters as constants. |
| `run_sn2_replica.py` | Leaf script: loads a bundle, runs one replica of `run_mapping_fep_evb_profile`, writes `analysis.pkl` + CSVs. |
| `_orchestrator.py` | Shared replica-spec builder + `bsc_calculations` submission wrapper. |
| `phase0_sweeps.py` | Writes three Slurm scripts (sweeps A/B/C) on the aqueous cell. |
| `phase1_production.py` | Writes one Slurm script covering the gas + aqueous environments. |

## Inputs

The SN2 PDBs / SDFs ship with the repo at
`tutorials/scaas_mapping_fep/ch3cl_cl_evb_scaas_mapping_fep_walkthrough/inputs/`
and are referenced by `prepare_sn2_bundle.py` and `build_sn2_system.py`.

## Cells

| Axis | Values |
|------|--------|
| Environment | `gas` (no solvation) and `aqueous` (SCAAS sphere, 25 Å default, polarisation + charge-correction on) |
| Force field baseline | OpenFF 2.2.0 only (deferred axis: OPLS / antechamber / Q6 .fep import) |

The Q6 soft-pair on reactive C–Cl pairs uses Q6's `ccl_cl.fep` per-atom
values `(C: 91.0 kcal/mol, 2.5 /Å)`, `(Cl: 90.0 kcal/mol, 2.5 /Å)` — see
`build_sn2_system.SN2_Q6_SOFTPAIR_PARAMETERS`. These are passed through
`EVBPreparation` and re-applied at runtime via `EVBSystem.from_prepared_bundle(..., q6_softpair_parameters_by_atom_type=...)`.

## Workflow

### 0. Build the bundle locally (once, with openff)

```bash
# On a machine that has openff-toolkit + rdkit + openmmforcefields:
python tools/sn2/prepare_sn2_bundle.py \
    --output-dir ./sn2_bundle \
    --sphere-radius-angstrom 25.0
```

Produces:

```
sn2_bundle/
  gas/
    parameter_bundle.json
    states/{reactant,product}/{prepared.pdb,state_system.xml,metadata.json}
  aqueous/
    parameter_bundle.json
    scaas_metadata.json
    states/{reactant,product}/{prepared.pdb,state_system.xml,metadata.json}
```

### 1. Ship to MN5

```bash
rsync -avz sn2_bundle/ marenostrum_transfer:/gpfs/projects/bsc72/mfloor/EVBOpenMM/sn2/bundle/
```

### 2. Generate Phase-0 Slurm scripts (on an MN5 login node)

```bash
cd /gpfs/projects/bsc72/mfloor/repos/EVBOpenMM
python tools/sn2/phase0_sweeps.py \
    --output-root outputs/sn2/phase0 \
    --bundle-root /gpfs/projects/bsc72/mfloor/EVBOpenMM/sn2/bundle \
    --partition acc_bscls --time-hours 24

sbatch phase0_sweep_A.sh   # 25 jobs — sampling time sweep
sbatch phase0_sweep_B.sh   # 20 jobs — equilibration length sweep
sbatch phase0_sweep_C.sh   # 20 jobs — restraint k sweep
```

Sweep D (replica count for SEM target) is analysis-only and reuses the
Phase-1 output pool via `evbopenmm.analysis.sem_vs_replicate_count`.

### 3. Phase-1 production

```bash
python tools/sn2/phase1_production.py \
    --output-root outputs/sn2/phase1 \
    --bundle-root /gpfs/projects/bsc72/mfloor/EVBOpenMM/sn2/bundle \
    --n-replicas 30 \
    --partition acc_bscls --time-hours 48 \
    --hij-kcal-mol 5.0 --alpha-kcal-mol 0.0

sbatch phase1_production.sh   # 2×N = 60 replicas
```

`(alpha, H12)` is a single choice used across both environments — the
transferability claim is that gas-fit parameters predict aqueous without
refitting.

## Output layout

Per replica (`run_dir`):

```
analysis.pkl             # full analysis dict (input to CampaignAnalyzer)
summary.json             # dG_dagger, dG_0, warnings
build_metadata.json      # environment, sphere geometry, solvent count, bundle path
run_config.json          # every CLI knob used for the replica
fep_windows.csv          # engine output, per-window forward/reverse
fep_edges.csv            # engine output, per-edge Zwanzig
umbrella_profile.csv     # engine output, umbrella-weighted PMF per bin
evb_profile.csv          # engine output, mixed ground-state profile
evb_thermochemistry.txt  # engine summary
coordinates.dcd          # optional, only if --coord-interval-ps was passed
```

Phase-0 tree:

```
<output-root>/sweep_A_sampling/sweep_production-steps_{value}/rep_{NNN}/
<output-root>/sweep_B_equilibration/...
<output-root>/sweep_C_restraint_k/...
```

Phase-1 tree:

```
<output-root>/env_{gas|aqueous}/rep_{NNN}/
```

## Analysis

After all replicas complete, load each `analysis.pkl` into a
`CampaignAnalyzer` (see `docs/tutorials/sn2_analysis_walkthrough.ipynb` for
the full post-processing pipeline). Phase-0 sweep plots come from
`evbopenmm.analysis.plot_convergence_sweep` and
`evbopenmm.analysis.plot_sem_vs_replicate_count`.
