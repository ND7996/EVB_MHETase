# SN2 gas-vs-PME EVB validation

Validates the exact per-state PME EVB implementation by comparing the
**CH₃Cl + Cl⁻ identity SN2** reaction in gas phase vs a periodic PME box, following
the EVB tenet that the empirical parameters (α, H12) calibrated in one environment
transfer **unchanged** to another.

## Validation ladder

| Rung | What | Pass criterion |
|---|---|---|
| **0** | Symmetry self-consistency in PME (parameter-free) | `dG_rxn ≈ 0` and symmetric profile — directly stress-tests the per-state PME charges/exclusions/√λ |
| **1** | Gas-phase regression | gas `dG‡` reproduces the validated A6 gas result (≤ ~1.5 kcal/mol) — calibration anchor |
| **2** | Transferability + finite-size | gas-calibrated (α, H12) → PME `dG‡` vs experiment (~26.5 kcal/mol), converged across box sizes |

Rung 0 is the key first gate: locally the PME path was only validated on the
charge-degenerate water dimer (Δq = 0), so the state-specific-charge machinery is
first exercised here.

## Inputs that must land first (QM, MN5 `gp`)

From `/gpfs/projects/bsc72/mfloor/sn2_evb_qm` (job 41335592):
- **`morse_ccl`** → `qmbio.applications.morse_fit.fitter` → Morse JSON (`r0_nm`,
  `de_kj_mol`, `alpha_per_nm`) → `config.load_qm_overrides`.
- **`gas_profile`** → gas-phase reaction profile → calibrate `EVBHamiltonian.hij_kcal_mol`
  (α = 0 by symmetry) so Rung 1 reproduces the QM barrier.

Until then `config.MorseParams` / `EVBHamiltonian` hold placeholders (`# TODO(QM)`).

## Files

- `config.py` — single source of truth (paths, mapping, Morse, α/H12, sampling, box series).
- `build.py` — `build_for_mode(config, "gas" | "pme@<padding>")`; identical force surface, boundary is the only difference.
- `run_window.py` — one (mode, replica) → `run_mapping_fep_evb_profile` → profile JSON. **Cluster-side (GPU).**
- `analyze.py` — aggregate replicas, run the ladder (Rung 0/1/2), emit a verdict JSON.
- `generate_mn5_jobs.py` — MN5-ACC SLURM array (`bsc_calculations.mn5`, 1 replica/task, 20 cpus, 1 GPU).

## Workflow

```bash
# 0. (when QM lands) fit Morse, calibrate H12 -> a morse.json next to config.py
#    rsync outputs back from /gpfs/projects/bsc72/mfloor/sn2_evb_qm and:
#    python -m qmbio.applications.morse_fit.fitter --scan relaxed:morse_ccl ... --output morse.json

# 1. generate the GPU job array (local)
python generate_mn5_jobs.py --env-python /gpfs/.../envs/evbopenmm/bin/python \
    --qm-json morse.json --n-replicas 5

# 2. transfer + submit (MN5)
rsync -az tools/sn2_pme_validation marenostrum_transfer:/gpfs/projects/bsc72/mfloor/
ssh marenostrum_acc 'cd /gpfs/projects/bsc72/mfloor/sn2_pme_validation && sbatch run_validation.sh'

# 3. analyze (after runs complete; rsync profiles/ back)
python analyze.py --profile-dir profiles --out verdict.json
```

## Open verification points (flagged in code)

- `build.py`: the post-solvation reactive-force rebuild order is only exercised on
  the full SN2 system (OpenFF) — Rung 1 is the gate that confirms it.
- `analyze.py::_ground_state_profile`: confirm the EVB ground-state PMF key against
  the real `run_mapping_fep_evb_profile` output (placeholder lookup + diabatic-envelope fallback).
- Box-size series (`config.pme_box_paddings_nm`) targets the charged-system finite-size
  contribution to `dG‡`; widen if not converged.
