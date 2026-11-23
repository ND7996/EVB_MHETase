# SN2 transferability study — protocol

## 1. Objective

Demonstrate that EVBOpenMM, running end-to-end on OpenMM (GPU) without any
reliance on Q6 at runtime, reproduces the classic EVB result for the
identity SN2 reaction

```
Cl⁻ + CH₃Cl  ⇌  ClCH₃ + Cl⁻
```

across two test conditions:

1. **Gas phase** — fit the EVB parameters `H₁₂` and the diabatic offset `α`
   against the known gas-phase activation free energy.
2. **Aqueous phase** — apply the **same** `H₁₂` and `α` *without refitting*
   and compare the predicted aqueous activation free energy to the
   experimental value.

The gas→aqueous gap (~12 kcal/mol) is the canonical EVB solvent-effect
benchmark. Reproducing it with gas-fit parameters is the strongest
transferability test we have access to.

Secondary objective: compare two parameter lanes for the same solute to
characterise the sensitivity of the transferability result to force-field
choice.

## 2. Reference values

| Quantity                         | Value (kcal/mol) | Source |
|----------------------------------|-----------------:|--------|
| ΔG‡, gas phase                   | **13.9**         | Chandrasekhar, Smith & Jorgensen, *JACS* 1985 |
| ΔG₀, gas phase (symmetric)       | **0.0**          | Identity reaction |
| ΔG‡, aqueous                     | **26.6**         | Albery & Kreevoy (experimental); Chandrasekhar (computational 26.3) |
| ΔΔG‡ (aqueous − gas)             | **~12**          | Above |

These are the fit target (gas) and the held-out validation target (aqueous).

## 3. System and force-field baseline

- **Solute**: 2-state EVB (reactant: Cl⁻ + CH₃Cl, product: ClCH₃ + Cl⁻).
- **Environments**:
  - *Gas*: reactive system only, no solvent.
  - *Aqueous*: SCAAS spherical boundary, 25 Å sphere (~14 Å radius of
    mobile region).
- **EVB engine semantics**: Q6-parity by construction. The reactive
  soft-pair on forming/breaking C–Cl bonds uses Q6's binary-accurate
  Buckingham + Coulomb form with the per-atom `(C, a)` values from
  `ccl_cl.fep` (`C: 91.0 kcal/mol, 2.5 /Å`; `Cl: 90.0 kcal/mol, 2.5 /Å`).
  This is unconditional — the FF-baseline choice below only governs the
  bonded and non-reactive non-bonded layer.
- **Force-field baseline**: OpenFF 2.2.0 for the current campaign (only
  source we have wired up). The TIP3P-FB water model is used.
- **Future force-field axis (deferred)**: a parallel run with an
  alternative parameterisation (OPLS via Antechamber, or direct import of
  Q6 `.fep` parameters) is the obvious next-step study, but is parked
  until that pipeline exists. The current study answers the
  gas-→-aqueous transferability question for one baseline FF.

Q6 itself is **not** used at runtime; the parity-validated EVB layer of
EVBOpenMM matches Q6's binary semantics independently.

## 4. Phase 0 — convergence and reproducibility sweeps

The EVB literature (Purg & Kamerlin, *Methods in Enzymology* 2018 §5.1)
recommends four sweeps before production. Each sweep should be run *once*
on the aqueous cell (the tighter convergence criterion) using the
`q6_legacy` lane, with only 5 replicas per point (N=5 is enough to see the
plateau):

| Sweep | Control knob            | Scan values                  | Target                 |
|-------|-------------------------|------------------------------|------------------------|
| A     | Sampling time / λ window| 1, 10, 50, 100, 300 ps       | Pick plateau           |
| B     | Equilibration time      | 0.5, 2, 10, 20 ns            | Pick plateau           |
| C     | Position-restraint k    | 0.1, 0.5, 1.0, 3.0 kcal/mol/Å² on reactive atoms | Smallest still stable |
| D     | Number of replicas      | N = 5..50                    | Set by SEM target      |

Sweep D is not a separate simulation — rerun the same aqueous-cell analysis
with different replica subsets via `sem_vs_replicate_count`, plotting SEM
as a function of N and taking the N at which SEM meets the target
precision (0.3 kcal/mol is a reasonable default for a symmetric identity
reaction).

The chosen `(t_sample, t_equil, k_restraint)` from the plateaux becomes
the Phase-1 production protocol for **both** lanes.

Plot helpers: `plot_convergence_sweep`, `plot_sem_vs_replicate_count`.

## 5. Phase 1 — production

For each `(environment, parameter_lane)` cell in the 2×2 matrix:

- **λ windows**: 51 equally spaced, λ ∈ [0, 1], both forward and reverse
  (see Purg & Kamerlin §3.4.1).
- **Production length per window**: from Phase 0 sweep A. Rule of thumb
  floor: 100 ps.
- **Equilibration length**: from Phase 0 sweep B. Rule of thumb floor: 10 ns.
- **Position restraint on reactive atoms**: from Phase 0 sweep C. Rule of
  thumb floor: 0.5 kcal/mol/Å².
- **Replicas**: N from Phase 0 sweep D. Rule of thumb: 20–30. For
  Arrhenius-grade precision the literature recommends ≥100 (out of scope
  for this study).

Each replica writes per-window sample records suitable for our existing
`analyze_evb_profile_records` analyzer.

## 6. Phase 2 — analysis pipeline

All downstream analysis runs in a Jupyter notebook driven by
`CampaignAnalyzer`. The skeleton is committed at
`docs/tutorials/sn2_analysis_walkthrough.ipynb`; replace the synthetic
`build_synthetic_sn2_campaign(...)` call with a loader for the real
campaign outputs.

Fit on gas, transfer to aqueous:

1. Fit `H₁₂` and `α` on the gas/`<lane>` cell via
   `fit_evb_parameters_nstate` with
   `coupling_pattern=[("reactant", "product")]`, targets
   `ΔG‡ = 13.9` and `ΔG₀ = 0.0`. This is Q-style (Zwanzig FEP + umbrella
   weight-averaging, no MBAR/BAR). Repeat per lane.
2. Apply the fitted `(H₁₂, α)` as `coupling_matrix_kcal_mol` and
   `diabatic_offsets_kcal_mol` to `analyze_evb_profile_records` for every
   aqueous replica of the same lane. **No refit.**
3. Report the mean aqueous ΔG‡ + SEM per lane.
4. Report ΔΔG‡ (aqueous − gas) per lane and compare to the 12 kcal/mol
   experimental reference.

Per-replica health checks: run `render_diagnostic_grid` on every replica.
The literature rule of thumb is σ(ΔG‡) < 1 kcal/mol across replicas;
cells that fail this will be flagged and reviewed before reporting.

## 7. Expected outputs (figure list for the paper/tutorial)

All panels are produced by the helpers in `evbopenmm.analysis` with no
extra plotting code.

| Figure         | Helper                                  | Content |
|----------------|-----------------------------------------|---------|
| Phase 0 — A/B/C| `plot_convergence_sweep`                | ΔG‡ vs each control knob, 3 panels |
| Phase 0 — D    | `plot_sem_vs_replicate_count`           | SEM vs N, with c/√N reference |
| Phase 1 — overlay | `plot_replica_profile_overlay`       | 2×2 grid, one panel per cell |
| Phase 1 — grid    | `render_diagnostic_grid`             | One 5-panel grid per replica (spot check) |
| Phase 2 — transferability | table + scatter              | ΔG‡_calc vs ΔG‡_exp, per lane, per env |

## 8. Cost estimate (order-of-magnitude)

Using `t_sample = 100 ps` per window, 51 windows, 30 replicas, 2 lanes, 2
environments:

- Per-replica per-cell production: 51 × 100 ps = 5.1 ns.
- Per cell: 30 × 5.1 ns = 153 ns.
- Across cells: 4 × 153 ns = **~620 ns total** of production sampling.

Gas-phase simulations are trivially small. Aqueous cells dominate cost;
with ~3000 waters in a 25 Å sphere, 100 ps on an A100 takes a few minutes
per window. Order of magnitude: single-digit days of wall time on a
modest GPU allocation once the sweeps have fixed the protocol.

## 9. Open items

- **Transferability-prediction convenience method** on
  `CampaignAnalyzer` — the current functional API is sufficient but
  verbose. Add `campaign.transferability_predict(fit_env, target_env, lane, ...)`
  once we've done it by hand once and know the right signature.
- **Filesystem loader** — `CampaignAnalyzer.from_directory(path)` for the
  agreed `env_{…}/params_{…}/rep_NNN/` layout. Scope depends on what
  serialisation format the engine's per-replica output actually uses.
- **Arrhenius temperature scan** — out of scope; revisit if the SN2 result
  opens questions about entropy/enthalpy decomposition that the paper
  suggests need ≥100 replicas per temperature.
