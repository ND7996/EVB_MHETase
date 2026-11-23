# Direct adiabatic EVB ground-state dynamics — implementation plan

Roadmap reference: `docs/evbopenmm_development_plan.md` §Theme 7. This document
is the concrete plan for that theme.

## 1. Objective

Add a runtime mode that propagates MD **directly on the adiabatic EVB
ground-state surface** $E_-(x)$, not on a single diabatic state and not on the
linear mapping potential $V_\lambda$.

Scope is intentionally narrow:

- two-state EVB only (defer N≥3 until needed);
- both **constant** and **Gaussian-in-gap** off-diagonal coupling supported
  from the start (a single closed-form integrator covers both);
- gas phase first, then aqueous (SCAAS);
- mapping-FEP workflows remain unchanged — adiabatic dynamics are a separate
  execution mode.

## 2. Math

The 2×2 EVB Hamiltonian with diagonal entries $H_{ii} = V_i + \Delta_i$ and
off-diagonal $H_{12}$ has lower eigenvalue

$$
E_-(x) = \tfrac{1}{2}\,(H_{11} + H_{22}) - \tfrac{1}{2}\,R, \qquad
R = \sqrt{(H_{22}-H_{11})^2 + 4 H_{12}^2}.
$$

Let $D \equiv H_{22} - H_{11} = (V_2+\Delta_2) - (V_1+\Delta_1)$ (the adjusted
gap) and $c_i^2$ be the squared amplitudes of the lower eigenstate:

$$
c_1^2 = \tfrac{1}{2}(1 + D/R), \qquad c_2^2 = \tfrac{1}{2}(1 - D/R).
$$

By Hellmann–Feynman applied to a parametric Hamiltonian (with $H_{12}$
allowed to depend on geometry through $D$):

$$
\nabla E_- = c_1^2 \nabla V_1 + c_2^2 \nabla V_2 - \frac{2 H_{12}}{R}\,\nabla H_{12}.
$$

For Gaussian-in-gap coupling, $H_{12}(D) = A\,e^{-\mu D^2}$, so
$\nabla H_{12} = -2\mu D\, H_{12}\,(\nabla V_2 - \nabla V_1)$, and the force
on the adiabatic surface reduces to a **linear mix of the diabatic
gradients** with weights

$$
w_1 = c_1^2 - \beta, \qquad
w_2 = c_2^2 + \beta, \qquad
\beta = \frac{4\mu D\,H_{12}^2}{R}.
$$

Note $w_1 + w_2 = 1$ holds, so universal (state-independent) force terms
contribute with weight 1. Setting $\mu = 0$ recovers the constant-coupling
case ($\beta = 0$, $w_i = c_i^2$). One integrator covers both regimes.

This linear-mix structure is what makes the implementation tractable inside
an OpenMM `CustomIntegrator`: per-DOF force is a globals-weighted sum of
per-force-group forces.

## 3. Force-group decomposition

The current scaffold already carries per-state and shared force-group
metadata (`forces/groups.py:12`). For adiabatic mode we classify groups into
three buckets and disable the per-state $\lambda$ gating ($\lambda_1 = \lambda_2 = 1$):

| Bucket | Contents | Inside CustomIntegrator |
|---|---|---|
| `U` | shared bonded terms, water–water nonbonded, common nonbonded core, SCAAS sphere + polarisation | `fU`, `energyU` |
| `S1` | state-1-only bonded, state-1 nonbonded delta, reactive Q6/soft-pair when bonded in state 1 | `fS1`, `energyS1` |
| `S2` | mirror of S1 for state 2 | `fS2`, `energyS2` |

Then $V_1 = E_U + E_{S1}$, $V_2 = E_U + E_{S2}$, and the integrator pulls
`f0..f2` / `energy0..energy2` per step via the bitmasks.

## 4. SHAKE / constraints

`forces/scaffold.py:53` already adds **only the intersection** of constraints
that exist in both reference state systems with matching distance:

- constrained: C–H in CH₃Cl, water O–H (when `rigidWater=True`);
- not constrained: the reactive C–Cl bond (only bonded in one state).

This is exactly the policy adiabatic dynamics need. CustomIntegrator simply
calls `addConstrainPositions()` and `addConstrainVelocities()` after each
Verlet step. No new constraint logic.

## 5. CustomIntegrator design

Velocity-Verlet skeleton with on-the-fly mixing (Langevin-Middle is a small
generalisation):

```
# globals: A_kj, mu_per_kj2, alpha_kj  (alpha_kj = Δ2 − Δ1)
addComputeGlobal("dV",    "energyS2 - energyS1 + alpha_kj")
addComputeGlobal("H12",   "A_kj * exp(-mu_per_kj2 * dV*dV)")
addComputeGlobal("denom", "sqrt(dV*dV + 4*H12*H12)")
addComputeGlobal("c1sq",  "0.5*(1 + dV/denom)")
addComputeGlobal("c2sq",  "0.5*(1 - dV/denom)")
addComputeGlobal("beta",  "4*mu_per_kj2*dV*H12*H12/denom")   # 0 when mu=0
addComputeGlobal("w1",    "c1sq - beta")
addComputeGlobal("w2",    "c2sq + beta")
addComputePerDof("fadia", "fU + w1*fS1 + w2*fS2")
# velocity-Verlet step using fadia, then constrain positions and velocities
```

OpenMM's `CustomIntegrator` exposes per-group force/energy as `fN` /
`energyN` for group index `N`; the bitmasks are baked in at integrator
construction time.

Default timestep: **0.5 fs**. Larger steps validated empirically in A4.

## 6. Public API

**New: `src/evbopenmm/sampling/adiabatic.py`**

- `class AdiabaticGroundStateIntegrator` — factory for a configured
  `CustomIntegrator`. Two flavours: `nve(...)` and `langevin_middle(...)`.
- `class AdiabaticReporter` — emits `(t_ps, V1, V2, dV, E_minus, c1sq, c2sq, H12_eff)`
  per `report_interval_ps`.

**Edits: `src/evbopenmm/system.py`**

- `_adiabatic_force_group_masks() -> tuple[int, int, int]` — inspects
  `_force_group_definitions`, returns `(U_mask, S1_mask, S2_mask)`. Asserts
  two-state.
- `run_adiabatic_md(...)` — orchestrates: build integrator, set
  $\lambda_1 = \lambda_2 = 1$, optional minimise, optional SCAAS attach,
  attach DCD + adiabatic reporters, run. Returns a result dict.
- `evb_ground_state_force_check(positions)` — diagnostic: analytic adiabatic
  force vs. finite-difference gradient of $E_-$. Used in tests.

No prepare/bundle changes. Adiabatic mode reuses existing prepared bundles.

## 7. Test plan (`tests/test_adiabatic_*.py`)

| Test | Acceptance |
|---|---|
| `test_adiabatic_force_group_partition` | Mask helper returns disjoint, exhaustive groups for two-state SN2; sum of group energies equals total potential energy. |
| `test_adiabatic_energy_matches_closed_form` | `E_-` from per-step computation agrees with `evb_ground_state_energy_kj_mol` and `evb_ground_state_energy_gaussian_coupling_nstate_kj_mol` across a sweep of $D$ and $H_{12}$. |
| `test_adiabatic_force_finite_difference` | Analytic adiabatic force matches finite-difference gradient of $E_-$ on random configurations (gas + small solvent). |
| `test_adiabatic_reduces_to_diabatic_at_zero_coupling` | At $A = 0$ and starting far from the crossing, adiabatic trajectory matches indicator-lambda diabatic trajectory with the same seed. |
| `test_adiabatic_nve_energy_drift` | Total-energy drift below tolerance over 10 ps NVE on SN2 gas. Sweeps 0.5 / 1.0 / 2.0 fs. |

All tests reuse existing SN2 prepared-bundle fixtures — no new chemistry-stack
setup.

## 8. Validation experiment

Cl⁻ + CH₃Cl, gas phase, with $H_{12}$ and $\alpha$ from the closed C29/SN2
fit. Run direct adiabatic Langevin MD with umbrella sampling on $\Delta V$.
Reconstruct $\Delta G^\ddagger$ and $\Delta G^0$ via WHAM/MBAR on the umbrella
windows. Compare against the mapping-FEP estimate from
`run_mapping_fep_evb_profile`. Agreement within statistical error is the
science-level acceptance criterion. Output lands as
`docs/sn2_adiabatic_validation.md`.

## 9. Phasing (stacked PRs)

| PR | Scope |
|---|---|
| **A1** | `_adiabatic_force_group_masks` helper (U / S1 / S2 bitmasks from `_force_group_definitions`); two-state assertion; partition test. |
| **A2** | `AdiabaticGroundStateIntegrator` (NVE + Langevin-Middle) with constant + Gaussian coupling from the start (`A_kj`, `mu_per_kj2`, `alpha_kj` globals); closed-form parity tests; finite-difference force test. |
| **A3** | `EVBSystem.run_adiabatic_md(...)` + `AdiabaticReporter`; indicator-diabatic parity at $A = 0$. |
| **A4** | NVE energy-drift sweep (0.5 / 1.0 / 2.0 fs) on SN2 gas-phase; documents recommended default. |
| **A5** | SCAAS compatibility: verify sphere/polarisation forces classify as universal; aqueous adiabatic smoke run. |
| **A6** | Validation experiment: gas-phase SN2 $\Delta G^\ddagger$ from adiabatic + umbrella vs. mapping-FEP; lands `docs/sn2_adiabatic_validation.md`. |

A1–A4 are the engine. A5 brings aqueous online. A6 is the science deliverable.

## 10. Out of scope

- N-state ($N \geq 3$) ground-state dynamics. The eigenvalue is no longer
  closed form, and `np.linalg.eigh` cannot run inside a `CustomIntegrator`.
  Defer until there is a concrete N-state target.
- Excited-state EVB dynamics ($E_+$). Not on roadmap.
- Time-dependent (non-Gaussian) coupling forms beyond the constant /
  Gaussian-in-gap pair already handled by the analytic helpers in
  `analysis/energetics.py`.
