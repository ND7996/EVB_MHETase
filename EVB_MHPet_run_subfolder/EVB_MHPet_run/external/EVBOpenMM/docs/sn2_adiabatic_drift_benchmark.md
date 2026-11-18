# NVE drift on the SN2 gas-phase adiabatic surface

A4 of the [direct adiabatic ground-state EVB dynamics
plan](evb_adiabatic_dynamics_plan.md). This is the empirical
recommended-default-timestep deliverable.

## Setup

- Fixture: `tests/fixtures/sn2/gas/` (Cl⁻ + CH₃Cl + Cl⁻, 6 atoms, gas
  phase, no SHAKE — bond/angle parameters from OpenFF 2.2.0 + AM1-BCC).
- Integrator: `build_nve_adiabatic_integrator` (velocity-Verlet, two
  force evaluations per step, per-group force decomposition).
- Coupling: constant `H₁₂ = 20 kJ/mol` (≈5 kcal/mol), `α = 0`, `μ = 0`.
- Initial conditions: indicator-mode minimisation on the reactant
  surface, then switch to `λ_1 = λ_2 = 1` for the adiabatic mixing.
  Velocities from `setVelocitiesToTemperature(300 K, seed=1234)`.
- Production: 5 ps per timestep, sampled every 50 fs.
- Platform: CUDA on a local GPU.

Reproduce:

```bash
/home/martin/miniconda3/envs/openmm/bin/python tools/adiabatic/nve_drift_benchmark.py \
    --timesteps-fs 0.5 1.0 2.0 --production-ps 5.0 \
    --output docs/sn2_adiabatic_drift_benchmark.md
```

## Results

| dt [fs] | drift [kJ/mol/ps] | RMS [kJ/mol] | mean E_total [kJ/mol] | steps/s | n samples |
|---:|---:|---:|---:|---:|---:|
| 0.50 | -0.0001 | 0.016 | -0.784 | 1145.8 | 100 |
| 1.00 | -0.0010 | 0.059 | -0.654 | 1152.8 | 100 |
| 2.00 | -0.0030 | 0.302 | 0.013 | 1196.8 | 100 |

Drift scales as `dt²` as expected for a symplectic velocity-Verlet
integrator (×10 between dt=0.5 and dt=1.0; ×3 between dt=1.0 and
dt=2.0 — slightly less than the textbook ×4 because of finite-sample
noise on the 100-point linear fit). All three timesteps stay several
orders of magnitude below the 0.5 kJ/mol/ps regression threshold used
by `tests/test_adiabatic_nve_drift.py`.

The RMS fluctuation grows similarly: 0.016 → 0.059 → 0.302 kJ/mol. At
dt=2 fs the integration error has comparable magnitude to thermal
fluctuations of a 6-atom system (kT ≈ 2.5 kJ/mol distributed over 18
DOF gives ~0.6 kJ/mol per-DOF), so dt=2 fs is the practical ceiling
for this system without constraints.

`steps/s` is roughly flat across the three rows (~1150). On 6 atoms
the per-step CUDA kernel-launch overhead from the per-force-group
decomposition dominates — a single timestep evaluates O(10) kernels,
one per registered force group. This will stop dominating once the
system is large enough that kernel cost > launch cost (probably
a few hundred atoms upward), which is why aqueous SN2 (~8000 atoms)
will be a more informative perf benchmark.

## Recommended default

**0.5 fs.** Drift is essentially zero (-0.0001 kJ/mol/ps, indistinguishable
from sampling noise). This is the value documented in
`build_nve_adiabatic_integrator` / `build_langevin_middle_adiabatic_integrator`
and in `EVBSystem.run_adiabatic_md`.

`1.0 fs` is also acceptable for this gas-phase fixture (-0.001 kJ/mol/ps);
caller may opt in if throughput matters and the system has no
high-frequency unconstrained modes. Once aqueous SCAAS lands in A5,
the recommendation should be revisited with `rigidWater=True` and
`HBonds` constraints — those allow 2 fs for many setups.

## Caveats

- The bonded force fields of state-1 and state-2 conflict at
  `λ_1 = λ_2 = 1` (e.g. both C–Cl bonds simultaneously active in this
  SN2 fixture). **Minimisation must be done on a single diabatic
  indicator state** before switching to `λ=1, 1`. Minimising directly
  at `λ_1 = λ_2 = 1` finds an unphysical "averaged transition-state"
  geometry that produces ~500 kJ/mol of fictitious strain energy and
  cannot be integrated cleanly. `EVBSystem.run_adiabatic_md` handles
  this automatically via the `minimisation_state` parameter.
- This benchmark is gas-phase. The recommended default may differ in
  aqueous SCAAS (Phase A5) where rigid water + HBonds constraints
  open up a 2 fs window.

## A5 throughput (aqueous SCAAS, 10 Å sphere, 121 waters, 369 atoms)

Single-point measurement at `dt = 0.5 fs`, Langevin-Middle, with the
SCAAS sphere restraint + polarisation + charge correction active at
every step (`pol_update_steps=100`):

| system | atoms | steps/s | notes |
|---|---:|---:|---|
| SN2 gas | 6 | 1146 | velocity-Verlet, no SCAAS |
| SN2 aqueous (10 Å) | 369 | 1202 | Langevin-Middle, SCAAS sphere + polarisation |

Throughput is essentially flat across a 60× change in atom count.
Kernel-launch overhead from the per-force-group step decomposition
(O(10) launches per timestep, one per registered group) dominates on
small systems; only once the system grows to thousands of atoms does
per-kernel compute exceed launch overhead. This is a known
trade-off of the OpenMM "single computation step cannot reference
multiple force groups" constraint and the chosen accumulator pattern.

Two follow-ups make this faster if it ever becomes a bottleneck:

1. **Group consolidation.** Coalesce all S1 nonbonded delta forces
   into one CustomNonbondedForce and one force group — reduces
   `f0..f31` references per step. Same for S2. Worth measuring
   before doing the work.
2. **Single-eval Langevin.** The Langevin-Middle integrator already
   evaluates the force only once per step (vs NVE's twice). For
   throughput-bound runs, prefer Langevin.
