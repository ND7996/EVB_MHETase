# SCAAS Publication-Proof Validation Plan

## Status snapshot (2026-04-13)

The operational regression validation is **closed** at Campaign 24
(`friction_ps=5.0`, `polarisation_force_kcal_mol_rad2=5.0`, `radial_wall_type=q6_morse`).
All 15 checks across three test cases pass with no soft-fails.

This document defines the additional validation required to support a
peer-reviewed publication of the OpenMM SCAAS implementation.

## Validated parameter set

| Parameter | Value |
|-----------|-------|
| `radial_wall_type` | `q6_morse` |
| `radial_force_kcal_mol_a2` | 60.0 |
| `polarisation_force_kcal_mol_rad2` | 5.0 |
| `pol_update_steps` | 100 |
| `friction_ps` (Langevin γ) | 5.0 ps⁻¹ |
| `timestep_fs` | 1.0 |
| Water model | TIP3P |

Note: `polarisation_force_kcal_mol_rad2=5.0` differs from Q6's default of 20.0.
The difference arises because OpenMM applies the polarisation restraint
continuously at every step, whereas Q6 applies it in discrete Berendsen update
bursts. The value 5.0 was validated empirically and produces correct bulk
structure and temperature.

---

## Level 1 — Extended bulk thermodynamics (Campaign 25)

**Goal:** Demonstrate that bulk water inside the sphere is indistinguishable from
PBC at the same conditions for properties beyond temperature and density.

**New observables vs Campaign 24:**
- Radial density profile ρ(r): flat bulk interior, correct depletion layer at
  the surface
- Oxygen–oxygen and oxygen–hydrogen radial distribution functions (RDFs): peak
  positions and heights vs PBC and TIP3P literature
- Self-diffusion coefficient D from MSD: compare to PBC and experiment
  (~2.3×10⁻⁵ cm²/s for TIP3P at 300 K)
- Radial temperature profile T(r): must be flat with no radial gradient

**Design:**
- 1 × SCAAS sphere R=25 Å, 5 ns production (500 ps equilibration)
- 1 × matched PBC box (~54 Å), 5 ns production
- friction_ps=5.0, all other parameters from validated set
- Save trajectory every 0.5 ps for RDF/diffusion statistics

**Pass criteria:**
- D(SCAAS) within 10% of D(PBC)
- RDF peak positions within 0.05 Å of PBC
- RDF peak heights within 5% of PBC
- ρ(r) flat within 2% for r < R−5 Å
- T(r) flat within 1 K for r < R−5 Å

**Campaign:** `25_bulk_thermodynamics_extended`

---

## Level 2 — Sphere radius convergence (Campaign 26)

**Goal:** Quantify the minimum viable sphere radius and show convergence of
structural and thermodynamic observables with R.

**Design:**
- SCAAS pure solvent at R = 16, 20, 25, 30, 35 Å (5 runs)
- Matched PBC references at each nominal size
- 2 ns production each (500 ps equilibration)
- All other parameters from validated set

**Observables:** mean temperature, bulk density, D, O–O RDF first-peak position
and height, orientation MAD — all as a function of R.

**Pass criteria:**
- All observables converge to within 2% of the R=35 Å value by R=25 Å
- No systematic trend beyond R=25 Å

**Campaign:** `26_radius_convergence_suite`

---

## Level 3 — Neutral hydration free energies (Campaign 27)

**Goal:** ΔG_hyd(SCAAS) ≈ ΔG_hyd(PBC) ≈ literature values for small neutral
solutes using FEP/BAR.

**Test set:**

| Solute | ΔG_hyd exp. (kcal/mol) | TIP3P reference |
|--------|------------------------|-----------------|
| Methane | +2.0 | Shirts & Pande 2005 |
| Ethane | +1.8 | Shirts & Pande 2005 |
| Methanol | −5.1 | Shirts & Pande 2005 |
| Water (self-solvation) | −6.3 | — |

**Protocol:**
- Annihilation: 11 evenly spaced λ windows (0.0→1.0)
- 2 ns production per window (500 ps equilibration)
- BAR free energy estimator with overlap check
- SCAAS R=25 Å vs PBC ~40 Å box
- 3 independent replicas per solute per method
- Long-range electrostatics: PME for PBC; charge correction off (neutral solutes)

**Pass criteria:**
- |ΔG_hyd(SCAAS) − ΔG_hyd(PBC)| < 0.3 kcal/mol for each solute
- |ΔG_hyd(SCAAS) − ΔG_hyd(exp)| < 0.5 kcal/mol for each solute
- BAR overlap O > 0.3 for all adjacent λ pairs

**Campaign:** `27_neutral_fep_suite`

---

## Level 4 — Ion hydration free energies (Campaign 28)

**Goal:** Show that the charge correction produces correct absolute solvation free
energies for monovalent ions.

**Test set:** Na⁺, Cl⁻, K⁺ in TIP3P water.

**Protocol:**
- Annihilation: 11 λ windows, 2 ns each
- Charge correction: on
- SCAAS R=30 Å (larger sphere required for ions)
- PBC reference with PME + Hummer–Pratt finite-size correction
- 3 replicas per ion per method

**Pass criteria:**
- |ΔG_hyd(SCAAS) − ΔG_hyd(PBC+correction)| < 1.0 kcal/mol
- Charge correction converges (θ_corr stable over last 1 ns)
- No systematic bias across cation/anion pairs

**Reference values:** Fawcett 2004, Schmid et al. 2000 (JACS), TIP3P benchmarks
from Joung & Cheatham 2008.

**Campaign:** `28_ion_solvation_fep_suite`

---

## Level 5 — EVB free energy benchmark (Campaign 29)

**Goal:** Validate that ΔG‡ and ΔG_rxn for a real EVB reaction computed in SCAAS
match PBC+PME and Q6 reference values, and available experimental data.

**Test reaction:** SN2 methyl chloride transfer
  Cl⁻ + CH₃Cl → ClCH₃ + Cl⁻  (Menshutkin-type, standard EVB benchmark)

**Why this reaction:** Q6 has published values. Experimental barrier well known.
Sensitive to both electrostatics and boundary effects.

**Protocol:**
- EVB FEP: 21 λ windows (0.0→1.0), 2 ns each
- SCAAS R=25 Å with charge correction on
- PBC+PME reference at same EVB parameters
- Q6 reference run at identical force-field parameters
- 3 independent replicas per method
- Report ΔG‡, ΔG_rxn, and full FEP profile with uncertainty

**Pass criteria:**
- |ΔG‡(SCAAS) − ΔG‡(PBC)| < 0.5 kcal/mol
- |ΔG‡(SCAAS) − ΔG‡(Q6)| < 0.5 kcal/mol
- |ΔG‡(SCAAS) − ΔG‡(exp)| < 1.0 kcal/mol
- Forward/backward hysteresis < 0.3 kcal/mol

**Campaign:** `29_evb_sn2_benchmark_suite`

---

## Level 6 — Statistical rigour requirements (all campaigns)

These requirements apply to every campaign from Level 3 onward:

- **Replicas:** minimum 3 independent runs with different random seeds
- **Overlap:** BAR/MBAR overlap matrix O > 0.3 for all adjacent λ pairs; plot
  required
- **Autocorrelation:** effective sample size N_eff reported per observable;
  statistical uncertainty from block averaging or bootstrap
- **Convergence:** show observable vs simulation time (cumulative average) to
  demonstrate stationarity
- **Hysteresis:** for FEP, report forward and backward estimates separately;
  |ΔG_fwd − ΔG_rev| < 0.3 kcal/mol required
- **Soft-fail policy:** no soft-fails allowed for publication-level campaigns;
  all checks must pass outright

---

## Execution order and resource estimates

| Campaign | Description | Dependency | Est. GPU-hours (MN5) |
|----------|-------------|------------|---------------------|
| 25 | Extended bulk thermodynamics (5 ns, R=25) | none | ~6 h |
| 26 | Radius convergence series (R=16–35, 2 ns) | 25 | ~20 h |
| 27 | Neutral FEP: 4 solutes × 11λ × 2 ns × 3 rep × 2 methods | 26 | ~200 h |
| 28 | Ion solvation FEP: 3 ions × 11λ × 2 ns × 3 rep × SCAAS+PBC | 27 | ~150 h |
| 29 | EVB SN2: 21λ × 2 ns × 3 rep × 3 methods | 28 | ~250 h |

Campaigns 25 and 26 are cheap and can be used to catch any remaining issues
before committing to the expensive FEP campaigns.

---

## Open questions to resolve before Campaign 27

1. **FEP protocol:** soft-core potentials for annihilation (Beutler or Gapsys
   form)? OpenMM supports `CustomNonbondedForce` soft-core — need to decide on
   α and λ_elec vs λ_vdw decoupling schedule.
2. **Charge correction for partial-charge annihilation:** when a solute with
   partial charges is annihilated in a SCAAS sphere, does the charge correction
   handle fractional charges at intermediate λ correctly?
3. **Long-range dispersion correction in SCAAS:** PBC has an analytic LRC for
   vdW; SCAAS does not. Assess magnitude for Level 3 solutes.
4. **Q6 force-field compatibility:** for Campaign 29 to compare against Q6, the
   EVB Hamiltonian parameters must be identical. Requires a conversion/check step
   before running.
