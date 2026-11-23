# SCAAS Solvent-Behavior Validation Plan

## Snapshot (2026-03-09)

- Goal: verify that the current SCAAS implementation is good enough to reproduce
  the solvent behavior of a matched PBC reference, not to expand the method.
- Scientific sign-off target: local solvent density, structure, and polarization
  behavior inside the sphere.
- Current code paths to reuse:
  - `EVBSystem.solvate_states(...)` for periodic reference systems
  - `EVBSystem.solvate_scaas_sphere_states(...)` for sphere preparation
  - `EVBSystem.enable_scaas(...)` and `EVBSystem.attach_scaas(...)`
  - `EVBSystem.get_energy_breakdown(...)` and `EVBSystem.get_scaas_diagnostics(...)`
- Current method boundary:
  - no LRF
  - no continuum dielectric shell
  - no hydration-free-energy workflow in scope
- Tooling policy:
  - keep validation-only runners, reporters, and post-processing under
    `tools/scaas/validation/`
  - keep outputs under `artifacts/scaas_validation/`
  - do not widen the public library API unless a bug fix or helper proves
    generally useful
  - keep setup notebooks thin:
    - they define one numbered stage
    - they save commands
    - they do not own execution policy
  - keep analysis notebooks separate from setup notebooks

## Stage 01 Outcome (2026-03-17)

- Stage `01_pure_solvent_engineering_sanity` isolated the dominant agreement
  problem to the polarization restraint path, not to the CUDA-native runtime.
- Short CPU and CUDA polarized controls did not show a major runtime-specific
  difference, so the active validation campaign should proceed on CUDA only.
- CPU reruns are deferred until after CUDA validation unless a later result
  points to a CUDA-specific issue.
- `charge_correction=off` should be used for the next pure-solvent stage.
- The practical working point for the next stage is:
  - `polarisation=on`
  - `charge_correction=off`
  - `polarisation_force_kcal_mol_rad2 = 5`
- Reason:
  - this setting reduced the last-50-ps temperature offset versus PBC to about
    `+2.0 K`
  - it preserved better outer-shell angular ordering than
    `polarisation=False`
- Stage `02_pure_solvent_pilot_r25` should use this parameter set unless a new
  Stage `01` rerun supersedes it.

## Stage 02 Outcome (2026-03-19)

- Stage `02_pure_solvent_pilot_r25` is accepted pragmatically, not as a clean
  physical match.
- The accepted carry-forward setting is:
  - `polarisation=on`
  - `charge_correction=off`
  - `polarisation_force_kcal_mol_rad2 = 5`
  - `radial_force_kcal_mol_a2 = 60`
  - `timestep_fs = 1.0`
- Reason:
  - among the tested CUDA settings, this remained the best thermal match to the
    PBC reference
  - narrower tuning of timestep, `Kpol`, and radial wall stiffness improved
    some structural metrics but did not produce a better overall compromise
- Residual risk carried into Stage 03:
  - the accepted setting still shows a boundary-structure bias relative to PBC
  - Stage 03 should therefore be interpreted as a pragmatic usability sweep,
    not a proof of exact boundary equivalence
- Stage `03_pure_solvent_core_radius_sweep` should use this accepted Stage 02
  setting unless a later stage records a replacement.

## Stage 03 Outcome (2026-03-19)

- Stage `03_pure_solvent_core_radius_sweep` confirms `R = 25 A` as the best
  pragmatic pure-solvent working radius for the accepted CUDA setting.
- Observed outcome across `R = 20, 25, 30 A`:
  - `R = 20 A` is worse on density and does not improve thermal agreement
  - `R = 30 A` does not improve structure enough to justify the larger sphere
    and is thermally worse than `R = 25 A`
  - `R = 25 A` remains the best overall compromise
- Carry-forward setting for the first solute-including stage:
  - `radius_angstrom = 25`
  - `polarisation=on`
  - `charge_correction=off`
  - `polarisation_force_kcal_mol_rad2 = 5`
  - `radial_force_kcal_mol_a2 = 60`
  - `timestep_fs = 1.0`
- Residual risk carried into Stage 05:
  - the accepted pure-solvent setting still shows a persistent boundary-angle
    bias relative to PBC
  - Stage `05_solute_pilot_r25` should therefore be interpreted as a neutral
    anchor usability check, not as evidence that the boundary bias has been
    removed
- Stage `05_solute_pilot_r25` should use this `R = 25 A` setting unless a
  later stage records a replacement.

## Stage 05 Outcome (2026-03-20)

- Stage `05_solute_pilot_r25` identified solute drift as the main blocker for a
  meaningful neutral-anchor solute comparison.
- A Q6-like weak geometric-center restraint on the solute resolves the drift
  problem operationally, but the centered `R = 25 A` follow-up still leaves a
  real solute-stage boundary bias:
  - the corrected centered run keeps the solute near the sphere center
  - local RDF peak agreement is acceptable
  - annulus density and orientation remain biased relative to PBC
- Carry-forward rule for the next solute pilot:
  - keep the weak solute geometric-center restraint on the SCAAS side
  - keep the accepted Stage 03 SCAAS settings unchanged
  - test whether a larger sphere reduces the residual solute-stage bias before
    launching a broad solute sweep
- Stage `06_solute_pilot_r30_center_restrained` should therefore be run before
  any solute replica sweep.

## Stage 06 Outcome (2026-03-20)

- Stage `06_solute_pilot_r30_center_restrained` improves the thermal match to
  PBC, but it does not remove the residual solute-stage annulus bias.
- Observed outcome relative to the centered `R = 25 A` solute pilot:
  - temperature bias improves meaningfully
  - solute drift remains controlled
  - local RDF peak and first-shell coordination remain acceptable
  - annulus density stays high
  - annulus orientation bias does not improve
- Practical conclusion:
  - increasing the sphere radius from `25 A` to `30 A` is not the decisive
    lever for the remaining solute-stage discrepancy
  - a broad solute radius sweep is therefore low priority unless a later stage
    reopens radius as a likely cause
- Carry-forward recommendation:
- if a pragmatic solute working point is needed now, use the centered
  `R = 30 A` setup because it has the best thermal agreement while keeping
  drift under control
- if one more diagnostic stage is allowed, the next most useful test is a
  centered solute `polarisation=False` control at `R = 30 A`

## Stage 08 Outcome (2026-03-20)

- The short centered solute `polarisation=False` control at `R = 30 A` does
  not resolve the residual solute-stage discrepancy cleanly.
- Relative to the centered `polarisation=True` run at the same radius:
  - temperature is essentially unchanged
  - annulus density improves slightly
  - annulus orientation bias does not improve
  - local RDF peak agreement improves
  - first-shell coordination becomes too high when measured at each run's own
    first minimum
- Practical conclusion:
  - the remaining solute-stage bias is not primarily caused by the
    polarization term
  - `polarisation=False` should not replace the centered `R = 30 A`
    pragmatic working point
- Recommended carry-forward choice:
  - use centered `R = 30 A` with `polarisation=True` and `charge_correction=off`
    as the pragmatic solute validation setting
  - treat the remaining annulus bias as a documented limitation rather than a
    target for more low-level tuning in this campaign

## Stage 15 Outcome (2026-03-20)

- Stage `15_optional_single_ion_confirmation_center10_corrected` is accepted
  pragmatically as the charged single-ion working point.
- Accepted carry-forward setting:
  - centered `R = 30 A`
  - `polarisation=True`
  - `charge_correction=on`
  - `solute_center_restraint_kcal_mol_a2 = 10.0`
- Reason:
  - the corrected ion-only restraint keeps the ion near the sphere center over
    the full run
  - annulus density stays close to the matched PBC reference
  - local chloride hydration remains close to PBC
  - charge correction remains active through production
- Residual caveat:
  - this is a pragmatic charged sign-off for the single-ion probe, not for the
    earlier `CH3Cl/Cl-` ion-pair probe

## Stage 16 Role (2026-04-02)

- Stage `16_regression_validation_suite` is the locked acceptance rerun for the
  accepted working points.
- It is not a tuning stage.
- It should run exactly one representative case from each accepted family:
  - pure solvent
  - neutral solute
  - charged single ion
- It should freeze explicit pass/fail thresholds for:
  - temperature bias
  - annulus or bulk density agreement
  - orientation agreement where applicable
  - local RDF and coordination agreement where applicable
  - drift or centering
  - validation restraint energy for restrained charged cases
- After Stage `16_regression_validation_suite`, the default next action should
  be:
  - rerun the locked regression suite when the implementation changes
  - avoid new exploratory campaigns unless a regression fails or a new method
    question appears

## Stage 16 Outcome (2026-04-03)

- Stage `16_regression_validation_suite` completes the locked regression rerun
  for the accepted working points.
- Pure solvent:
  - pass
- Neutral solute:
  - pass
- Charged single ion:
  - soft fail
- The charged single-ion soft fail is narrow:
  - all structural, centering, coordination, and restraint-energy checks pass
  - only `temperature_delta_k_abs_max` misses, with `+3.37 K` against the
    frozen `3.0 K` threshold
- Practical conclusion:
  - keep the charged single-ion working point unchanged
  - record the charged thermal miss as a soft fail rather than widening the
    frozen threshold silently
  - use Stage `16` as the default rerun protocol for future code changes


## Validation Manifesto

- Pre-setup checklist:
  - `/home/martin/Projects/EVBOpenMM/scaas/validation/00_validation_manifesto.md`
- Every campaign folder must start with a numbered stage prefix:
  - `NN_short_slug`
- The stage number must match the stage map below.
- Keep pure-solvent and solute-including campaigns separate.
- Setup helpers should return commands only.
- Execution wrappers and scheduler scripts are outside the validation setup
  notebook scope.


## Stage Map

- `01_pure_solvent_engineering_sanity`
  - phase 0 engineering sanity
  - recommended execution: local
- `02_pure_solvent_pilot_r25`
  - first matched-box PBC vs SCAAS pure-solvent pilot
  - recommended execution: local or small cluster allocation
- `03_pure_solvent_core_radius_sweep`
  - main pure-solvent acceptance sweep
  - recommended execution: cluster
- `04_pure_solvent_polarisation_control`
  - pure-solvent `polarisation=False` diagnostic control
  - recommended execution: local or cluster
- `05_solute_pilot_r25`
  - neutral-anchor solute pilot
  - recommended execution: local or small cluster allocation
- `06_solute_pilot_r30_center_restrained`
  - centered neutral-anchor follow-up pilot at `R = 30 A`
  - recommended execution: cluster
- `07_solute_core_radius_sweep`
  - neutral-anchor solute sweep
  - recommended execution: cluster only if a later result reopens radius as a
    likely source of disagreement
- `08_solute_polarisation_control`
  - solute `polarisation=False` diagnostic control
  - recommended execution: local or cluster
  - preferred next diagnostic after Stage `06_solute_pilot_r30_center_restrained`
  - first run as a short CUDA-only SCAAS control at centered `R = 30 A`,
    reusing the Stage `06` PBC run as the comparison reference
- `09_optional_charged_probe`
  - optional charged-probe stress test
  - recommended execution: cluster only if needed
  - current charged probe choice: the in-repo `CH3Cl/Cl-` pair
  - first run should keep the centered `R = 30 A` pragmatic solute setting and
    turn `charge_correction=on`
- `10_optional_single_ion_probe`
  - optional single-ion charged follow-up
  - recommended execution: cluster only if Stage `09_optional_charged_probe`
    remains hard to interpret because the ion pair samples the sphere boundary
  - preferred probe: validation-only `Cl-` single ion
  - use centered `R = 30 A` with `polarisation=True` and `charge_correction=on`
- `11_optional_single_ion_centering_sweep`
  - optional short SCAAS-only charged follow-up
  - recommended execution: cluster debug queue
  - reuse the Stage `10_optional_single_ion_probe` PBC run as the reference
  - preferred first sweep: stronger ion-centering restraints at `5` and `10
    kcal mol^-1 A^-2`
  - current outcome:
    - `5 kcal mol^-1 A^-2` recenters the ion and restores the broad annulus
      density close to PBC while keeping the local chloride hydration
      acceptable
    - `10 kcal mol^-1 A^-2` recenters the ion but distorts the local
      chloride-water RDF too strongly
- `12_optional_single_ion_confirmation`
  - full-length SCAAS-only charged single-ion confirmation run
  - recommended execution: cluster production queue
  - reuse the Stage `10_optional_single_ion_probe` PBC run as the reference
  - use the Stage `11_optional_single_ion_centering_sweep` selected setting:
    `solute_center_restraint_kcal_mol_a2 = 5.0`
  - current outcome:
    - local chloride hydration remains acceptable
    - but the ion drifts back toward the sphere boundary over the long run
    - the broad annulus density becomes depleted again, so this is not a clean
      charged-stage sign-off
- `13_optional_single_ion_confirmation_center10`
  - full-length SCAAS-only charged single-ion stress test with stronger
    ion-centering restraint
  - recommended execution: cluster production queue
  - reuse the Stage `10_optional_single_ion_probe` PBC run as the reference
  - use `solute_center_restraint_kcal_mol_a2 = 10.0`
  - treat this as a final stress test, not a presumed working point, because
    the short `10 kcal mol^-1 A^-2` control distorted the local RDF
  - current outcome:
    - local chloride hydration remains acceptable
    - but the ion still drifts back toward the sphere boundary over the long
      run
    - the broad annulus density remains strongly depleted, so the simple
      centering-restraint approach is not enough for a clean charged sign-off
- `14_optional_single_ion_centering_sweep_corrected`
  - corrected short SCAAS-only charged centering sweep
  - recommended execution: cluster debug queue
  - reuse the Stage `10_optional_single_ion_probe` PBC run as the reference
  - repeats the `5` and `10 kcal mol^-1 A^-2` centering sweep after fixing a
    validation-only bug in the solute-center restraint selection
  - bug note:
    - Stages `11` to `13` targeted the geometric center of the whole solvated
      state rather than the ion
    - those results must not be used for charged-centering conclusions
  - corrected outcome:
    - both `5` and `10 kcal mol^-1 A^-2` now keep the ion centered
    - annulus density is close to the Stage `10` PBC reference for both
      settings
    - `10 kcal mol^-1 A^-2` is the better pragmatic follow-up because it gives
      the smaller temperature bias and no RDF peak shift
- `15_optional_single_ion_confirmation_center10_corrected`
  - corrected full-length SCAAS-only charged single-ion confirmation
  - recommended execution: cluster production queue
  - reuse the Stage `10_optional_single_ion_probe` PBC run as the reference
  - use the Stage `14_optional_single_ion_centering_sweep_corrected` selected
    setting:
    - `solute_center_restraint_kcal_mol_a2 = 10.0`
  - objective:
    - confirm whether the corrected ion-only centering selection remains stable
      over the full `500 ps + 2 ns` run length
  - corrected outcome:
    - the ion remains centered over the full run
    - temperature bias stays moderate
    - annulus density stays close to the PBC reference
    - local chloride hydration remains close to PBC
  - pragmatic charged single-ion working point:
    - `R = 30 A`
    - `polarisation=True`
    - `charge_correction=on`
    - `solute_center_restraint_kcal_mol_a2 = 10.0`
- `16_regression_validation_suite`
  - locked validation rerun for the accepted working points
  - recommended execution: cluster production queue
  - includes one representative case each for:
    - pure solvent
    - neutral solute
    - charged single ion
  - evaluated with frozen pass/fail thresholds through:
    - `/home/martin/Projects/EVBOpenMM/scaas/validation/scaas_validation_regression.ipynb`


## Scope

### Validate in this campaign

- interior water density versus PBC
- interior water-water structure versus PBC
- boundary dipole behavior and whether the polarization correction improves it
- radius sensitivity in the practical sphere-size range
- stability of the current per-step polarization update path

### Do not validate in this campaign

- LRF, continuum, or any boundary model not currently implemented
- hydration free energies
- biomolecular pKa or binding free-energy benchmarks
- exact Q6 equivalence
- new general-purpose SCAAS analysis APIs

This campaign should answer a narrower question: is the current EVBOpenMM SCAAS
implementation a usable nonperiodic solvent boundary for reproducing bulk-like
solvent behavior, relative to a matched PBC reference?


## Validation Strategy

- Compare the same chemistry in two preparations:
  - periodic box reference
  - SCAAS sphere
- Use CUDA as the primary execution platform for both PBC and SCAAS runs in the
  active validation stages.
- Keep the chemistry simple enough that failures can be attributed to the
  boundary treatment rather than EVB-specific chemistry.
- Use the same water model, timestep, thermostat, and as much of the same force
  setup as possible. The main variable should be boundary condition.
- Use one `polarisation=False` control only as a diagnostic, not as the primary
  acceptance target.
- Treat failures at very small radii as possible usage limits, not automatic
  implementation bugs.
- Do not include `R = 12 A` in the first pass. That radius is useful for
  historical calibration narratives, but it is not the most relevant first
  acceptance gate for our current use.


## Validation Families

### Family 1: pure solvent

- This is the primary scientific acceptance path.
- Compare water-only PBC and SCAAS simulations to answer the cleanest question:
  does the boundary treatment reproduce bulk-like solvent behavior by itself?
- Use these runs to sign off on:
  - density
  - water-water RDFs
  - dipole orientation
  - update-path stability
  - radius sensitivity

### Family 2: solute-including

- This is the second validation layer.
- Use a simple embedded solute to check whether introducing a central species
  perturbs the solvent behavior in a way that exposes boundary problems.
- This family should remain structurally simple in the first pass:
  - neutral embedded system first
  - charged probe only if the neutral case is acceptable and more stress is
    still needed
- Do not treat this family as a justification for introducing new boundary
  models or complex thermodynamic workflows.


## Validation Systems

### Pure-solvent system

- Plan a validation-only water seed pair under `tools/scaas/validation/assets/`
  with identical minimal states so the same runner interface can be used for
  PBC and SCAAS.
- The pure-solvent runners should build:
  - a periodic bulk water reference
  - a SCAAS water sphere
- This avoids adding special-case pure-solvent setup code to the main library.
- This family is the primary sign-off dataset.

### Solute-including primary system

- Use the in-tree water-dimer fixture:
  - `tests/fixtures/phase_b_water_dimer_workflow/inputs/reactant.pdb`
  - `tests/fixtures/phase_b_water_dimer_workflow/inputs/product.pdb`
- Why this system:
  - already in the repository
  - avoids new chemistry and parameterization work
  - keeps the central perturbation small
  - lets us exercise the existing main-code preparation path
- Use an explicit sphere center based on the dimer geometry so that PBC and
  SCAAS analyses use the same reference frame.
- For bulk-like solvent analyses in the solute case, exclude:
  - waters within `4 A` of the central dimer
  - waters within `3 A` of the sphere boundary

### Solute-including optional electrostatic stress system

- Only add this if the neutral-anchor campaign is acceptable but electrostatic
  sensitivity remains unclear.
- Prefer a validation-only single-ion system (`Na+` or `Cl-`) over a more
  complex reactive EVB case.
- This is not part of the initial acceptance gate.

### Diagnostic controls

- Pure-solvent control:
  - same water-only SCAAS system, same setup, `R = 25 A`,
    `polarisation=False`
- Solute-including control:
  - same water-dimer system, same setup, `R = 25 A`,
    `polarisation=False`
- Purpose:
  - check whether the current polarization term actually improves boundary
    solvent orientation
  - separate density problems from polarization problems


## Simulation Matrix

### Family 1: pure-solvent matrix

#### Phase 0: engineering sanity

- One SCAAS sphere at `R = 25 A`
- `300 K`, `1 fs`, Langevin, `pol_update_steps = 100`
- `250 ps` equilibration, `250 ps` production
- Continue one equilibrated frame into `50 ps` NVE
- Sample densely around update steps:
  - total potential energy
  - isolated SCAAS energy terms from `get_energy_breakdown(...)`
  - `theta_corr` and other SCAAS diagnostics from
    `get_scaas_diagnostics(...)`
  - positions needed for solvent post-processing
- Acceptance:
  - no repeatable energy spikes synchronized with `pol_update_steps`
  - no obvious shell freezing or discontinuous boundary behavior
  - NVE drift is not materially worse than a matched PBC control

#### Phase 1: pilot PBC vs SCAAS comparison

- Build the same water-only system in two modes:
  - PBC reference via `solvate_states(...)`
  - SCAAS sphere via `solvate_scaas_sphere_states(...)` and
    `enable_scaas(...)`
- Pilot radius: `R = 25 A`
- PBC protocol:
  - `500 ps` NPT at `300 K` and `1 bar`
  - `2 ns` NVT production at the equilibrated box volume
- SCAAS protocol:
  - `250-500 ps` equilibration
  - `2 ns` NVT production
- One replica per mode for pipeline shakeout
- Gate:
  - do not start the full radius sweep until the pilot shows that the analysis
    scripts and metrics behave sensibly

#### Phase 2: core acceptance sweep

- PBC reference:
  - `3` independent `2 ns` NVT replicas after NPT equilibration for each
    comparison radius
- SCAAS radii:
  - `R = 20, 25, 30 A`
  - `3` independent replicas each
  - start with `2 ns` production and only extend toward `5 ns` if replica
    uncertainty hides the trend
- Stress radius:
  - `R = 16 A`
  - `1-2` replicas only after the main sweep
  - use it to locate the lower limit of applicability, not as the primary
    pass/fail gate
- Diagnostic control:
  - `R = 25 A`
  - `polarisation=False`
  - `1-2` replicas

### Family 2: solute-including matrix

#### Phase 1: pilot neutral-anchor comparison

- Build the water-dimer system in two modes:
  - PBC reference
  - SCAAS sphere
- Pilot radii:
  - `R = 25 A`
  - add `R = 30 A` only if the `R = 25 A` pilot is clean
- Start with `1` replica per mode to verify:
  - solute-centered setup works through the runner scripts
  - analysis exclusions around the solute are sensible
  - the solute does not sit too close to the boundary during the run

#### Phase 2: focused neutral-anchor sweep

- PBC reference:
  - `2-3` independent `2 ns` NVT replicas after NPT equilibration
- SCAAS radii:
  - `R = 25, 30 A`
  - `2-3` replicas each
- Add `R = 20 A` only if:
  - the bulk-like annulus is still large enough after the solute exclusion zone
  - the pilot suggests meaningful radius sensitivity
- Diagnostic control:
  - `R = 25 A`
  - `polarisation=False`
  - `1-2` replicas

#### Phase 3: optional charged-probe stress test

- Only do this if:
  - pure-solvent behavior passes
  - neutral-anchor behavior is acceptable
  - electrostatic sensitivity still needs a sharper check
- Use one centered monovalent ion with `R = 20 A` and `R = 30 A`.
- Compare structural solvent observables first.
- Do not start hydration-free-energy work in this campaign.
- If the single-ion probe gives acceptable local hydration but still samples the
  sphere off-center strongly enough to deplete a broad annulus, run a short
  SCAAS-only centering-force sweep before adding new electrostatic controls.
- If that sweep identifies a restraint that keeps the ion centered without
  breaking the local hydration structure, use that restraint for the full-length
  charged single-ion confirmation run.
- If the full-length confirmation fails because the ion still drifts, run one
  stronger full-length ion-centering test before declaring the charged
  single-ion validation unresolved.
- If the stronger full-length ion-centering test still fails to hold the ion
  near the sphere center, stop sweeping the same simple restraint. Either
  document the charged validation as locally acceptable but globally unresolved,
  or redesign the charged-ion restraint before continuing.
- If a validation-only setup bug is identified in a charged follow-up, rerun the
  shortest charged centering sweep with the corrected setup before interpreting
  any later charged-stage results.


## Analysis and Acceptance Criteria

### A. Interior density

- Compute oxygen number density in radial shells of `0.5 A`.
- Compare the bulk-like annulus against the PBC bulk density from the matched
  water model.
- Acceptance:
  - `R = 25 A` and `R = 30 A`: mean interior density within `+-2%` of PBC
  - `R = 20 A`: within `+-5%` of PBC or clearly within replica uncertainty
- Failure interpretation:
  - density low across the interior: sphere too weak or sphere preparation is
    underfilling
  - density pile-up near the boundary: Morse attraction or shell restraint
    pattern too strong

### B. Water-water structure

- Compute interior `g_OO(r)` and `g_OH(r)` using only waters inside the
  bulk-like annulus.
- Compare to the matched PBC reference.
- Acceptance:
  - first `g_OO` peak position within `0.05 A`
  - first `g_OO` peak height within `10%`
  - first-shell coordination number within `5%`
- Failure interpretation:
  - density matches but RDF does not: likely electrostatics or nonbonded-model
    issue rather than a pure packing issue
  - RDF worsens only at small radius: probably a minimum-radius usage issue, not
    a core implementation defect

### C. Boundary polarization

- Compute `<cos(theta)>(r)`, where `theta` is the angle between the water dipole
  and the outward radial vector.
- Compare:
  - SCAAS versus the PBC-like interior expectation of approximately zero away
    from the boundary
  - `polarisation=True` versus `polarisation=False` at `R = 25 A`
- Acceptance:
  - interior annulus: `|<cos(theta)>| < 0.02`
  - boundary region: `|<cos(theta)>| < 0.1` and stable from `R = 20 A` to
    `R = 30 A`
  - `polarisation=True` should improve, or at least not worsen, boundary bias
    relative to `polarisation=False`
- Failure interpretation:
  - strong boundary alignment with acceptable density: inspect polarization
    shells, `cstb`, charge correction, and update interval
  - no visible difference between `polarisation=True` and `polarisation=False`:
    likely implementation bug or ineffective parameterization

### D. Update-path stability

- Plot time series of:
  - total potential energy
  - isolated SCAAS force-group energies
  - `theta_corr`
  - shell occupancies
  - shell exchange behavior
- Inspect especially around steps divisible by `pol_update_steps`.
- Acceptance:
  - no update-synchronized spikes
  - shell occupancy fluctuates without becoming artificially frozen
  - `theta_corr` does not show pathological drift
- Failure interpretation:
  - spikes at update steps: investigate `theta_corr` accumulation/update logic
    and parameter-refresh continuity
  - frozen shell membership: shell geometry or force constants are too
    restrictive

### E. Radius sensitivity

- Compare `R = 20, 25, 30 A` on density, RDFs, and orientation profiles.
- Acceptance:
  - `R = 25 A` versus `R = 30 A`: differences smaller than roughly half a
    per-replica standard deviation
  - `R = 20 A` may be somewhat worse, but should not qualitatively change the
    solvent picture
- Failure interpretation:
  - only `R = 20 A` fails: document a larger minimum recommended radius
  - `R = 25 A` and `R = 30 A` both fail: likely implementation or parameter
    problem, not just radius selection

### F. Solute-including checks

- For the neutral-anchor system, keep the pure-solvent metrics on the
  bulk-like annulus, but add a local solute-solvent structural check.
- Recommended local observable:
  - solvent-oxygen RDF around designated solute heavy atoms or a designated
    solute center
- Acceptance:
  - the bulk-like annulus should still satisfy the same density and orientation
    criteria used in the pure-solvent family
  - the first solute-solvent RDF peak position should agree with PBC within
    `0.05-0.10 A`
  - the first-shell coordination should agree within `10%`
- Failure interpretation:
  - local RDF disagreement with acceptable bulk-like annulus behavior: likely a
    solute-specific setup or force-field issue
  - acceptable local RDF but poor bulk-like annulus behavior: likely a boundary
    issue
  - strong sensitivity to radius only in the solute case: likely an insufficient
    solute-to-boundary buffer rather than a general SCAAS failure


## Likely Fixes by Failure Mode

- Interior density too low across all radii:
  - inspect `q6_default_morse_depth(...)`,
    `q6_default_morse_width(...)`, and sphere-packing/preparation
- Boundary overpacking or trapped waters:
  - inspect `shell_radius_fraction`,
    `shell_force_kcal_mol_a2`,
    `excluded_force_kcal_mol_a2`,
    and shell/excluded atom selection
- Strong boundary dipole bias:
  - inspect `build_q6_shells(...)`,
    `polarisation_force_kcal_mol_rad2`,
    `charge_correction`,
    and `pol_update_steps`
- Energy spikes at update steps:
  - inspect `theta_corr` accumulation and the native parameter-update path
- Acceptable `25-30 A` behavior but poor `16-20 A` behavior:
  - prefer documenting a production radius floor over expanding the method
- Water-only behavior passes but a charged-probe stress case fails:
  - treat that as a separate electrostatics-scope decision, not an automatic
    reason to redesign SCAAS


## Runner Script Design

The first implementation priority should be two cluster-friendly runner scripts.
They should set up the simulation, run it non-interactively, and write enough
metadata for later analysis. They should not try to absorb all future workflow
needs.

### Script 1: `tools/scaas/validation/run_pbc_validation.py`

- Purpose:
  - create and run the periodic reference jobs for both pure-solvent and
    solute-including validations
- Required modes:
  - `--system-kind pure_solvent`
  - `--system-kind state_pair`
- Common options:
  - `--output-dir`
  - `--job-label`
  - `--seed`
  - `--platform`
  - `--precision`
  - `--temperature-k`
  - `--friction-ps`
  - `--timestep-fs`
  - `--equilibration-ps`
  - `--production-ps`
  - `--trajectory-interval-ps`
  - `--state-report-interval-ps`
  - `--checkpoint-interval-ps`
  - `--resume-from`
  - `--dry-run`
  - `--write-manifest-only`
- Pure-solvent options:
  - `--water-seed-a`
  - `--water-seed-b`
  - default these to validation-only identical seed states kept under
    `tools/scaas/validation/assets/`
  - `--water-model`
  - `--padding-angstrom`
- Solute-including options:
  - `--state-a`
  - `--state-b`
  - `--state-a-name`
  - `--state-b-name`
  - `--atom-mapping`
  - `--ligand-sdf`
  - `--ligand-charge`
  - `--parameterization-output`
  - `--reference-state`
  - `--center`
  - `--center-mode manual|solute_com`
- PBC-specific options:
  - `--pressure-bar`
  - `--npt-equilibration-ps`
  - `--nvt-production-ps`
- Outputs:
  - resolved run manifest as `json`
  - coordinate trajectory
  - checkpoint file
  - periodic state summary and energy summary

### Script 2: `tools/scaas/validation/run_scaas_validation.py`

- Purpose:
  - create and run the SCAAS jobs for both pure-solvent and solute-including
    validations
- Required modes:
  - `--system-kind pure_solvent`
  - `--system-kind state_pair`
- Common options:
  - the same common options as the PBC runner where possible
- Pure-solvent options:
  - the same water-seed options as the PBC runner
- Solute-including options:
  - the same state-pair and ligand options as the PBC runner
- SCAAS-specific options:
  - `--radius-angstrom`
  - `--sphere-buffer-angstrom`
  - `--center`
  - `--center-mode manual|solute_com`
  - `--polarisation on|off`
  - `--charge-correction on|off`
  - `--pol-update-steps`
  - `--shell-radius-fraction`
  - `--shell-force-kcal-mol-a2`
  - `--excluded-force-kcal-mol-a2`
  - `--radial-force-kcal-mol-a2`
  - `--morse-depth-kcal-mol`
  - `--morse-width-per-angstrom`
  - `--backend cpp`
- SCAAS-specific outputs:
  - resolved run manifest as `json`
  - coordinate trajectory
  - checkpoint file
  - per-sample SCAAS diagnostics table
  - optional isolated SCAAS energy-component table

### Design constraints for both runners

- One command should be enough to launch one job on a cluster node.
- The scripts should be scheduler-agnostic:
  - runnable directly from `bash`
  - no baked-in Slurm or PBS dependency
- The scripts should fail fast on invalid combinations of options.
- The scripts should write their resolved settings to disk before dynamics
  starts.
- The scripts should share option names where the concepts are the same.
- The first version should stay simple:
  - no hydration-FEP setup
  - no automatic matrix launcher
  - no multi-job submission wrapper
  - no complicated restart orchestration beyond checkpoint resume

## Additional Validation Helpers

- `tools/scaas/validation/sample_solvent_observables.py`
  - validation-only reporter or sampling helper that writes positions, energies,
    and diagnostics to `npz`, `csv`, or `json`
- `tools/scaas/validation/analyze_solvent_behavior.py`
  - compute density, RDF, dipole-orientation, shell occupancy, solute-solvent
    structure, and size dependence summaries
- `tools/scaas/validation/plot_solvent_behavior.py`
  - generate the comparison plots used for sign-off
- `artifacts/scaas_validation/`
  - one subdirectory per system family, system, radius, replica, and control
    mode

These scripts should stay deliberately ad hoc until we know that a given helper
is broadly reusable. The default should be to keep validation logic out of
`src/evbopenmm/`.


## Acceptance Decision

- Accept the current implementation for production-like use if:
  - the pure-solvent family passes at `R = 25 A` and `R = 30 A`
  - the solute-including neutral-anchor family does not reveal a new gross
    boundary artifact at the same radii
  - no update-path discontinuity appears
  - `polarisation=True` is neutral or beneficial relative to the no-polarisation
    control
- If only the larger radii pass:
  - keep the implementation and document a minimum recommended sphere size
- If pure-solvent density and orientation both miss at `R = 25 A` and
  `R = 30 A`:
  - fix the current implementation before broader scientific validation
- If pure-solvent behavior passes but the neutral-anchor family is mixed:
  - keep the solvent-behavior sign-off separate
  - triage the solute case as a second-step setup or buffer-size problem before
    considering method expansion
- If water-only behavior passes but charged-probe behavior remains poor:
  - handle that as a separate electrostatics planning decision rather than as
    justification for immediate SCAAS method expansion
