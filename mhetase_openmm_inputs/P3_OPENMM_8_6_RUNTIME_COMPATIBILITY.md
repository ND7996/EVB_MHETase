# P3 OpenMM runtime compatibility check (static/import-only)

Date: 3 November 2026

## Current environment

- Micromamba 2.10.0
- Python 3.12.16
- OpenMM 8.6.1
- EVBOpenMM imported from `D:\EVBOpenMM\src\evbopenmm`
- P3 source adapters under `D:\MHETase\mhetase_openmm_inputs`

## Evidence

The installed environment imported `openmm`, `evbopenmm`, Psi4, RDKit and SciPy. Python signature inspection showed that:

- `EVBSystem(...)` accepts `prebuilt_state_systems`, `atom_mapping`, `reactive_morse_parameters` and `softpair_parameters_by_atom_type`, used by the P3 build adapter.
- `EVBSystem.build_reactive_forces(...)` accepts additional van der Waals keyword arguments, allowing the adapter's cutoff options to pass through.
- `EVBSystem.collect_mapping_fep_samples(...)` exposes the temperature, timestep, friction, seed, platform and sampling controls used by `p3_mapping_fep_run.py`.

This was an import and signature inspection only. No topology/System was built, no OpenMM `Context` was created, and no force, energy, minimization, MD, FEP or EVB operation was run. Existing audit products were generated with earlier OpenMM versions; this check does not retroactively validate them under 8.6.1.

## Prepared setup

Dot-source `D:\MHETase\parameterization_toolchain\use_mhetase_evb_tools.ps1` to activate the isolated environment and expose the EVBOpenMM source. `p3_static_prep.ps1`, `P3_OPENMM_EVB_STEP_BY_STEP.md`, and `MHETASE_P3_OPENMM_EVB_RUNBOOK.md` now point to this setup instead of the broken `quimica-echem` launcher.

## Still blocking an EVB build

The production P3 reactant and product OpenMM Systems and approved product parameters are absent. This compatibility check only removes the Python/OpenMM runtime mismatch as a known issue; it does not supply or approve force-field parameters.


