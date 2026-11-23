# Force-Field Parameter Storage and Prepared-System Reload Plan

## Purpose

This document defines a concrete implementation plan for storing resolved force-field
parameters during the prepare stage and reusing those stored artifacts to initialize
`EVBSystem` later without re-running small-molecule parameterization.

The main operational target is a two-environment workflow:

1. prepare on a workstation with the full chemistry stack available
2. run on a cluster with only the runtime dependencies needed for OpenMM + EVBOpenMM

This plan is intended to reduce dependency friction, improve reproducibility, and make
prepared EVB systems portable across machines and over time.


## Current Baseline

The current codebase already has part of the required foundation:

- OpenFF-derived ligand molecules can be written as cached `*.offmol.json` artifacts in
  `src/evbopenmm/parameterizer/openff.py`.
- the prepare workflow already routes a `parameterization_output` directory into
  `EVBSystem` from `src/evbopenmm/workflow/prepare.py`
- the workflow models already define `PreparedStateArtifact.system_xml_path` and
  `PreparedStateArtifact.positions_path` in `src/evbopenmm/workflow/models.py`
- `EVBSystem` already isolates optional OpenFF imports so that pre-parameterized runs
  can eventually avoid the chemistry stack

However, the current workflow still rebuilds systems from prepared PDBs plus original
ligand inputs during the run stage. That means the cluster path is not yet truly
decoupled from parameterization dependencies.


## Core Decision

Per-state serialized OpenMM `System` XML files should become the canonical runtime
artifact for prepared systems.

OpenFF `*.offmol.json` files should remain available, but only as provenance and
debugging artifacts. They should not be the primary runtime dependency for cluster jobs.

This keeps the runtime boundary simple:

- `prepared.pdb` stores the human-readable topology and coordinates
- `state_system.xml` stores the resolved force-field parameters and system definition
- a shared bundle manifest stores provenance, settings, and integrity metadata


## Advantages

This plan should deliver the following advantages:

- Cluster portability: production runs no longer require OpenFF, RDKit, AmberTools, or
  template generation.
- Reproducibility: simulations reuse the exact resolved parameters rather than
  regenerating them from raw chemical inputs.
- Faster startup: batch jobs avoid repeated parameterization and force-field rebuilds.
- Reduced version drift: OpenFF or toolkit upgrades are less likely to change
  production energies silently.
- Better debugging: serialized systems and bundle metadata can be compared across runs,
  branches, and archived studies.
- Cleaner workflow boundaries: chemistry happens in `prepare`; simulation happens in
  `run`.
- Easier sharing and archiving: a prepared bundle can be copied to a cluster or another
  lab machine and reused directly.
- Better CI coverage: tests can load prepared systems without installing the full
  optional chemistry stack.


## Scope

### In Scope

- persist per-state `System` XML artifacts during prepare
- add a manifest-level artifact contract for prepared parameter bundles
- load `EVBSystem` from persisted artifacts without OpenFF parameterization
- preserve backward compatibility with existing manifests that do not include XML
  artifacts
- add validation, tests, and user-facing workflow documentation

### Out of Scope for the First Pass

- serializing a fully assembled EVB system as the only supported runtime artifact
- changing the scientific model of the EVB force construction
- supporting arbitrary post-prepare mutation of `ForceField.createSystem(...)` options
  when loading from frozen parameter bundles


## Target Artifact Contract

The prepare stage should produce a bundle with the following structure:

```text
artifacts/
  states/
    reactant/
      prepared.pdb
      state_system.xml
      metadata.json
    product/
      prepared.pdb
      state_system.xml
      metadata.json
  shared/
    prepare_summary.json
    parameter_bundle.json
    parameterization/
      ...
```

### Required Per-State Artifacts

- `prepared.pdb`
  - canonical prepared topology and coordinates for the state
  - kept for readability, inspection, and topology reloading
- `state_system.xml`
  - serialized OpenMM `System`
  - authoritative source of resolved bonded and nonbonded parameters
- `metadata.json`
  - per-state validation and provenance data

### Required Shared Artifact

- `parameter_bundle.json`
  - schema version
  - EVB state names
  - file paths for all prepared artifacts
  - force-field name and any force-field file provenance
  - `createSystem(...)` options used during prepare
  - OpenMM version used to generate the systems
  - parameterizer provenance
  - input ligand provenance
  - atom mapping
  - EVB initial/reference state
  - SCAAS configuration, if used
  - QM-region settings, if configured before persistence
  - reactive soft-exponential parameter records, if already derived
  - validation hashes or file-size metadata if we decide to add integrity checks


## Implementation Plan

### Phase 1: Persist Prepared State Systems

Code touchpoints:

- `src/evbopenmm/workflow/prepare.py`
- `src/evbopenmm/workflow/models.py`
- `src/evbopenmm/workflow/layout.py`

Tasks:

1. Extend the prepare write step so it serializes each per-state OpenMM `System` with
   `openmm.XmlSerializer.serialize(system)`.
2. Write the serialized XML to `layout.state_artifact_path(state_name, "state_system", ".xml")`.
3. Populate `PreparedStateArtifact.system_xml_path` in the prepare result.
4. Add those XML files to generated stage-file records and to `prepare_summary.json`.
5. Record the `build_state_systems(...)` options used during prepare so reload can
   treat them as frozen provenance.

Advantages delivered in this phase:

- the prepare stage becomes self-contained enough to copy parameters to a cluster
- parameter resolution becomes inspectable and archivable
- workflow outputs become more useful for regression testing


### Phase 2: Define the Prepared Parameter Bundle Schema

Code touchpoints:

- `src/evbopenmm/workflow/models.py`
- `src/evbopenmm/workflow/prepare.py`
- `src/evbopenmm/workflow/run.py`

Tasks:

1. Add a dedicated serializable record or structured payload for the shared parameter
   bundle.
2. Either wire the existing manifest fields
   (`force_field_files`, `parameterizer`, `parameterizer_inputs`) into real provenance
   or replace them with a clearer artifact/provenance structure.
3. Persist `parameter_bundle.json` into the shared prepare artifacts directory.
4. Ensure the manifest points to the bundle or embeds the same information in a stable
   way.

Advantages delivered in this phase:

- clearer audit trail for published or archived calculations
- better interoperability between prepare and run stages
- lower ambiguity about how a prepared system was produced


### Phase 3: Add a Reload Path for Prebuilt State Systems

Code touchpoints:

- `src/evbopenmm/system.py`
- `src/evbopenmm/input_reader/system_reader.py`

Tasks:

1. Add a dedicated constructor or classmethod such as
   `EVBSystem.from_prepared_bundle(...)` or `EVBSystem.from_prepared_states(...)`.
2. In this mode, load prepared PDBs exactly as today for topology and coordinates.
3. Deserialize each `state_system.xml` into an OpenMM `System`.
4. Treat the deserialized systems as the authoritative per-state systems instead of
   calling `ForceField.createSystem(...)`.
5. Skip missing-residue parameterization entirely when the serialized systems are
   present and valid.
6. Ensure later EVB force construction continues to use the cached reloaded state
   systems via `_get_state_systems()`.

Advantages delivered in this phase:

- cluster execution no longer depends on the chemistry stack
- startup becomes faster and more deterministic
- the package better matches its existing design goal of supporting pre-parameterized
  runs


### Phase 4: Prefer Reloaded Artifacts in the Run Workflow

Code touchpoints:

- `src/evbopenmm/workflow/run.py`

Tasks:

1. Update `build_evb_system_from_prepare_manifest(...)` so it prefers
   `PreparedStateArtifact.system_xml_path` when present.
2. Fall back to the current rebuild-from-inputs path when XML artifacts are absent.
3. Make the behavior explicit in logs or status summaries so users can see whether the
   workflow is using frozen prepared systems or rebuilding them.

Advantages delivered in this phase:

- existing manifests remain usable
- new prepared bundles give immediate operational benefit without breaking old workflows
- cluster jobs gain a stable, dependency-light initialization path


### Phase 5: Add Strict Validation and Compatibility Checks

Code touchpoints:

- `src/evbopenmm/system.py`
- `src/evbopenmm/workflow/run.py`

Tasks:

1. Validate that PDB and XML agree on state names and atom counts.
2. Validate atom ordering consistency between the prepared topology and the serialized
   system.
3. Validate mass and constraint consistency where practical.
4. Record and check OpenMM version metadata, failing loudly on known-incompatible
   formats or mismatches.
5. Define clear error messages for corrupted bundles or partial artifact sets.

Advantages delivered in this phase:

- fewer silent mismatches
- safer archival reuse
- easier support when users move prepared systems across environments


### Phase 6: Freeze the Runtime Contract

Code touchpoints:

- `src/evbopenmm/system.py`
- `src/evbopenmm/workflow/run.py`
- `docs/workflow_user_guide.md`

Tasks:

1. Define that a run initialized from serialized state systems uses the stored
   `createSystem(...)` configuration as frozen provenance.
2. Reject or warn on attempts to inject incompatible `createSystem(...)` overrides into
   the reload path.
3. Document that changing the force-field setup requires re-running prepare.

Advantages delivered in this phase:

- stronger reproducibility guarantees
- reduced ambiguity in production workflows
- fewer user assumptions that a prepared bundle can be partially re-parameterized in place


### Phase 7: Test the End-to-End Workflow

Code touchpoints:

- `tests/test_workflow_prepare_phase_b.py`
- `tests/test_workflow_run_phase_b.py`
- new tests around `EVBSystem` reload behavior

Tasks:

1. Verify that prepare writes `state_system.xml` for every state.
2. Verify manifest and summary round-tripping with populated `system_xml_path` values.
3. Verify that the run workflow prefers deserialization when XML artifacts are present.
4. Verify that the reload path does not invoke the OpenFF parameterization path.
5. Compare reloaded and rebuilt state energies to confirm numerical agreement within a
   chosen tolerance.
6. Verify SCAAS reapplication still behaves correctly with reloaded prepared systems.
7. Verify backward compatibility with older manifests that contain only prepared PDBs.

Advantages delivered in this phase:

- lower regression risk
- confidence that cluster and local execution are scientifically aligned
- a cleaner CI target that does not always require heavyweight optional dependencies


### Phase 8: Document the Operational Workflow

Code touchpoints:

- `docs/workflow_user_guide.md`
- `README.md`

Tasks:

1. Document the two-stage prepare-then-run workflow explicitly.
2. Explain which dependencies are required on the prepare machine versus the cluster.
3. Show the expected artifact layout and the restart semantics.
4. Document the fallback behavior for legacy manifests.

Advantages delivered in this phase:

- easier onboarding for users running jobs on clusters
- clearer operational expectations
- less confusion about what must be copied between environments


## Optional Second Phase

After the per-state XML workflow is stable, we can evaluate serializing the fully
assembled EVB system as an additional fast-start artifact.

That should be treated as an optimization layer, not the first implementation target,
because it is more coupled to EVB-specific build state and therefore more fragile than
persisting the pure per-state systems.

Potential later artifact:

- `evb_system.xml`
  - fully assembled EVB scaffold plus EVB forces
  - useful for faster startup or shipping a nearly run-ready system

Potential later benefits:

- even faster restart time
- easier packaging of exact EVB force composition

Potential later risks:

- more version sensitivity
- more complicated invalidation rules
- harder debugging when only one monolithic artifact exists


## Acceptance Criteria

The first implementation should be considered complete when all of the following are true:

1. `prepare` writes a serialized `state_system.xml` for every prepared state.
2. the prepare manifest and summary include the XML artifact paths.
3. `run` can reconstruct `EVBSystem` from a prepared manifest using serialized state
   systems instead of re-parameterizing ligands.
4. a machine without OpenFF, RDKit, or AmberTools can run the prepared workflow when
   the bundle artifacts are present.
5. energies from the reload path match the rebuild path within a defined tolerance.
6. existing manifests without XML artifacts still run through the current fallback path.
7. the user guide documents the prepare-on-workstation / run-on-cluster workflow.


## Recommended Implementation Order

1. persist per-state `System` XML files in prepare
2. add the shared parameter bundle schema
3. implement `EVBSystem` reload from prepared state artifacts
4. switch the run workflow to prefer serialized systems
5. add validation and compatibility checks
6. add tests
7. update documentation


## Summary

The correct first boundary for parameter persistence in EVBOpenMM is not raw ligand
cache files, but frozen per-state OpenMM systems backed by a clear shared manifest.

That boundary is strong enough to remove chemistry-tool dependencies from the runtime
environment while remaining simple, inspectable, and backward compatible with the
current workflow model.
