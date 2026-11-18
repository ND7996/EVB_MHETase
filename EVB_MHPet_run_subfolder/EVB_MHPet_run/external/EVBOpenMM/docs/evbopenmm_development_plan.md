# EVBOpenMM Development Plan

## Purpose

This document is the product-level roadmap for EVBOpenMM after the initial SCAAS
cutover work. It is broader than the SCAAS plan in `docs/scaas_openmm_plan.md` and
covers the next stages of EVBOpenMM as a usable EVB platform.

The roadmap is informed by:

- the current EVBOpenMM implementation in `src/evbopenmm/system.py`
- the current public surface described in `README.md`
- the Q6 codebase in `/home/martin/Programs/Q6`


## Current EVBOpenMM Baseline

EVBOpenMM already has a meaningful core. The current codebase includes:

- EVB scaffold construction and force attachment:
  - `build_evb_system(...)`
  - `add_vdw_forces(...)`
  - `add_bond_forces(...)`
  - `add_angle_forces(...)`
  - `add_torsion_forces(...)`
- system preparation and topology support:
  - atom mapping
  - missing-residue parameterization
  - consistent multi-state solvation
  - spherical SCAAS solvation
- SCAAS support:
  - `cpp`-only public backend
  - plugin/runtime path
  - CUDA-oriented execution path
- workflow helpers:
  - `run_mapping_fep_umbrella(...)`
  - `run_mapping_fep_evb_profile(...)`
  - `analyze_two_state_evb_profile(...)`
  - replica aggregation and plotting
  - two-state EVB parameter fitting
  - endpoint MD comparison
- diagnostics:
  - `get_energy_breakdown(...)`
  - `debug_state_energy_differences(...)`

That means the project is no longer at the "toy prototype" stage. It already has
the beginnings of:

- a usable EVB engine
- a sampling workflow layer
- an analysis layer
- a preparation layer

The main limitations are structural, coverage-related, and scientific rather than
purely architectural.

One important current limitation is that EVBOpenMM does not yet run MD directly on
the adiabatic EVB ground-state surface. The current mapping workflows sample under
the lambda-weighted mapping potential and reconstruct EVB ground-state quantities in
post-processing.


## Q6 Capability Map

Q6 is useful here not as a target for literal one-to-one cloning, but as a map of
what a mature EVB/free-energy package tends to grow into.

The relevant Q6 split is:

- `Qprep6`:
  - topology preparation
  - force-field/library loading
  - shell/boundary/solvation operations
  - mask-based system editing
- `Qdyn6`:
  - MD execution
  - FEP/EVB strategy loading
  - boundary handling
  - simulation orchestration
- `Qfep6`:
  - FEP/EVB/umbrella post-processing
  - energy-gap binning
  - off-diagonal handling
  - multi-state analysis
- `Qcalc6`:
  - trajectory analysis
  - RMSD, RMSF, geometry, RDF, COM, nonbond monitors, entropy, scores
- `QCP`:
  - quantum classical path machinery
- Q6 headline methods from the project README:
  - FEP
  - EVB
  - LIE
  - QCP

The useful takeaway is not "replicate Q6's interactive CLI". The useful takeaway is
that EVBOpenMM should likely evolve into separable layers:

- preparation
- execution
- analysis
- advanced methods

That is also exactly the decomposition currently missing from EVBOpenMM, where much
of the product logic still lives in a very large `system.py`.


## Strategic Direction

EVBOpenMM should aim to become:

1. a reliable EVB engine on top of OpenMM
2. a reproducible workflow platform for EVB free-energy studies
3. a Python-first replacement for day-to-day Q6-style EVB work
4. a CUDA-first production tool, with `Reference` used as a diagnostic oracle
5. a research platform that can later host more ambitious methods such as
   multi-state EVB, LIE, and QCP-like workflows

It should not aim to:

- copy Q6's interactive user experience
- chase feature parity with every legacy utility before the core product is stable
- block broader progress on exact `Reference` vs `CUDA` equivalence issues that are
  currently best treated as platform behavior


## Guiding Principles

1. Keep the public EVB API stable where possible.
2. Split product layers cleanly instead of growing `system.py` indefinitely.
3. Prefer config-driven and programmatic workflows over interactive command loops.
4. Treat CUDA as the practical production target.
5. Keep `Reference` and focused diagnostics for correctness checks.
6. Make scientific validation explicit and benchmark-driven.
7. Do not port old Q6 features blindly; adopt the valuable concepts and re-design
   them for OpenMM and Python.


## Major Gaps

The most important gaps in EVBOpenMM today are:

1. Monolithic architecture.
   - Too much logic lives in `src/evbopenmm/system.py`.
   - This is already a maintenance bottleneck.

2. Workflow packaging.
   - There is no strong config/job model yet.
   - The current API is usable from Python, but not yet productized as a full
     prepare/run/analyze stack.

3. Multi-state generality.
   - Some engine pieces already reason about multiple states.
   - The public EVB profile analysis and fitting workflows are still explicitly
     two-state.

4. Q6-like trajectory analysis coverage.
   - EVBOpenMM has focused EVB analysis.
   - It does not yet expose a broad `Qcalc`-style analysis layer.

5. Method coverage beyond EVB/FEP/umbrella.
   - LIE is absent.
   - direct adiabatic EVB ground-state MD is absent.
   - QCP-like functionality is absent.

6. Product hardening.
   - Plugin CI exists as smoke coverage, but packaging and release engineering are
     not mature yet.


## Development Themes

### Theme 1: Refactor EVBOpenMM into Product Modules

This is the first critical engineering step.

The project should be split conceptually into:

- `core`
  - EVB state model
  - atom mapping
  - force assembly
  - lambda handling
  - energy decomposition
- `prep`
  - residue completion
  - parameterization
  - solvation
  - sphere/boundary builders
- `sampling`
  - simulation creation
  - equilibration schedules
  - mapping-FEP runners
  - replica orchestration
- `analysis`
  - umbrella/FEP analysis
  - EVB thermochemistry
  - replica aggregation
  - parameter fitting
- `scaas`
  - SCAAS runtime and diagnostics
- `cli`
  - non-interactive frontends around the above

Deliverables:

- reduce `system.py` from a product monolith to an orchestration layer
- move data structures and helper logic into narrower modules
- define stable internal interfaces between preparation, sampling, and analysis

Acceptance:

- feature behavior remains unchanged
- focused regression tests still pass
- new work no longer requires expanding a single 9000-line file


### Theme 2: Build a Qprep-Like Preparation Layer

Q6 has a dedicated preparation executable for a reason. EVB workflows fail when
preparation is inconsistent.

EVBOpenMM should formalize a preparation layer that can:

- build state systems reproducibly
- validate atom mapping completeness and residue consistency
- parameterize missing residues and ligands reproducibly
- solvate all states consistently
- build SCAAS sphere systems cleanly
- export a preparation manifest with:
  - state files
  - atom mapping
  - force-field provenance
  - solvation metadata
  - QM atom selection

Recommended direction:

- keep this Python-first
- optionally add a CLI such as `evbopenmm-prep`
- prefer YAML/JSON job specs over an interactive shell

Acceptance:

- a prepared EVB system can be rebuilt from a saved manifest
- state ordering and atom mapping are reproducible
- preparation outputs are easy to audit and diff


### Theme 3: Build a Qdyn-Like Execution Layer

The library needs a first-class execution layer, not just ad hoc high-level methods.

This layer should standardize:

- simulation settings
  - temperature
  - friction
  - timestep
  - integrator choice
  - platform and precision
- workflow settings
  - lambda schedule
  - equilibration stages
  - production stages
  - sampling interval
  - random seeds
  - replica count
- runtime services
  - checkpoints
  - restart/resume
  - structured logging
  - reporter outputs
  - provenance capture

Deliverables:

- a config object or manifest for EVB jobs
- a reusable runner for:
  - endpoint MD
  - mapping FEP
  - umbrella workflows
  - replica ensembles
- consistent output layout on disk

Acceptance:

- jobs can be resumed without custom notebook logic
- replica workflows do not require hand-written orchestration
- results include enough provenance to be scientifically auditable


### Theme 4: Build a Qfep-Like Analysis Layer

This is already partially present in EVBOpenMM and should become a real subsystem.

Near-term work:

- separate sampling from analysis more cleanly
- formalize result schemas for:
  - window records
  - free-energy profiles
  - EVB thermochemistry
  - replica aggregates
- make analysis modules callable independently from MD execution

Medium-term work:

- generalize beyond the current two-state EVB profile restriction
- add better uncertainty handling and ensemble summaries
- support alternative estimators where scientifically appropriate
  - BAR/MBAR if useful
  - improved umbrella/profile handling
- preserve transparent outputs:
  - CSV
  - JSON
  - text summaries

Acceptance:

- analysis is usable on archived records without rerunning MD
- outputs are versioned and machine-readable
- two-state analysis remains easy while multi-state support becomes possible


### Theme 5: Add a Qcalc-Like Analysis Utility Layer

Q6's `Qcalc6` is not just a convenience tool; it is how users inspect trajectories
and debug systems.

EVBOpenMM should gain a lighter but modern equivalent.

Priority analysis features:

- RMSD and alignment
- RMSF
- distances, angles, torsions
- center-of-mass distance/position tracking
- radial distribution functions
- nonbonded contact/energy monitors for selected groups
- EVB state energy-gap traces and state populations

Lower-priority analysis features:

- quasiharmonic or entropy-style analysis
- scoring functions analogous to Q6's score modules

Implementation advice:

- do not reimplement every numerical primitive if MDAnalysis or MDTraj can be
  used cleanly
- keep EVB-specific analysis in-house
- use external libraries for generic trajectory math where it reduces maintenance

Acceptance:

- common EVB debugging and inspection tasks no longer require external scripts
- trajectory post-processing is reproducible and versioned


### Theme 6: Generalize the EVB Engine Beyond the First Two-State Product

The current public workflows are still centered on two-state EVB. That is fine for
the present, but it should not lock the architecture.

Near-term engine goals:

- make internal state handling explicitly `N`-state safe
- remove two-state assumptions from internal data structures where possible
- keep two-state workflows as the easiest public path

Medium-term goals:

- multi-state EVB Hamiltonians and analysis
- general off-diagonal handling
- general state-population reporting

This is one area where Q6 is a useful reminder: its analysis program already thinks
in terms of `nstates`, not only two-state workflows.

Acceptance:

- engine internals do not need redesign when a third state is introduced
- two-state workflows remain simple


### Theme 7: Add Direct Adiabatic EVB Ground-State Dynamics

This should be an explicit roadmap item.

By "ground-state EVB dynamics" here, the meaning is:

- propagate MD directly on the adiabatic EVB ground-state surface
- use the lower eigenvalue of the EVB Hamiltonian as the simulation potential
- expose the corresponding observables during the run:
  - adiabatic ground-state energy
  - diabatic state energies
  - energy gap / reaction coordinate
  - diabatic populations

This is feasible and scientifically important, but it is not just another
post-processing helper. It is a runtime engine feature.

For the first implementation, the right scope is:

- two-state ground-state EVB dynamics first
- constant coupling first
- excited-state dynamics later, if ever needed
- keep mapping-FEP workflows and direct adiabatic dynamics as separate execution modes

Implementation implications:

- the runtime must evaluate diabatic state energies every step
- the runtime must apply adiabatic EVB forces, not only report adiabatic energies
- the force/energy path should be designed so later multi-state support is possible
- diagnostics and outputs should clearly distinguish:
  - mapping-potential MD
  - direct adiabatic ground-state MD

Why this belongs in the roadmap:

- the project README already describes the adiabatic EVB surface conceptually
- it is a natural capability for EVBOpenMM itself
- it makes the package more than a mapping-FEP analysis tool

Acceptance:

- a user can run stable MD directly on the adiabatic ground-state EVB surface
- energy, force, and reporting semantics are explicit
- the direct adiabatic mode has regression tests and benchmark examples


### Theme 8: Expand Method Coverage Deliberately

Not all Q6 features belong in the next milestone. They should be staged.

Near-term method additions worth serious consideration:

- LIE
  - Q6 treats this as a first-class method
  - EVBOpenMM already has endpoint MD comparison machinery that can serve as a
    natural base for LIE workflows

Future method additions:

- QCP-like path-integral workflows
  - scientifically interesting
  - architecturally expensive
  - should not come before the main EVB/FEP product layers are solid

- nonbonded-force rewrite
  - explicitly deferred for now
  - should be revisited when it becomes worth investigating the current
    platform-level `Reference` vs `CUDA` differences more deeply

Acceptance:

- method additions land only after the shared workflow and analysis layers are
  stable enough to host them


### Theme 9: Make CUDA the Practical Production Path

The scientific production target is CUDA. The development plan should reflect that.

That means:

- keeping SCAAS and EVB runtime behavior stable on CUDA
- benchmarking on CUDA as the main performance axis
- treating `Reference` as the diagnostic oracle, not the day-to-day production path
- keeping documented platform limitations visible but not allowing them to block all
  forward work

Concrete needs:

- stable platform/precision configuration handling
- benchmark suite for representative EVB systems
- clear policy on supported CUDA precision modes
- regression tests that are strong enough to catch gross CUDA regressions without
  demanding unrealistic cross-platform identity


### Theme 10: Scientific Validation and Benchmarking

This is the real long-term gate.

The product should eventually have a benchmark corpus that covers:

- simple gas-phase reactions
- solvated two-state EVB reactions
- SCAAS sphere workflows
- multiple replica ensembles
- later, a molecule-set solvation free-energy study

Validation should happen at three levels:

1. Engineering validation
   - CI
   - deterministic unit tests
   - tolerance-based regression tests

2. Method validation
   - expected behavior of EVB profiles, endpoint comparisons, replica aggregation,
     and fitting

3. Scientific validation
   - agreement with intended thermodynamic and kinetic targets on a representative
     molecule set


## Phased Roadmap

Current assessment (2026-04-17):

- The intended internal package split is in place under `core/`, `prep/`,
  `forces/`, `sampling/`, `analysis/`, and `workflow/`.
- The manifest-driven `prepare/run/analyze` pipeline is in place and exercised
  by the archived water-dimer fixture; Phase B's product-contract goals are met.
- **Phase A's stated goal of reducing `system.py` from a product monolith to an
  orchestration layer is not met.** `system.py` is still ~5900 lines and owns
  ~180 methods including all force-assembly and most workflow orchestration.
  The Step A/B/F/C/D/E refactor stack (April 2026) extracted unit helpers,
  promoted two private accessors, unblocked N-state auto-schedules, and added
  `PreparedBundle`/`EVBPreparation`/`EVBSimulationSystem` entry points — useful
  improvements, but not the structural split Phase A advertised.
- Phase B is complete.
- Phase A should be read as "done for now" — the architectural goal remains
  outstanding and will require either committing to `__init__` surgery (high
  risk per the plan) or accepting `EVBSystem` as a long-lived coordination
  class. Future work should not claim Phase A is architecturally closed.
- Two-state analysis/fitting (`analyze_two_state_evb_profile`,
  `fit_two_state_evb_parameters`, etc.) is still the only analysis path. The
  2×2 diagonalization math is genuinely two-state; generalizing requires real
  work on the N-state EVB Hamiltonian — scheduled for Phase D, not free from
  the April refactor.
- The next active engineering phase should now be Phase C: analysis and product
  coverage expansion.

### Phase A: Core Modularization and Interface Stabilization

Priority: critical
Status: **partially complete** — module split landed, `system.py`
monolith goal unmet (see "Phase A exit assessment" below).

Goals:

- split `system.py` into product modules
- define internal data models for:
  - prepared systems
  - job specs
  - sampling outputs
  - analysis outputs
- keep the current public API working during the refactor

Deliverables:

- new module layout under `src/evbopenmm/`
- tests moved with the new module boundaries
- unchanged behavior for existing EVB/SCAAS workflows

Initial task breakdown:

1. Freeze the compatibility surface before moving code.
   - identify the public `EVBSystem` methods that must keep their current behavior
   - add focused regression coverage for the current build/solvate/sample/analyze entry points
   - treat the existing SCAAS tests as non-regression gates during the refactor

Compatibility surface to preserve during Phase A:

- construction and inspection:
  - `EVBSystem(...)`
  - `states`
  - `state_names`
  - `pdb_paths`
  - `residue_names_by_state`
  - `missing_residues`
  - `force_field_residue_names_list`
  - `evb_initial_positions`
- mapping and QM-region control:
  - `find_unmapped_atoms(...)`
  - `ensure_atom_mapping_complete(...)`
  - `set_qm_atoms(...)`
  - `get_qm_atoms()`
  - `clear_qm_atoms()`
  - `residue_bonds_by_state(...)`
- EVB scaffold and force assembly:
  - `build_evb_system(...)`
  - `add_vdw_forces(...)`
  - `reactive_soft_exponential_parameters(...)`
  - `get_forming_breaking_bond_pairs()`
  - `derive_reactive_soft_exponential_parameters(...)`
  - `add_reactive_soft_exponential_vdw_forces(...)`
  - `plot_pair_lj_soft_exponential_curves(...)`
  - `add_bond_forces(...)`
  - `add_angle_forces(...)`
  - `add_torsion_forces(...)`
  - `get_evb_forces()`
  - `build_state_systems(...)`
  - `compare_bonded_terms(...)`
- preparation, solvation, and SCAAS integration:
  - `parameterize_missing_residues(...)`
  - `solvate_states(...)`
  - `solvate_scaas_sphere_states(...)`
  - `enable_scaas(...)`
  - `disable_scaas(...)`
  - `attach_scaas(...)`
  - `get_scaas_diagnostics(...)`
- sampling and analysis workflows:
  - `set_state_lambdas(...)`
  - `get_state_lambdas(...)`
  - `equilibrate_schedule(...)`
  - `run_endpoint_md_comparison(...)`
  - `collect_mapping_fep_samples(...)`
  - `analyze_mapping_fep_umbrella(...)`
  - `run_mapping_fep_umbrella(...)`
  - `analyze_two_state_evb_profile(...)`
  - `run_mapping_fep_evb_profile(...)`
  - `aggregate_two_state_evb_profiles(...)`
  - `analyze_two_state_evb_profile_replicas(...)`
  - `plot_two_state_evb_profile_replicas(...)`
  - `fit_two_state_evb_parameters(...)`
  - `fit_two_state_evb_parameters_replicas(...)`
  - `get_energy_breakdown(...)`
  - `debug_state_energy_differences(...)`

2. Define the target package split and ownership boundaries.
   - `core`: state metadata, atom mapping, canonical labels, lambda utilities
   - `forces`: EVB scaffold construction, nonbonded partitioning, bonded force assembly
   - `prep`: residue completion, parameterization, state-system building, solvation
   - `sampling`: simulation creation, equilibration, mapping-FEP runners, output capture
   - `analysis`: umbrella/profile analysis, aggregation, fitting, report writers
   - `scaas`: keep the existing SCAAS runtime code isolated behind a narrower bridge

3. Extract shared data models out of `system.py` first.
   - move record/dataclass types such as prepared-state metadata and sample records into small modules
   - centralize common type aliases and unit/reporting constants
   - update imports without changing runtime behavior

4. Extract the state and preparation helpers.
   - move atom-mapping normalization and validation helpers into `core`
   - move residue consistency and missing-residue parameterization into `prep`
   - move state-system caching and topology preparation helpers out of the main class body

5. Extract force-construction logic into dedicated modules.
   - move EVB scaffold creation plus VdW, electrostatics, bond, angle, and torsion assembly into `forces`
   - keep force-group bookkeeping and energy-breakdown logic together with the force layer
   - preserve the current `EVBSystem.build_evb_system()` and `add_*_forces()` entry points as wrappers

6. Extract runtime and workflow orchestration.
   - move simulation factory, equilibration schedule, endpoint MD, and mapping-FEP collection into `sampling`
   - move file-output writers next to the workflows that produce those outputs
   - keep restart/resume design constraints visible so Phase B can build on this without rework

7. Extract post-processing and fitting logic.
   - move umbrella analysis, EVB profile analysis, replica aggregation, plotting, and parameter fitting into `analysis`
   - keep the current two-state public workflow intact while separating internals from `EVBSystem`
   - define result-schema boundaries that Phase C can expand later

8. Reduce `EVBSystem` to an orchestration facade.
   - leave `EVBSystem` as the stable user entry point
   - replace large internal method bodies with delegation to narrower modules
   - simplify `src/evbopenmm/__init__.py` only after the module boundaries settle

9. Close Phase A with explicit non-regression checks.
   - verify public workflow behavior against the current examples and tests
   - add at least one EVB-focused regression path, not only SCAAS coverage
   - document the new internal module map so Phase B can attach manifests and job models cleanly

Phase A internal module map after the current refactor pass:

- `core/`
  - `naming.py`: state names and residue/chain identifiers
  - `mapping.py`: atom-mapping normalization, validation, and unmapped-atom checks
  - `references.py`: canonical atom/bond/angle/torsion labels and topology references
  - `lambda_tools.py`: lambda-sequence coercion and parameter resolution
- `prep/`
  - `state_index.py`: residue-target indexing and topology/modeler bookkeeping
  - `residue_validation.py`: cross-state residue signature consistency checks
- `forces/`
  - `scaffold.py`: EVB scaffold construction and shared-constraint setup
  - `groups.py`: force-group registration and context energy collection
  - `nonbonded_partition.py`: shared/state nonbonded term partitioning
  - `nonbonded_builders.py`: shared nonbonded-force builder helpers
  - `nonbonded_state.py`: per-state nonbonded population and exception assembly
  - `bonded.py`: bonded-term collection, comparisons, and bonded-force builders
  - `reactive.py`: reactive soft-exponential parameter derivation and plotting payloads
- `sampling/`
  - `runtime.py`: timestep, lambda-stage, and MD sample utilities
  - `equilibration.py`: staged restraint and instability helpers
  - `reporting.py`: coordinate/reporter setup and teardown
  - `fep.py`: mapping-window sample collection loops
  - `endpoint.py`: endpoint EVB-vs-reference sampling loops
  - `mapping.py`: mapping-workflow orchestration and coordinate-output resolution
- `analysis/`
  - `energetics.py`: common EVB/FEP math and statistics primitives
  - `mapping_fep.py`: umbrella/FEP post-processing and CSV writers
  - `profile.py`: two-state EVB profile construction, aggregation, and profile writers
  - `replicas.py`: replica analysis orchestration
  - `fitting.py`: scan-bound resolution, optimizer backends, and parameter fitting
  - `diagnostics.py`: energy breakdown/debug helpers and replica plotting
- `scaas/`
  - retained as the isolated spherical-boundary/runtime integration layer

What remains intentionally in `EVBSystem` for the Phase A closeout:

- the stable public facade and compatibility surface
- state-loading, parameterization, and cache-lifecycle ownership
- force attachment and workflow entry-point orchestration
- the OpenFF/SCAAS bridge methods that still need direct access to instance state

Phase A exit assessment (2026-04-17, honest version):

- **Met**: the module split is in place and matches the intended package
  ownership model; the public compatibility surface is frozen by contract
  tests; direct helper coverage exists for the extracted `forces/`,
  `sampling/`, and `analysis/` modules; workflow smoke coverage exists for
  `solvate_states`, `enable_scaas`, `equilibrate_schedule`.
- **Not met**: the stated goal of reducing `system.py` from a monolith to
  an orchestration layer. `system.py` is ~5900 lines. Phase A shrunk it
  by ~2% (unit helpers extracted) via the April refactor stack. The class
  still owns ~180 methods including most force-assembly and workflow
  orchestration.
- **Non-regression**: the EVB/SCAAS suite is green (with 6 native-plugin
  tests marked `skipif` when the cpp backend is unavailable).
- **Remaining large `EVBSystem` methods that would need to move to
  actually finish Phase A**: `add_vdw_forces`, `enable_scaas`,
  `solvate_states`, `debug_state_energy_differences`, the full
  `equilibrate_schedule` / `run_mapping_fep_*` / `analyze_*` workflow
  surface, and the 228-line `__init__`. Any real split requires moving
  the 12-step ordered cache setup in `__init__` into a factory — the
  April 2026 plan flagged this as "highest risk" and the Step D
  implementation explicitly did not attempt it.

Current Phase A decision:

- Treat the module split + the April refactor stack as the useful
  incremental progress, not as an architectural closeout.
- Do not claim Phase A is "done" in new docs or commit messages. It is
  "done for now" and will need revisiting if/when `system.py` becomes a
  real maintenance bottleneck again.
- Start Phase C work from the current boundaries; defer further
  `system.py` surgery until it produces concrete review friction.


### Phase B: Reproducible Prepare/Run/Analyze Pipeline

Priority: critical
Status: closed; future workflow UX/fixture expansion only if later phases need it

Goals:

- formalize the EVB workflow as:
  - prepare
  - run
  - analyze
- introduce reusable job manifests
- remove notebook-only orchestration from the critical path

Deliverables:

- manifest/schema for EVB jobs
- standardized output directory layout
- reproducible stage metadata and provenance records
- restart/resume support
- thin CLI wrappers if useful

Current state in Phase B:

- the internal modular split from Phase A is now in place and tested
- the codebase now has manifest-driven workflow layers for:
  - `prepare`
  - `run`
  - `analyze`
- the codebase already has usable public workflow entry points for:
  - preparation and solvation
  - SCAAS activation
  - equilibration
  - endpoint comparison
  - mapping-FEP/profile sampling
  - profile, replica, and fitting analysis
- `workflow/models.py`, `workflow/layout.py`, `workflow/prepare.py`,
  `workflow/run.py`, `workflow/analyze.py`, `workflow/records.py`,
  `workflow/resume.py`, `workflow/execute.py`, `workflow/project.py`, and
  `workflow/status.py` now define the core reproducible Phase B contract
- the stage wrappers now emit canonical restart metadata in each stage's
  `restart/stage_status.json`, and the workflow tests cover partial
  prepare/run/analyze resume-state records directly
- the workflow package now also exposes a thin manifest-path execution layer
  over `prepare`, `run`, and `analyze`
- a minimal CLI wrapper now exists on top of that execution layer for
  `prepare`, `run`, `analyze`, project execution, generic manifest dispatch,
  restart-aware `resume`, project-level `recover`, and workflow `status`
- the workflow package now also exposes a simple restart-aware executor that
  reuses completed stage outputs and reruns interrupted/failed stages from the
  manifest/layout contract
- the workflow package now also exposes a top-level project executor that can
  chain `prepare -> run -> analyze` from one project manifest while reusing the
  existing stage-local resume semantics
- the project executor now supports explicit restart policies, including a
  safer downstream-cascade mode that reruns later stages after any upstream
  rerun/resume and a `stage_local` mode that preserves independent stage reuse
- the workflow package now also exposes a higher-level project recovery command
  that reads the current status view, selects a restart policy automatically,
  and delegates back to the existing project executor
- the project recovery path now also supports explicit stage-granular restart
  selection via `recover --from-stage {prepare,run,analyze}`, so users can
  rerun from `run` or rerun only the `analyze` tail without editing manifests
- the project recovery path now also supports analyze-label selection via
  `recover --analyze-label <label>`, so multi-analyze projects can rerun one
  named analyze stage such as `profile_replicas` without touching the others
- the intended CLI hierarchy is now explicit: `prepare`, `run`, `analyze`,
  `project`, `recover`, and `status` are the primary user-facing commands,
  while `execute` is kept as generic dispatch for automation and `resume`
  is retained as an advanced compatibility helper rather than a primary command
- a short user-facing workflow guide now exists at
  `docs/workflow_user_guide.md`, and the main `README.md` points users to it
- the `status` report now includes guided `suggested_commands` entries, so the
  multi-analyze recovery path is discoverable directly from the status JSON
- the archived benchmark fixture now exists at
  `tests/fixtures/phase_b_water_dimer_workflow/` and exercises
  `prepare -> run(mapping/profile records) -> analyze(profile) ->
  analyze(profile_replicas)`
- there is no active Phase B implementation gap left; any future work here is
  optional polish driven by later workflow usage

Phase B scope boundaries:

- do not redesign the chemistry-facing `EVBSystem` preparation APIs yet
- do not broaden the scientific method surface during the initial workflow pass
- do not reopen Phase A refactors unless a Phase B contract depends on them
- treat the existing `EVBSystem` and helper-module APIs as the implementation
  substrate to wrap, not the interface to replace

Target package additions for Phase B:

- `workflow/`
  - `models.py`: serializable manifest/job records for `prepare`, `run`, and
    `analyze`
  - `layout.py`: canonical output-directory and artifact-path resolution
  - `prepare.py`: manifest-driven wrappers over state loading, parameterization,
    solvation, and optional SCAAS setup
  - `run.py`: manifest-driven wrappers over equilibration, endpoint, and
    mapping-FEP/profile sampling workflows
  - `analyze.py`: manifest-driven wrappers over umbrella/profile/replica/fitting
    analysis
  - `resume.py`: restart/resume state and stage-status metadata
  - `execute.py`: thin manifest-path execution helpers over the workflow stages
  - `project.py`: chained project-level executor over the existing stage
    manifests and resume-aware stage executor
  - `status.py`: compact status summaries over stage and project manifests
  - `cli.py`: minimal command-line wrapper over `execute.py`, `project.py`,
    and `status.py`

Initial task breakdown:

1. Define the Phase B contract in data-model form first.
   - introduce narrow serializable records for:
     - project-level paths and metadata
     - `prepare` inputs and outputs
     - `run` inputs and outputs
     - `analyze` inputs and outputs
   - make file paths, force-field choices, platform settings, seeds, lambda
     schedules, and output roots explicit fields rather than implicit notebook
     state
   - support deterministic round-tripping to JSON before adding any CLI layer

2. Define the canonical workflow output layout.
   - standardize where manifests, prepared systems, trajectory/report files,
     sampled records, plots, tables, logs, and restart metadata live
   - require every later stage to be discoverable from the prior stage's output
     directory alone
   - keep filenames stable enough that benchmark fixtures can diff them

3. Add a manifest-driven `prepare` layer on top of the current preparation
   surface.
   - wrap the existing state loading, missing-residue parameterization,
     solvation, and optional SCAAS setup into a reproducible prepare result
   - record the exact inputs used to produce each prepared artifact
   - keep the underlying chemistry and force-building behavior unchanged

4. Add a manifest-driven `run` layer on top of the current workflow entry
   points.
   - wrap:
     - `equilibrate_schedule(...)`
     - `run_endpoint_md_comparison(...)`
     - `run_mapping_fep_umbrella(...)`
     - `run_mapping_fep_evb_profile(...)`
   - record runtime metadata such as seeds, integrator settings, platform
     choices, reporter cadence, and output file paths
   - make every run output self-describing enough for a later `analyze` stage
     to execute without notebook-only context

5. Add a manifest-driven `analyze` layer on top of the current post-processing
   modules.
   - wrap:
     - `analyze_mapping_fep_umbrella(...)`
     - `analyze_two_state_evb_profile(...)`
     - `analyze_two_state_evb_profile_replicas(...)`
     - EVB parameter fitting and summary writers
   - standardize analysis outputs as stable machine-readable tables plus
     human-readable reports/plots
   - keep the analysis contract stable enough for benchmark comparisons and CI

6. Add restart/resume support only after the stage contracts are stable.
   - model resume state as explicit metadata attached to the workflow layout
   - support partial completion at the stage and substage level
   - avoid hidden restart logic embedded in notebooks or ad hoc scripts

7. Add a thin execution surface only after the Python workflow layer exists.
   - the first Python execution layer is now in place via `workflow/execute.py`
   - a minimal CLI wrapper now exists via `workflow/cli.py`
   - a restart-aware executor now exists via `workflow/executor.py`
   - keep the CLI thin; the workflow models should remain the real contract
   - use fixture-driven tests to keep execution entry points aligned with the
     manifest/layout contract

8. Close Phase B with benchmark fixtures and archiveable outputs.
   - define one or two representative EVB examples that exercise
     `prepare -> run -> analyze`
   - archive expected manifests and summary artifacts
   - use those fixtures as the reproducibility gate for later phases
   - current implemented fixture:
     - `tests/fixtures/phase_b_water_dimer_workflow/`
     - covers prepare, mapping/profile run records, profile analysis, and
       replica-profile aggregation

Phase B acceptance gate:

- a user can execute `prepare`, `run`, and `analyze` without notebook-only
  state
- each stage emits a manifest and writes artifacts into the standard layout
- the analysis stage can consume prior outputs using only the manifest/layout
  contract
- restart/resume metadata can represent an interrupted workflow cleanly
- at least one benchmark example has stable archived outputs
  - satisfied by `tests/fixtures/phase_b_water_dimer_workflow/`

Phase B closeout assessment:

- the engineering acceptance gate is satisfied
- the workflow stack now has all of the critical infrastructure originally
  scoped for Phase B:
  - manifest/schema
  - canonical layout
  - prepare/run/analyze wrappers
  - restart/resume metadata
  - project/status/recovery orchestration
  - benchmarked archived outputs
- Phase B is therefore effectively complete from a product-contract
  perspective
- the user-facing workflow guide now exists, so the critical closeout work is
  done
- the remaining user-facing recovery/status polish has also been addressed with
  guided `suggested_commands` output
- Phase B can therefore be treated as closed unless a concrete usability issue
  appears later

Recommended Phase B entry sequence:

1. Define the job/manifest schema first.
   - implement the first `workflow/models.py` records
   - add JSON round-trip tests and fixture examples
   - keep the schema narrow and serializable

2. Introduce a standardized output layout.
   - implement `workflow/layout.py` before any stage wrappers
   - define where prepared systems, sampled records, analysis artifacts, logs,
     manifests, and restart metadata live

3. Add a `prepare` layer on top of the current preparation surfaces.
   - start with the smallest useful end-to-end prepare case:
     parameterize -> solvate -> optional SCAAS enablement -> prepared manifest
   - wrap the existing state loading, parameterization, solvation, and optional
     SCAAS setup into a reproducible prepare result
   - avoid redesigning the chemistry APIs yet

4. Add a `run` layer on top of the current workflow entry points.
   - start with `equilibrate_schedule(...)` and one mapping/profile workflow
   - wrap equilibration, endpoint comparison, and mapping-FEP/profile sampling
     behind manifest-driven execution
   - standardize run metadata, seeds, platform settings, and file outputs

5. Add an `analyze` layer on top of the current post-processing modules.
   - start with the existing mapping/profile analysis path before expanding
     fitting and replica helpers
   - connect umbrella/profile/replica/fitting analysis to manifest-driven inputs
   - standardize analysis outputs so benchmark comparisons and restart logic have
     a stable contract

6. Add restart/resume metadata only after the above contracts exist.
   - the first metadata layer is now in place via `workflow/resume.py`
   - the first restart-aware execution layer is now in place via
     `workflow/executor.py`
   - later work can build chained/project-level restart control flow on top of
     that record contract without changing the manifest/output schema

Phase B follow-up policy:

1. keep using the existing benchmark fixture plus resume metadata as the
   regression gate for later workflow changes
2. expand workflow examples or fixtures only when Phase C or later work puts
   real pressure on the workflow contract
3. revisit the `resume` surface only if later users find the advanced
   compatibility command confusing or redundant


### Phase C: Analysis and Product Coverage Expansion

Priority: high

Goals:

- strengthen the Qfep-like layer
- add the first Qcalc-like utilities
- improve uncertainty handling and aggregation

Deliverables:

- reusable post-processing module
- expanded plotting/reporting
- trajectory metrics useful for EVB debugging and publication


### Phase D: Engine Generalization

Priority: high

Goals:

- remove accidental two-state assumptions from internals
- prepare the engine for multi-state EVB
- separate engine constraints from current public workflow constraints

Deliverables:

- `N`-state-safe internals
- documented two-state and multi-state support boundaries


### Phase E: Adiabatic Ground-State EVB Dynamics

Priority: high

Goals:

- add a direct MD mode on the adiabatic EVB ground-state surface
- support clear runtime selection between mapping-potential MD and adiabatic EVB MD
- report ground-state energies and diabatic populations during production runs

Deliverables:

- two-state adiabatic EVB runtime path
- reporting schema for adiabatic observables
- regression tests and benchmark examples


### Phase F: New Methods

Priority: medium

Goals:

- add LIE as the next major method after EVB/FEP workflows are productized
- revisit whether QCP-like workflows are worth adding

Deliverables:

- LIE workflow design
- LIE benchmark examples
- explicit go/no-go decision on QCP


### Phase G: Deeper Force/Platform Work

Priority: medium to low for now

Goals:

- revisit EVB nonbonded construction if and when platform-level differences become
  scientifically or operationally limiting

Deliverables:

- design note for nonbonded-force rewrite
- isolated reproducer outside SCAAS if deeper work restarts


## Immediate Next Steps

These are the next steps I would treat as critical for the broader project:

1. Start Phase C work on analysis and product coverage expansion.
2. Keep the current Phase B workflow stack stable and use it as the regression
   substrate for later phases.
3. Expand the benchmark corpus only where Phase C or later phases put real
   pressure on the workflow contract.
4. After that, continue with multi-state preparation and direct adiabatic EVB
   MD.


## Suggested Priority Order

If work must be strictly prioritized, use this order:

1. Analysis/trajectory utility coverage.
2. Benchmarking and reproducibility maintenance.
3. Multi-state engine preparation.
4. Direct adiabatic ground-state EVB dynamics.
5. LIE.
6. Nonbonded-force rewrite.
7. QCP.


## What Should Not Be the Focus Right Now

These items are valid, but they are not the next bottleneck:

- trying to close every remaining `Reference` vs `CUDA` difference before broader
  library work continues
- porting every Q6 utility in one pass
- implementing QCP before the core EVB workflow product is fully shaped
- adding a large interactive CLI that mirrors Q6 command-by-command


## Recommended Deliverable Definition

EVBOpenMM should count as "ready for broader scientific use" when the following are
true:

1. a user can prepare a system reproducibly from manifests
2. a user can launch mapping/replica workflows without notebook-specific glue
3. outputs are restartable, versioned, and analyzable offline
4. CUDA is stable on the intended production workflows
5. the benchmark corpus passes engineering regression gates
6. the later molecule-set solvation free-energy study provides scientific sign-off


## Summary

The correct next stage for EVBOpenMM is not "more isolated SCAAS work". It is:

- turning the existing EVB core into a properly layered product
- using Q6 as a capability map
- prioritizing preparation, execution, analysis, and reproducibility
- making room for direct adiabatic EVB ground-state dynamics as a later core runtime
  mode
- keeping CUDA as the practical production target
- deferring deeper nonbonded and QCP work until the shared product layers are ready
