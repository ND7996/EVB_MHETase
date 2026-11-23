# EVBOpenMM Workflow Guide

This guide describes the user-facing workflow introduced in Phase B.

The primary CLI commands are:

- `prepare`
- `run`
- `analyze`
- `project`
- `recover`
- `status`

The generic `execute` and stage-local `resume` commands still exist, but they
are advanced helpers rather than the main user path.


## Prerequisites

If EVBOpenMM is installed as a package, use:

```bash
evbopenmm-workflow <command> <manifest.json>
```

If you are running from a source checkout, use:

```bash
PYTHONPATH=src python -m evbopenmm.workflow <command> <manifest.json>
```

Each successful workflow command prints the output manifest path for the stage
that just ran.


## Main Workflow

The normal stage order is:

1. `prepare`
2. `run`
3. `analyze`

The corresponding manifest types are:

- `prepare` manifest
- `run` manifest
- `analyze` manifest

Each stage writes outputs into its own canonical directory tree with:

- `manifests/`
- `artifacts/`
- `logs/`
- `restart/`


## Minimal Stage-by-Stage Example

Run a prepare manifest:

```bash
evbopenmm-workflow prepare prepare_manifest.json
```

Run a sampling manifest that consumes the prepare output:

```bash
evbopenmm-workflow run run_manifest.json
```

Run an analysis manifest that consumes the run output:

```bash
evbopenmm-workflow analyze analyze_manifest.json
```

Inspect the current stage status at any point:

```bash
evbopenmm-workflow status analyze_manifest.json
```


## Project Mode

If you already have a chained project manifest, run the full
`prepare -> run -> analyze` sequence with:

```bash
evbopenmm-workflow project project_manifest.json
```

Useful project options:

```bash
evbopenmm-workflow project --force-rerun project_manifest.json
evbopenmm-workflow project --restart-policy cascade project_manifest.json
evbopenmm-workflow project --restart-policy stage_local project_manifest.json
```

Use `cascade` when downstream stages must be rerun after an upstream change.
Use `stage_local` when independent stage reuse is acceptable.


## Status and Recovery

Print a compact status summary for either a stage manifest or a project
manifest:

```bash
evbopenmm-workflow status project_manifest.json
```

The JSON status report now includes `suggested_commands`, which gives the
recommended next recovery/rerun commands for the current stage or project
state.

Recover a project automatically from the current status metadata:

```bash
evbopenmm-workflow recover project_manifest.json
```

Force recovery from a specific stage onward:

```bash
evbopenmm-workflow recover --from-stage run project_manifest.json
evbopenmm-workflow recover --from-stage analyze project_manifest.json
```

If a project has multiple analyze manifests, rerun only one named analyze
stage:

```bash
evbopenmm-workflow recover --analyze-label profile_replicas project_manifest.json
```


## When To Use Each Command

- `prepare`: build prepared state artifacts and a prepare output manifest
- `run`: execute equilibration, endpoint, or mapping/profile sampling from a
  prepared manifest
- `analyze`: execute umbrella/profile/replica/fitting analysis from run
  outputs or explicit record files
- `project`: run the chained workflow from one project manifest
- `status`: inspect stage or project progress from `restart/stage_status.json`
- `recover`: rerun interrupted, failed, or selected stages in a project
- `execute`: generic manifest dispatch when the manifest type is not known in
  advance
- `resume`: low-level stage-local rerun helper


## Output Contract

Phase B standardizes the workflow around manifests and stable artifact layout.

You should expect each stage to emit:

- an output manifest in `manifests/`
- stage artifacts in `artifacts/`
- restart metadata in `restart/stage_status.json`

Project workflows also write a chained project manifest that records the stage
inputs, stage outputs, and the action taken for each stage.


## Prepared Bundles and Cluster Runs

The recommended operational split is:

1. run `prepare` on a workstation that has the full chemistry toolchain
2. copy the prepared output directory to the cluster
3. run `run` and `analyze` from the copied manifests/artifacts

The prepare stage now writes a prepared bundle with per-state artifacts:

- `artifacts/states/<state>/prepared.pdb`
- `artifacts/states/<state>/state_system.xml`
- `artifacts/states/<state>/metadata.json`
- `artifacts/shared/parameter_bundle.json`

In this model:

- `prepared.pdb` is the readable prepared topology/coordinate artifact
- `state_system.xml` is the frozen pure-state OpenMM force-field definition
- `parameter_bundle.json` records provenance, validation metadata, and the
  effective `createSystem(...)` options used during prepare

This is the preferred path for cluster execution because it avoids re-running
small-molecule parameterization on the cluster.


## Dependency Split

For the intended two-environment workflow:

- the prepare machine may need OpenFF, RDKit, AmberTools, and any other
  chemistry-stack dependencies required to parameterize missing residues
- the run/analyze machine only needs the runtime dependencies required to load
  the prepared bundle and execute OpenMM + EVBOpenMM

If a run manifest points to a prepare bundle with `state_system.xml` files,
EVBOpenMM will prefer those serialized systems. If the XML artifacts are absent,
the workflow falls back to rebuilding from the prepared PDB inputs.


## Frozen Force-Field Contract

Prepared bundles are intentionally frozen with respect to the pure-state force
field setup.

That means:

- the serialized `state_system.xml` files are treated as authoritative
- the stored `createSystem(...)` options are provenance for the prepared bundle
- changing the pure-state force-field setup requires re-running `prepare`

Do not expect a prepared bundle to support partial re-parameterization in
place. If you need different `createSystem(...)` behavior, rebuild the bundle
from the prepare stage.


## Recommended User Path

For normal use, prefer this sequence:

1. create or edit the stage manifests
2. run `prepare`
3. run `run`
4. run `analyze`
5. use `status` for inspection
6. use `recover` only when reruns or partial restart are needed

If you already manage a project manifest, prefer `project` plus `status` and
`recover`.
