# GPX6 `genrelax` / `genfeps` to MHETase OpenMM inputs

**Purpose:** prepare the MHETase input design using the lab's GPX6 handover workflow as a process reference. This is a static translation only. Nothing here runs Q, OpenMM, EVB, or molecular dynamics.

## Source reviewed

The GPX6 project is at `D:\PhD_Thesis\GPX6`. Relevant source files are:

- `input/genrelax.proc`, `input/selgenrelax.proc`
- `input/genfeps.proc`, `input/humangenfeps.proc`, `input/humanselgenfeps.proc`
- `input/fep/GPX6_wthumancys.fep`, `GPX6_wthumansec.fep`
- `prep_scripts/minim.ipynb`, `prep_scripts/fep.ipynb`
- `Project_1_GPX6_Lab_Handover_Protocol.pdf` at `D:\Project_1_GPX6_Lab_Handover_Protocol.pdf`

The handover protocol explicitly says to recover unresolved settings from generated inputs and completed logs, and that a generated input is not a completed calculation. This package follows that rule: unverified MHETase values stay unresolved.

## What the GPX6 recipes actually specify

### Relax-input generation (`genrelax`)

The notebook calls `q_genrelax.py` with a selected `.proc`, the solvated PDB and topology, an FEP file, an output directory, and a run-script template. In the inspected `minim.ipynb`, the paths point to `HUMAN/level19`, and the command selects `GPX6_wthumansec.fep`; this is a species/selenocysteine-specific notebook choice, not a general MHETase setting.

The generic `input/genrelax.proc` has a 0.1 K general temperature, 0.1 fs general timestep, several short solvent-settling stages with 20 kcal/mol sequence restraints, then long 50,000-step stages at 0.5 fs with the same restraint, followed by corresponding whole-system minimization stages. Because this is a Q procedure with Q-specific units, force fields, solvent model, and generator semantics, do not copy its temperatures, timestep, restraint constants, or stage lengths into OpenMM as validated MHETase values.

**OpenMM counterpart:** prepare separate R and P endpoint inputs. Each endpoint needs its own audited coordinates and force-field `System`; apply staged positional restraints to the protein/active site while solvent and ions settle, then release restraints in reviewed stages. The existing `relax_manifest.template.json` is a planning record: stock EVBOpenMM's mixed-lambda equilibration is not a substitute for these independent endpoint jobs. The R input can be fully specified only after confirming the existing R XML matches the R PDB. The P input remains blocked until a product PDB and matching audited P system exist.

### Mapping-window generation (`genfeps`)

The inspected `prep_scripts/fep.ipynb` calls `q_genfeps.py` using `humanselgenfeps.proc`, `--frames 51`, `--fromlambda 1.0`, and `--repeats 30`. The procedure's FEP block specifies 20,000 steps per window at a 1 fs timestep (nominally 20 ps/window). It also has staged equilibration, distance restraints, and a GPX6-specific reaction map. The notebook deletes existing `replica*` items before generation; never reuse that destructive cell against a working run directory. The handover notes a separate README/notebook replica-count discrepancy (15 vs 30), so the count must be recorded as a project decision.

The GPX6 `.fep` defines atom types, charges, soft pairs, off-diagonal terms, Morse bonds, changing bonded terms, and state-specific interactions for the GPX6 Cys/Sec–peroxide reaction. Those chemical parameters must not be copied into MHETase.

**OpenMM counterpart:** `fep_manifest.template.json` represents two-state mapping FEP with a lambda schedule, one seed per run record, global equilibration/production steps applied to each window, temperature, timestep, and sample cadence. In EVBOpenMM, lambda is the R/P Hamiltonian mixture; it is not the paper's water-attack or Ser–acyl-carbon distance. Run records should be generated per independent seed only after both endpoint systems, atom mapping, QM selection, reactive forces, and exclusions have passed static audits. The current 11-window/50,000-step entries are placeholders and do not reproduce GPX6's 51-window/20,000-step recipe or establish adequate MHETase sampling.

## MHETase-specific inputs already prepared

- `prepare_manifest.template.json` and `state_preparation_spec.json`: structure and parameter inputs; P state is explicitly missing a force-field system.
- `relax_manifest.template.json`: GPX6-inspired endpoint stages, for planning only; independent custom R/P endpoint driver required.
- `fep_manifest.template.json`: two-state R/P mapping-window blueprint; values are planning defaults.
- `reaction_map.json` and `evb_build_inputs.template.json`: MHETase atom identities, four net bond changes, Morse/soft-pair fields, and calibration placeholders.
- `preflight_checklist.md`: evidence required before any run.

## Required before turning a template into a runnable input

1. Resolve the product endpoint structure, atom/proton assignments, TPA protonation, and R/P total charges.
2. Produce and audit a product-state OpenMM system; confirm particle identity/order/masses and all changed bonded/nonbonded terms.
3. Reconcile the deposited paper's 38-atom explicit `qmmm.in` selection with the reported 39-atom QM region and the link-hydrogen convention. The P3 audit's candidate 39-atom selection is not by itself proof that it is the authors' exact QM partition.
4. Obtain method-matched QM/MM path/surface data that resolves the His528 proton relay and Scheme 1 tetrahedral valence region. Test whether the requested two-state R/P EVB representation captures that path before calling it concerted or mechanistically equivalent; only then fit the reactive Morse terms, soft-pair/exclusion behavior, EVB offset, and coupling. Do not fit them from the paper's steering spring or barrier alone.
5. Choose window density, per-window sampling length, replica count, and timestep from MHETase pilot diagnostics and hydrogen treatment; do not import GPX6 values as if validated.
6. Confirm a custom EVBOpenMM construction path can load the audited R/P systems and apply only the intended QM region. The stock JSON `prepare`/`run` reconstruction path does not yet meet that contract.

**Current status: preparation blueprint only; no workflow was run.**
