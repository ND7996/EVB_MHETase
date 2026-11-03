# MHETase EVB/OpenMM preparation package

**Start here:** [P3_OPENMM_BUILD_AND_RUN_GUIDE.md](../P3_OPENMM_BUILD_AND_RUN_GUIDE.md) gives the exact P3 build order, the D:\EVBOpenMM source-checkout setup, input inventory, and current scientific blockers. The complete EVB model is not yet built; see the guide before using any template.

## Requested target: P3-native route

The requested Erasmus project target is the **P3 structure set** with the checked-out OpenMM EVB code at `D:\EVBOpenMM\src`. Start with:

1. `P3_OPENMM_EVB_STEP_BY_STEP.md` for the complete P3 build order and PowerShell commands.
2. `MHETASE_P3_OPENMM_EVB_RUNBOOK.md` for detailed parameter, mechanism, fitting, and validation gates.
3. `current_status_and_next_steps.md` for the current blockers and resume point.
4. `p3_parameter_transfer_ledger.md` / `.json` for the 8,091-atom R-to-P parameter handoff.
5. `p3_reactive_region_ffld_term_audit.md` / `.json` for R bonded records touching product TPA/SER183.
6. `D:\MHETase\P3_outputs\solvation_candidate\README.md` and `solvation_coordinate_audit.md` for the shared, coordinate-only PDB solvent candidate.
7. `p3_histidine_relay_microstate_audit.md` for the R/I/P His528-proton atom map and two-state fidelity gate.
8. `P3_TWO_STATE_MECHANISM_FEASIBILITY.md` for the paper steering coordinates, current EVB reactive-pair limits, and mechanism-validation requirements.

The OpenMM checkout is selected by setting `EVBOPENMM_SRC=D:\EVBOpenMM\src`; the P3 scripts verify the imported module path. `p3_static_prep.ps1` regenerates structural and audit-only artifacts. It does not create production state Systems or run a molecular simulation.

## Current readiness

The P3 atom map and candidate endpoints exist. A shared-solvent coordinate-only pair is prepared as 84,699-atom PDB files with an extended map and a read-back audit; this does not provide water/ion parameters or OpenMM Systems. Added waters are split across chains W/X/Y; His486 retains the supplied PDB label HIS with HD1 and without HE2, corresponding to the paper-reported neutral delta-protonated HID tautomer; force-field template compatibility still needs review. The 8,091-row dry-solute parameter ledger identifies 28 product TPA/Ser atoms that need product-state parameters and 8,063 possible unchanged-environment reuse candidates. The audit-only R System is unhydrated and combines sources; it is not approved as an EVB diabat. No production P3 R/P System pair, validated reaction-reference data set, or fitted/reviewed EVB parameter record exists. Therefore the full calibrated EVB model is **not built**. The next gating work is to reconcile the CYX patch terms/total charge with the P3 FFLD lineage, generate compatible TPA/product-Ser parameters, add validated water/ion and cross-interaction terms to both endpoints, and calibrate/validate the EVB surface.

The endpoint relaxation and mapping-FEP drivers require reviewed configs and explicit `--run`; their current configs are intentionally blocked because production R/P Systems and the P3 fit record are absent. The complete ordered workflow and commands are in `D:\MHETase\P3_OPENMM_BUILD_AND_RUN_GUIDE.md` and `P3_OPENMM_EVB_STEP_BY_STEP.md`. Use `D:\EVBOpenMM\src` via `EVBOPENMM_SRC` and `PYTHONPATH`; the P3 adapters are written against that checked-out API, not a generic stock `prepare` workflow. No QM, minimization, MD, or FEP was run.

Solvation needs a P3-specific integration step: the current `EVBSystem.solvate_states()` path rebuilds Systems through force-field templates and does not preserve all custom prebuilt bonded terms. See the solvation compatibility section in `P3_OPENMM_EVB_STEP_BY_STEP.md` before preparing a periodic box.

## Separate Amber-family route

`OPENMM_EVB_STEP_BY_STEP.md` is a legacy Amber/GAFF workflow reference, not the active P3 build path. It now begins with a route notice and links back to the P3 guide. Use it only when intentionally evaluating the separate Amber route.

The files `MHETASE_EVBOPENMM_FULL_SYSTEM_WORKFLOW.md`, `build_mhetase_evb.py`, and `readiness.md` document a separate paper-derived Amber-family route. Do not combine its Systems or parameters with the P3/OPLS adapter. See `forcefield_parameter_provenance_reconciliation.md` and the current status file when comparing the alternatives.

## Additional P3 and literature audits

- build_p3_tpa_ffld_handoff.py and the two P3-coordinate TPA SDF files provide geometry/topology handoff inputs only; they assign no force-field parameters.
- external_reference/PEDRO_JCIM_SI_AUDIT.md records the official ACS SI content/checksum audit and the unresolved data-statement discrepancy.

## Reaction reference inputs

- `external_reference/KNOTT_PNAS_SI_AUDIT.md` audits the official Knott PNAS supporting archive and its umbrella-sampling protocol details.
- `external_reference/p3_literature_validation_targets.json` stores the Knott PMF and Pedro SMD numbers as comparison-only validation targets. These are not EVB parameter values or a fitting dataset.

## Mechanism-path diagnostics

`p3_reaction_geometry_reporter.py` is wired into the blocked P3 mapping-FEP runner. When a reviewed run is eventually authorized, every replica will write lambda-tagged, per-sample distances for the two paper C–O coordinates, the H2/His/Ser relay, and C1–O2. This records path geometry without a full-system DCD; it does not itself calculate a 2D free-energy surface.


- `evbopenmm_ffld_pipeline_capability_audit.md/.json` distinguishes EVBOpenMM's FFLD parser/system patcher from an atom-typing engine; the current P-side FFLD file is invalid and no `ffld_server` is on PATH.
