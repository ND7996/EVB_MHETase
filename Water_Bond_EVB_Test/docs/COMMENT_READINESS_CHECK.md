# Comment and run-readiness check — 9 November 2026

Historical toy-result files mentioned below were removed from the current checkout at the user’s request. The current model and retained native-reference fixtures are described in [VOTH_REFERENCE_CALIBRATION.md](VOTH_REFERENCE_CALIBRATION.md).


## Run readiness

**Yes: the seven-atom symmetric hydronium/water software test is runnable.** Use the revised README and a fresh `outputs/proton_exchange_trial` directory. Preparation, endpoint minimization, the timestep screen, two pilot FEP replicas, diagnostics and unfitted preview have been exercised. Input/driver hashes match the saved validation evidence. The bulk-water benchmark and a quantitatively calibrated physical barrier are not complete.

`WT_OpenMM_Start.zip` was removed from the current repository tree at the user's request. The extracted project folder, Amber endpoint XML gzip files, supervisor-comment documents and water inputs remain. No water command referred to the ZIP.

## Are all supervisor comments answered?

**No: distinguish implemented software changes from scientific closure and proposal editing.** Source comments are the embedded Word comments in `WT_OpenMM_Start/project_docs/MHETase_proposal_comment_ranges_yellow.docx`.

| ID | Subject | Status |
| --- | --- | --- |
| 0 | Missing mechanism schemas | Enzyme/proposal scope. Existing revised proposal contains mechanism figures; not an additional water-code deliverable. |
| 1 | Expand acronyms at first occurrence | Proposal editorial scope; not a run-readiness requirement. |
| 2 | PET hydrolysis product description | Enzyme/proposal scope; not altered in this water-only revision. |
| 3 | Repeated acronym-expansion request | Proposal editorial scope. |
| 4 | High-quality reaction mechanisms | Enzyme proposal has figures; new water mechanism/atom labels are now supplied separately. Final proposal layout/cross-references still need editorial reconciliation. |
| 5 | Identify the enzyme reaction step | Enzyme/proposal scope; no new enzyme mechanism validation was performed. |
| 6 | Figure 1 numbering | Proposal editorial scope. |
| 7 | Identify figure's source paper | Proposal editorial scope. Existing captions name Platero-Rochart et al.; citation consistency is not a simulation pass criterion. |
| 8 | Explain ML/steered-data provenance of the literature barrier | Open source-verification/reconciliation item. Existing proposal distinguishes Jarzynski estimates and ML prediction; this water revision did not independently settle the supervisor's estimator wording. |
| 9 | Define C1/O2 and atom names | Existing proposal has an enzyme atom table. New water README has its own O1/O2/H1–H5 table, explicitly separate from enzyme labels. |
| 10 | Explain the EVB method | Enzyme/proposal scope; not altered here. |
| 11 | Identify what reaction the water test represents | Implemented: seven-atom H3O+ + H2O exchange, not the old neutral-water autoionization reaction. |
| 12 | Justify the tiny timestep | Implemented integration screen at 0.25/0.5/1 fs. Selected 0.5 fs for the toy pilot. Long-time convergence is still not established. |
| 13 | Reject unjustified high water barriers; examine literature | Partially addressed: removed preset physical barrier targets and documented illustrative model limits. A matching reference and calibrated force field remain open. The toy preview's ~16 kcal/mol is not a validated few-kcal/mol water benchmark. |
| 14 | Define exact species, mechanism and near-zero reaction difference | Implemented for the selected small software test: seven atoms, +1 e both states, exchange symmetry and a labeled mechanism. Sampled endpoint differences are diagnostic checks, not physical reference data. |
| 15 | Figure numbering and cross-references | Proposal editorial scope; current historical proposal sections may still describe the six-atom model and require reconciliation with the revised water README. |
| 16 | Resolve the profile gap with sampling | Addressed at pilot level: both revised replicas have no internal missing bins and pass configured overlap checks. Convergence and uncertainty remain open. |
| 17 | Use Voth/Hynes for a real water benchmark | Open for a physical benchmark. The user selected a small illustrative cluster, not bulk-water MS-EVB. A published model/protocol and parameter source must still be selected for that goal. |
| 18 | Single reference block | Proposal editorial scope; not reapproved here. |
| 19 | Duplicate Palm reference | Proposal editorial scope; not reapproved here. |
| 20 | Cite or remove Sagong reference | Proposal editorial scope; not reapproved here. |

This is an inventory and scope check, not a claim that the supervisor has accepted every response. Water implementation details and the exact limitations are in `SUPERVISOR_WATER_REVIEW.md`. The enzyme/proposal-only comments were not silently marked resolved or changed while the user is focusing on water.

## Start now

After pulling, activate the Conda environment that has OpenMM and EVBOpenMM installed. From `Water_Bond_EVB_Test`, follow the README starting with:

```bash
python scripts/water_protocol.py --mode prepare --output-dir outputs/proton_exchange_trial
python scripts/audit_water_model.py --output outputs/proton_exchange_trial/model_audit.json
```

Then run endpoint relaxation, timestep check, FEP, diagnose and preview using that same output directory and the `configs/trial_*.json` files. Do not reuse old six-atom relaxed systems or raw records. No physical fitting target is supplied.
