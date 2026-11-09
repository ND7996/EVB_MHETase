# Water-test revision responding to supervisor comments

Date: 9 November 2026. Source: `WT_OpenMM_Start/project_docs/MHETase_proposal_comment_ranges_yellow.docx`, embedded Word comments by Jordi Villà i Freixa. The main proposal DOCX and the separately updated DOCX did not contain Word comments. The annotated yellow-range document did.

The user selected a fast, small symmetric proton-exchange **software test**, rather than a bulk-water benchmark. This revision changes only the water test; it does not prepare or run an enzyme model.

| Comment | Request | Change and remaining limitation |
| --- | --- | --- |
| 11, 14 | Define exactly which proton-transfer step and species are modeled; show the mechanism. | Replaced six-atom autoionization with seven-atom H3O+ + H2O → H2O + H3O+. Both endpoints are +1 e. Added a labeled mechanism/atom table and explicit exchange permutation. This is a cluster, not bulk-water Grotthuss transport. |
| 13 | A 20/30 kcal/mol target is not justified as a water proton-transfer barrier; examine the suggested literature. | Removed preset physical barrier targets from the current fitting template. Preserved historical settings separately. No new physical barrier is claimed. A method-matched reference and validated parameters are still needed. No claim is made that the cited supplementary tables were independently reproduced. |
| 12 | Explain the 0.25 fs timestep. | Added a reproducible fixed-duration NVE check at 0.25/0.5/1 fs and three mapping weights. Selected 0.5 fs for the toy pilot because it passed the stated energy screen; 1 fs failed at both endpoints. Longer integration/sampling convergence remains open. |
| 16 | Investigate gaps using window placement and sampling. | Ran two new 11-window replicas of the corrected reaction definition. Both had no internal missing bins under the configured diagnostic. This does not establish physical accuracy or long-time convergence. Old records are blocked from reuse by input/driver fingerprints. |
| 17 | Consult Voth/Hynes for real water tests. | Explicitly separated this software exercise from a validated aqueous proton-transport benchmark. A Voth/Hynes-based bulk benchmark still requires a selected published reactive model, matching conditions and a reproducible parameter source. |

## Additional implementation fixes

- Builder now derives the atom count/elements from the input instead of hard-coding six atoms.
- Input audits check charge conservation, PDB/parameter bond agreement, atom identity, and bonded connectivity of angle terms.
- Mirrored endpoint and mapping energies agree to numerical precision; this tests the intended symmetry of the implementation.
- Removed the unnecessary runtime `EVBOPENMM_SRC` requirement once EVBOpenMM is installed.
- Old relaxed systems and raw samples cannot silently be reused after the chemical model changes. Archived figures remain historical.
- Default quantitative fitting remains blocked until suitable targets are supplied. Explicit exploratory tools remain labeled unvalidated; they cannot supply missing physical reference data.

## Validation and what it does not establish

OpenMM 8.6.1, Reference platform; EVBOpenMM commit `dedf301eb9b0021a4be200327cea53f5b7f034c6`.

Both pure-state initial energies were −102.768603 kJ/mol and decreased to −108.211048 kJ/mol. For the 1 ps integration screen, the maximum energy deviation divided by N_atoms*kBT was 0.00382 at 0.25 fs, 0.01527 at 0.5 fs, and 0.06692 at 1 fs. The screen threshold was 0.05; the 1 fs endpoints failed. This screen was defined before running the comparison and is not a chemical validation criterion.

The fast pilot used 11 windows, 500 equilibration and 4,000 production steps/window, 0.5 fs, 300 K and seeds 101/202. Each replica produced 4,400 frames and 36 resolved bins with no internal holes. Maximum edge disagreement was 0.5406 and 0.5156 kcal/mol. Both passed the minimum sampling diagnostic.

The unfitted preview, using the existing illustrative 10 kJ/mol coupling and zero offset, reports toy-model forward barriers around 16.2 and 16.6 kcal/mol, with reaction differences −0.308 and +0.221 kcal/mol. These numbers do **not** reproduce a physical few-kcal/mol water-transfer benchmark. The remaining mismatch is not solved by relabeling the curve or fitting a guessed target. A defensible physical model/reference protocol is a separate necessary step.

Evidence: `validation/model_audit.json`, `validation/timestep_check.json`, `validation/relaxation_summary.json`, `validation/sampling.json`, saved unfitted CSVs and `figures/symmetric_trial_preview.svg`. Raw records are retained in the execution workspace; no new enzyme calculations or proposal edits were performed.

## References and scope

- Supervisor-suggested article: *Intrinsic Barriers for Proton-Transfer Reactions*, JACS 118(51), 12886, linked in comment 13: https://pubs.acs.org/jacsat/article-abstract/118/51/12886/68523/Intrinsic-Barriers-for-Proton-Transfer-Reactions . Its intrinsic/apparent barrier definitions are not automatically equivalent to a free-energy barrier for this isolated toy cluster.
- Voth, G. A. *Computer simulation of proton solvation and transport in aqueous and biomolecular systems*. Accounts of Chemical Research 39(3), 143–150 (2006). https://doi.org/10.1021/ar0402098 . Listed in the annotated proposal; cited for the distinction between a small software test and reactive bulk-water modeling.
- The supervisor also suggested James Hynes; no single Hynes model/protocol is selected by the comment. That choice and implementation remain open for a future physical benchmark.

Enzyme mechanism, enzyme atom labeling, citation formatting and literature-estimator comments are outside this water-only revision.
