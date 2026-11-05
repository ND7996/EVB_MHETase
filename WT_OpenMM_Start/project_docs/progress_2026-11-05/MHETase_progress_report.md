# MHETase EVB: progress against the proposal

Progress update | 5 November 2026

The project has a working OpenMM/EVBOpenMM software workflow and a small water proton-transfer demonstration. The MHETase model remains at preparation and parameterization stages. No validated wild-type MHETase EVB barrier or reaction free energy has been obtained.

## The proposal and its scope

The source proposal is MHETase_project_proposal.docx in WT_OpenMM_Start/project_docs. It describes a three-week wild-type study of the overall deacylation event: water attacks the Ser225–TPA acyl-enzyme, Ser225 is regenerated, and TPA is released. His528-mediated proton transfer and the carbonyl-to-oxyanion response must be checked. Acylation and mutants are outside the proposed stay.

## Status at a glance

| Work package | Evidence and current status |
| --- | --- |
| Environment and workflow | Conda instructions, OpenMM/EVBOpenMM integration and operating commands prepared; software checks passed. |
| Small water demonstration | Six-atom endpoints prepared and minimized; independent mapping-FEP replicas executed; profile images generated. |
| Calibration of the water model | Historical fit is unusable; sparse transition-region sampling and an illustrative charge inconsistency remain. |
| Wild-type MHETase model | Mapped coordinates and static audits are documented; compatible production endpoint Systems and complete parameters remain missing. |
| Proposed scientific deliverable | A calibrated, converged and uncertainty-qualified WT deacylation profile has not been delivered. |

## Evidence boundary

This update combines the proposal, repository status/assembly documents, uploaded water-run summaries and CSVs, saved validation diagnostics, and software tests run during this work. Existing WT preparation claims are attributed to those audit documents; they were not all independently rerun here. Laptop runs are described from their uploaded or pasted outputs. Generated analytic regression data are kept separate from molecular results.

# What has been completed

## 1. Reusable software setup

A Python/OpenMM environment was prepared and exercised. The project guide was converted to Conda and aligned with the Linux checkout paths /home/hp/nayanika/github/EVB_MHETase and /home/hp/nayanika/github/EVBOpenMM. Native Git access, dependency imports and dependency consistency were checked. A CPU water-dynamics check verified the engine installation; it did not validate the enzyme force field.

## 2. A small, mapped reaction example

The Water_Bond_EVB_Test example contains six atoms with two water molecules in the reactant and a hydroxide/hydronium description in the product. H2 moves from O1 to O2: O1–H2 breaks and O2–H2 forms. Preparation reports six mapped atoms in each state and two reactive pairs. Both endpoints were independently energy-minimized with finite, reduced energies.

## 3. Mapping-FEP execution and postprocessing

Two independent seeds, 101 and 202, were used. The original uploaded run used 11 windows, 1,000 equilibration steps and 10,000 production steps per window, saving energies every 10 steps at 300 K and 0.25 fs. Its window summaries contain 11,000 samples per replica. Raw-energy collection, CSV export and profile plotting were exercised.

## 4. Code repairs and safeguards

The mismatched PARAMS/builder imports and missing shared atom-mapping helper were fixed. Sampling diagnostics now check internal missing bins and forward/reverse disagreement. Fit validation rejects incompatible targets, undefined fitted energies and unusable candidates even if the optimizer reports success. Provenance checks prevent analysis of records changed after fitting.

## 5. Practical testing and plotting

Targeted refinement can append independent sampling segments at selected existing windows while preserving the originals. A three-hour simulation budget and a separately labeled unfitted preview were added. SVG plotting requires no Matplotlib or six and keeps missing bins disconnected. Twelve regression tests passed on 5 November. A separate analytic harmonic-data integration test recovered synthetic 20/0 kcal/mol targets and exercised fitting/profile/plot code; it is not a water or MHETase result.

At the latest user request, the active README and FEP configs were restored to the original 11-window workflow. Refinement, budgeting and preview remain optional code capabilities; their fields are not part of the restored original FEP config.

# The historical profile: what the image establishes

![Report figure](figures/original_water_profile.png)

*Figure 1. Original uploaded water EVB profile. Each replica is shifted to its own minimum. The disconnected positive-gap region reflects missing profile estimates. This is a diagnostic image from an unsuccessful calibration attempt, not a validated free-energy profile for MHETase.*

The saved candidate used an approximate coupling of 20 kcal/mol and product-state offset of 50 kcal/mol, near the then-default fitting bounds. Its requested targets were a 20 kcal/mol forward barrier and +60 kcal/mol reaction free energy. For the assumed single-barrier profile these are incompatible: the product minimum cannot lie above the forward barrier.

Although optimizer.success was true, best_dg_dagger_kcal_mol and best_dg0_kcal_mol were both null, the objective was 2,000,000, and the fit warned that it could not resolve the transition state or product minimum. Its manually reviewed status therefore did not establish a valid fit.

The plotted peak near 33 kcal/mol is referenced to the lowest plotted minimum, not automatically to the reactant minimum. Neither that peak nor the chosen coupling should be reported as the reaction activation free energy.

# Sampling evidence and remaining limitations

![Report figure](figures/profile_sampling_support.png)

*Figure 2. Replot of the uploaded historical CSVs, with retained bin counts beneath the profile. No missing values were interpolated. The counts are retained analysis contributions; a zero can also mean that individual windows failed the per-bin minimum count.*

| Separate dense validation run | Seed 101 | Seed 202 |
| --- | --- | --- |
| Windows / saved samples | 66 / 66,000 | 66 / 66,000 |
| Internal unresolved bins | 3 | 4 |
| Maximum edge disagreement (kcal/mol) | 0.7241 | 2.2858 |
| Fit-ready under current checks | No | No |

The dense validation used 2,000 equilibration and 10,000 production steps per window, with closer lambda spacing around the observed jump. Both replicas still lacked support around roughly 90–130 kcal/mol; seed 202 also exceeded the 2 kcal/mol disagreement threshold. Increasing window density alone did not remove the gap. The analysis requires at least 20 samples from an individual window in a bin before retaining that contribution.

Additional static issue: the current toy input charges sum to 0.0 e in the reactant and −0.5 e in the product. A fixed-atom proton-transfer model must conserve total charge. These illustrative charges require correction and revalidation before scientific interpretation. This report identifies the issue without changing the model inputs.

Longer and shorter trial lengths and targeted refinement were introduced, but the available evidence does not show a converged molecular water fit or a successful longer laptop run. Faster execution is not evidence of better sampling; missing bins must remain visible.

# What is lacking relative to the MHETase proposal

| Required deliverable | What remains to be completed |
| --- | --- |
| Compatible WT endpoint Systems | The P3 assembly/status documents report no approved R/P production System pair. Coordinate files and audit-only systems do not supply production force fields. |
| Product-state parameters | Complete reviewed TPA charges and compatible bonded, Lennard-Jones, improper, boundary and exception terms; regenerated Ser225/P3 Ser183 also needs source-consistent integration. |
| Disulfide reconciliation | Five disulfides need consistent topology, charges, bonded terms and exclusions/1–4 treatment. Existing P3 FFLD/OPLS and separate paper-Amber routes must not be mixed. |
| Chemical endpoint definition | Finalize protonation, transferred hydrogen mapping, total charge/ions and a consistent atom inventory. |
| Mechanism-resolving references | Mapped reactant/path/product energies and observables for water attack, Ser cleavage, His528 relay and carbonyl-to-oxyanion change. |
| Calibrated reactive surface | Fit and sensitivity-test Morse/soft-pair terms, relative state offset and coupling against appropriate references. A barrier number alone does not determine the Hamiltonian. |
| Production sampling and uncertainty | Stable enzyme endpoint equilibration; independent WT mapping replicas; overlap, autocorrelation/effective sample size, uncertainty and convergence analysis. |

## Keep reference targets separate

The proposal quotes 18.22 kcal/mol from Platero-Rochart et al. as a steered QM/MM work-based barrier comparison, and 19.8 ± 0.10 kcal/mol plus a separate +2.6 ± 0.07 kcal/mol reaction free energy from Knott et al. These method-specific literature values describe enzyme deacylation. They are not water-test targets, and none is the numerical value of the EVB coupling. Literature values are repeated here as stated in the proposal, not independently re-derived.

## Recommended next order

First audit and repair the small model’s chemical consistency, then choose a sampling strategy that resolves the missing region and verify it with independent replicas. In parallel, complete a single compatible WT endpoint parameter route and mechanism-resolving references. Only then calibrate, validate and sample the enzyme EVB surface. If those prerequisites remain unavailable, report the validated preparation and software deliverables rather than claiming a completed WT energy profile.

# Mechanism figures from the proposal and source record

![Report figure](figures/proposal_image1.png)

*Figure 3. MHETase active-site view already embedded in the proposal, attributed there to Platero-Rochart et al. (2023), Figure 1A. It locates the acylated Ser225, His528, nearby residues and water-positioning distances. It is a literature/context image, not a new simulation snapshot.*

![Report figure](figures/proposal_image2.png)

*Figure 4. Reaction scheme already embedded in the proposal, attributed there to Platero-Rochart et al. The tetrahedral drawing is a mechanistic depiction; it does not establish a stable intermediate or validate the present two-state EVB path.*

## Files used for this update

Proposal: WT_OpenMM_Start/project_docs/MHETase_project_proposal.docx. WT status: docs/current_status_and_next_steps.md and docs/P3_ENDPOINT_SYSTEM_ASSEMBLY_MANIFEST.md under WT_OpenMM_Start. Water evidence: Water_Bond_EVB_Test/outputs/configs/, outputs/fit/fit_candidate.json, outputs/profile/replica_*/, docs/dense_sampling_validation.json, inputs/water_test_parameters.json and tests/.

Historical uploaded results were introduced in commit f553176. The original README/FEP settings were restored in f29caa4. This update does not replace those historical results or create new production simulation data.

## References carried forward from the proposal

Platero-Rochart et al., JCIM (2023), DOI: 10.1021/acs.jcim.3c00772. Knott et al., PNAS (2020), DOI: 10.1073/pnas.2006753117. Palm et al., Nature Communications (2019), DOI: 10.1038/s41467-019-09326-3.

