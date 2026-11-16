# MHETase two-step deacylation: current inputs and EVB/FEP preparation plan

Updated 16 November 2026. This chapter defines the scope of **EVB_MHPet**. It supersedes treating the existing net R→P endpoint pilot as a validated implementation of both elementary deacylation events. Earlier water/Kemp work remains methodological background, not MHETase calibration.

## Scientific objective and reference mechanism

We will investigate deacylation of the Ser225–TPA acyl-enzyme, following the two-event mechanism reported by Pinto et al., ACS Catalysis2021, DOI10.1021/acscatal.1c02444. Event1 activates water through catalytic-base proton transfer and forms the tetrahedral state TI2. Event2 collapses TI2, cleaves the acyl-C–Ser-O bond and restores Ser-OH while releasing TPA. These are not the overall acylation/deacylation stages of MHET hydrolysis.

The state correspondence is **AEI=RS1; TI2=PS1=RS2; final Ser+TPA=PS2**. The corresponding paper transition states are **TS3** and **TS4**, because its TS1/TS2 belong to acylation. Three chemical-state definitions are therefore needed even if the numerical calculation uses two separate two-state EVB legs. A transient intermediate need not be a long-lived, independently equilibrated physical species; its diabatic representation and the combined adiabatic path require validation.

## Source-dependent proton-relay chemistry

Local Ser183, His486 and Asp450 correspond to paper Ser225, His528 and Asp492. The existing R structure contains neutral delta-protonated His; the supplied path snapshot has HIP and places the mobile water proton on His NE2. R water H2 maps to path His HE2 and final Ser HG; the Pinto illustrations use their own water-H labels. These are atom-name conventions, not evidence that different nuclei should be created or deleted.

Pinto SI S31 describes His/Asp proton redistribution and different behavior between umbrella sampling and the ONIOM stationary optimization. Consequently the path snapshot's HIP assignment must not be assumed to be the validated TI2 microstate. The lab STM unit has charge−2, compared with STP−1: an appropriate compensating proton/charge change on the catalytic environment is needed. HIP/ASP and neutral-His/ASH are charge-balanced alternatives, not interchangeable validated models. All original nuclei, including the transferred protons, must be mapped. Adding a counterion is not a substitute for representing a missing proton transfer.

## What the available structures establish

Full dry R and P geometry candidates are available, each 8,091 atoms. The newly retrieved lab `intermedia_structure.pdb` also has8,091 atoms, and an explicit candidate R/path/P identity map is bijective. This proves identity bookkeeping only. In the path snapshot Cacyl–Owater is1.874 Å, Cacyl–OSer1.749 Å and Cacyl–Ocarbonyl1.225 Å. The last distance remains carbonyl-like; this is not demonstrated to be the tetrahedral minimum. Pinto SI reports an optimized TI2 incoming C–O distance of 1.47 Å.

No full Cartesian TS3 or TS4 reference, TS QM/MM job/Hessian, or validated full-enzyme TI2 topology/System was found in the inspected files. SI Fig S26 is a depiction with selected distances, not a Cartesian input. The paper's second supporting archive contains only MHET.gro/.top and EAI_INT.gro/.top; EAI_INT is a25-atom acyl-residue input, not the complete tetrahedral enzyme. No absent TS file has been fabricated or obtained by renaming the path PDB.

The capped Gaussian fragments have37(STPA),39(STM) and 17(TPA) atoms. Their optimizations and ESP jobs finish normally. Their final Gaussian coordinates are recovered as fragment XYZ files. They are not full enzyme states and are not validated transition structures. The18-atom xTB TPA XYZ is inconsistent with the 17-atom Gaussian job and is excluded from mapping/preparation.

## Charges, parameters and executed classical preparation

STP/STM/TPA Amber libraries and frcmods are present, with 25/27/17 atoms and charges approximately−1/−2/−1. Internal classical parameter coverage is tested separately for all three. The Gaussian charge jobs use B3LYP/6-31G(d,p), Pop=MK; a subsequent RESP-fit provenance and capped-to-uncapped charge derivation are not demonstrated by those logs. SI Table S3 contains residue-summed Hirshfeld/CHelpG populations, not a directly usable per-atom Amber charge library. Its R/TS/P columns refer to AEI/TS3/TI2; P there is PS1, not final TPA/PS2. No TS-specific force-field library is required merely because the reference path has a transition state; validated endpoint/intermediate potentials and path references are the requirement.

A self-contained copy of the lab Amber R/P preparation is provided under this folder. It scopes custom types, retains supplied internal terms, checks peptide interfaces and internal nonbonded/1–4 terms, and builds ff14SB/TIP3P endpoint candidates with shared solvent and ions. Both new classical Systems have84,829particles. These preparations are not two-leg EVB Systems, and they do not create I. Any finite-energy or bounded dynamics check is software validation, not equilibrium or a physical activation prediction.

The aligned561-residue sequence has no substitutions versus its aligned6QZ4 segment and preserves five disulfide-distance pairs. Seven N-terminal reference residues are absent. Calcium present in6QZ4 is omitted from the supplied structures; its treatment, intended pH and protonation must be reviewed with the lab before physical interpretation. Changing the model requires rebuilding all corresponding states and their shared environment consistently.

## QM/MM barriers: what is known and what is still missing

Pinto's author abstract reports the rate-limiting barrier **19.35±0.15 kcal/mol**; SI Figs S8/S9 show the ξ3 TI2-formation profile. The ξ4 collapse profiles in Figs S10/S11, together with the author abstract, support a small local barrier **approximately 2 kcal/mol**. An exact second local scalar/uncertainty and numerical PMF grid were not supplied in the inspected SI, so the exact second target remains null. The ξ4 curves are normalized relative to final products; their peak near23–24 kcal/mol is not the forward TI2→TS4 activation barrier. A common energy origin is needed when combining the two legs.

The Pedro-group manuscript by Platero-Rochart et al., JCIM2023, DOI10.1021/acs.jcim.3c00772, is present in the user's GitHub and was inspected. Its DFTB3/MM sMD/Jarzynski calculation gives an **overall18.22 kcal/mol** deacylation estimate using two simultaneously steered heavy-atom coordinates and 1500 trajectories. It does not supply two separate elementary-step barriers or the missing TS Cartesian files. Its comparison to the earlier Knott DFTB3/MM result around19.8 kcal/mol is method-specific. It must not be mixed with Pinto's B3LYP/MM local targets to manufacture a two-step calibration.

The publisher main/full-text URLs for Pinto returned403 here. The present numerical statements are limited to accessible author metadata and the SI; an unseen exact main-text table is not claimed. For complete calibration, obtain verified local activation and reaction free energies for each leg, consistent path/state definitions, uncertainty, method, temperature, embedding and protonation. Isolated fragment electronic energies cannot simply be subtracted as enzyme free energies: caps, His/Asp, water, stoichiometry and environment must be consistent.

## Planned EVB representation and sequence to FEP

Use two tested two-state legs as the initial implementation plan:

H1 = [[V_R, H12_1], [H12_1, V_I+alpha1]]

H2 = [[V_I, H12_2], [H12_2, V_P+alpha2]]

The lower eigenvalue mixes the two diabatic descriptions for each leg. H12 is coupling, alpha is a relative state-energy shift; neither is the barrier. There are four parameters across the two legs, so two barrier numbers alone do not uniquely calibrate them. Use method-matched reaction/path references and align the shared I energy origin. A global three-state route is an alternative only after appropriate sampling/analysis validation. The inspected EVBOpenMM System accepts multiple states, while its convenient mapping-FEP profile function requires exactly two.

First resolve the I proton microstate and construct a complete I model. Then verify identical atom inventories/maps, charge conservation, shared solvent/ions/box, interface terms and force consistency for R/I/P. Define the actual reactive pairs, carbonyl/oxyanion bond-order response, soft-pair/nonbonded treatment and constraint promotion for each leg. A His/Asp relay can add transient pairs absent from the net R/P graphs. The existing four-net-pair endpoint adapter elsewhere does not implement this two-event mechanism.

After validating/calibrating those potentials, minimize, heat and equilibrate with a documented restraint/ensemble protocol. Implement and test per-leg mapping windows, collect both diabatic energies and relevant geometric coordinates, then inspect overlap, effective sampling and forward/reverse consistency. Extend with independent replicas and convergence checks. Reconstruct an EVB energy-gap free-energy profile; do not infer a barrier from an energy-versus-lambda plot or interpolate gaps to create one. Reaction free energies add only when the shared state and energy conventions agree; rate barriers are measured from their appropriate reactant basins. Taking AEI as zero, TS3 lies at ΔG†1 and TS4 at ΔG1+ΔG†2. The overall profile height is their maximum;19.35 and~2 must not simply be added as a total activation barrier.

## What can be executed now

Install `environment.yml` and run `scripts/two_step_protocol.py --mode audit`, followed by `--mode prepare --run` and the bounded classical `--mode relax --run`. All generated files remain inside EVB_MHPet. The exact commands and output paths are in the README.

The `--mode fep --leg both --run` command is a readiness gate: it reports missing inputs and exits without simulation. It is not an implemented reactive sampler, and a readiness/status flag cannot bypass it. This is the current boundary of the deliverable, not a claim that all inputs for two-step FEP exist.

## Remaining work before two-step FEP

- Validated full TI2 structure/topology and a method-matched His/Asp proton assignment, with complete conserved-nucleus mapping.
- TS3/TS4/path references and quantitative, consistent local barriers and reaction free energies; exact second-step target still unverified.
- Full R/I/P parameter/force checks, calcium/pH/charge-fit review and a shared environment/map for all three states.
- Reactive Morse/bond-order/soft-pair, constraint and nonbonded definitions; reference-calibrated per-leg coupling/offsets.
- Implemented/tested two-leg mapping and analysis, equilibration, overlap, independent replicas and uncertainty/convergence assessment.

## Sources

Pinto et al., ACS Catalysis2021,11,10416–10428: https://doi.org/10.1021/acscatal.1c02444 . SI: https://doi.org/10.1021/acscatal.1c02444.s001 ; data: https://doi.org/10.1021/acscatal.1c02444.s002 .

Platero-Rochart et al., JCIM2023,63,4623–4632: https://doi.org/10.1021/acs.jcim.3c00772 . Manuscript: https://github.com/ND7996/MHETase/blob/main/MHETase/P3_MHETase/MHETase.pdf .

Knott et al., PNAS2020,117,25476–25485: https://doi.org/10.1073/pnas.2006753117 . Detailed source locations, license, hashes and access limits are recorded in `reference/SOURCES.md`, `reference/source_audit.json` and `docs/input_provenance.json`.
