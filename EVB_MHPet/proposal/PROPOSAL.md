# MHETase two-step deacylation: reviewed implementation and remaining validation

Updated 17 November 2026. This proposal covers only the MHETase two-step deacylation project in EVB_MHPet. The lab Amber inputs and updated Claude handoff have been merged into a provisional, reproducible two-leg workflow. This supersedes treating the one-step net R→P pilot as both elementary deacylation events. The proposal contains no separate model-system or workshop case studies.

## Progress at a glance

| Work package | Current status | Evidence or next requirement |
|---|---|---|
| Lab structures, libraries and force-field inputs | Available and integrated | Classical R/I/P builders and documented input provenance |
| Classical system construction | Reproduced | 84,829 particles/state; ten Na+; charge and mapped masses conserved |
| Intermediate TI2 | Built provisionally | HIE486/ASH450; geometry, protonation and interfaces still need validation |
| Two-leg reactive scaffolds | Implemented and rebuilt | Five reactive pairs per leg; transferred potential remains provisional |
| Software verification | Passed for tested paths | 42 tests and six-step CPU mapping checks for each leg |
| GPU and long-term stability | Not established | GPU preflight and progressively longer both-leg tests required |
| Meaningful equilibration | Not completed | Short relaxation/smoke checks do not establish equilibrated ensembles |
| Independent FEP replicas | Not completed | At least three independently equilibrated replicas per leg; establish overlap and effective sampling |
| Reference targets | Supplied, partly unverified | Check article transcriptions and figure-reading uncertainty |
| α/H12 calibration | Not completed | Select reference route and fit acceptable sampled records |
| Joined two-step profile and uncertainty | Not completed | Shared-I alignment, validated analysis and replica uncertainty |

Current milestone: a reproducible diagnostic implementation is available. The project has not yet reached a calibrated or converged MHETase free-energy result. Software completion and physical validation are tracked separately; a percentage-complete estimate would obscure the remaining scientific work.

## Objective and reaction mechanism

We follow Pinto et al., “Reaction Mechanism of MHETase, a PET Degrading Enzyme,” ACS Catalysis 2021, DOI https://doi.org/10.1021/acscatal.1c02444. Supporting information: https://ndownloader.figshare.com/files/29066110. Published inputs: https://ndownloader.figshare.com/files/29066113. The separate Pedro/Platero-Rochart study is https://doi.org/10.1021/acs.jcim.3c00772; its overall DFTB3/MM result is not a second elementary-step target from Pinto.

The modeled sequence is AEI (R) → TS3 → TI2 (I) → TS4 → products (P), entirely within deacylation. Local Ser183/His486/Asp450 correspond to paper Ser225/His528/Asp492. In leg 1, water attacks the acyl C, one water proton moves to His NE2, and the His ND1 proton moves to Asp OD2. The provisional TI2 microstate is HIE486/ASH450. Leg 2 breaks the acyl–Ser bond, transfers the His NE2 proton to Ser O, and returns the Asp proton to His ND1.

## Inputs and work completed

Classical R/P and the new provisional I rebuild from the included inputs. Each solvated state has 84,829 particles and ten Na+ ions, with net charge approximately zero. All-particle R→I and I→P maps are bijective and conserve mapped masses. Both mobile proton identities are explicit; proton relocation does not create or delete nuclei.

The path coordinate frame is aligned to R and reactive residues are spliced into the R environment; missing local bonds/interface terms are patched. The STM library's backbone names and state-specific CIF residue labels are handled. This establishes reproducible bookkeeping, not a validated TI2 structure. The short starting relaxations and solvent overlap reports are not equilibrated enzyme trajectories.

Two EVBOpenMM scaffolds rebuild with five reactive pairs per leg, periodic PME, real periodic box and Amber Lorentz–Berthelot combining. Topology validation raises on errors. All 42 tests and both six-step CPU mapping smoke checks pass; these are software checks only. New endpoint energy comparisons do not prove an identical dispersion offset (leg 2 differs by about 3.28 kcal/mol between endpoints after reactive replacements); term decomposition remains necessary. Literature Morse and soft-pair candidates are recorded with analogue labels. Their source is Bauer et al., Org. Biomol. Chem. 2016, DOI https://doi.org/10.1039/C6OB00060F; SI https://www.rsc.org/suppdata/c6/ob/c6ob00060f/c6ob00060f1.pdf. These are transferred from an OPLS epoxide-hydrolase model, so chemical transferability and source dimensional conventions still require validation.

The review corrected an NVT barostat bug: zero pressure was previously used to mean disabled. Heating now uses zero barostat frequency; NPT is activated separately. Additional checks protect atom order, finite coordinates, equilibration provenance, completed records, unique replicas, coverage and fit serialization. See docs/REVIEW_2026-11-17.md for independently executed checks and supplied-versus-new evidence.

## Reference targets and their status

The handoff transcribes local barriers of 19.35 ±0.15 kcal/mol for leg 1 and 1.86 ±0.08 for leg 2, and an overall reaction free energy of −10.46 ±0.04. Leg-1 ΔG≈+11.36 is read from Fig. 8, with about ±0.4 kcal/mol reading uncertainty; leg-2 ΔG≈−21.82 is derived from the overall change. Their uncertainties are correlated. The new article/figure transcriptions could not be independently verified in this review: the article PDF is absent from the ZIP and fresh publisher/SI requests returned HTTP 403. They are retained provisionally, with explicit provenance in reference/pinto2021_targets.json, pending article-page and hash verification.

The reference's statistical uncertainties are not uncertainties on this transferred Amber EVB model. Fitting an enzyme profile to these targets cannot then be described as predicting that same profile. An alternative aqueous calibration needs its own model and suitable reference data, which are not yet present.

## Sampling, fitting and combined profile

Each leg uses the Hamiltonian [[V1,H12],[H12,V2+α]]. H12 is the off-diagonal mixing energy and α the state offset; neither equals the activation barrier. Morse alpha is a different inverse-length parameter. Mapping windows sample λV1+(1−λ)V2 and save both diabatic energies; fitting/reweighting reconstructs the EVB profile only where sampling supports it.

The GPU guide gives preparation, bounded relaxation, preflight, both-leg smoke tests, restrained NVT/NPT equilibration, independent mapping replicas and fitting commands. Diagnostic defaults are 0.25 fs flexible-bond dynamics, 51 windows and 20 ps production/window. These are starting heuristics, not production recommendations. At least three independently equilibrated replicas per leg, adequate gap overlap, decorrelation/effective sample size, forward/reverse consistency and time-extension tests remain necessary. GPU execution and long stability have not been established by this CPU review.

Fitting now records optimizer/target/profile failures and replica parameter spread, while refusing incompatible or duplicated records. It has not yet been validated on real converged two-leg datasets. Automatic restart of partially collected energy records is not implemented; periodic checkpoints/energies and DCD are diagnostic output.

The scaffold omits long-range dispersion correction. This is position independent at fixed volume but can be state dependent and changes with volume; it is not solely a constant-pressure concern. Its energy convention must be reconciled across replica boxes and the shared intermediate. A conditional level-assembly tool is now implemented and reports replica SD and SEM separately, but physical shared-I profile validation is still pending. Uniform energy-zero shifts cancel within a leg and must not be added to its reaction free energy. The supplied I energy mismatch changes with geometry; it requires matched Hamiltonians or a sampled free-energy correction, not a single endpoint offset. With a consistent convention, I=ΔG1, TS3=ΔG†1, TS4=ΔG1+ΔG†2 and P=ΔG1+ΔG2 relative to R=0. Local barriers must not be added.

## Still required before a meaningful two-step result

- Obtain and independently check the article pages/figure underlying the new targets; retain source hashes and figure-reading uncertainty.
- Validate the intermediate geometry, reactive-residue interfaces, protonation and bond-order changes against appropriate reference data. TS3/TS4 Cartesian references are absent; EVB execution need not start at a TS, but path validation remains necessary.
- Validate transferred Morse/soft-pair terms and reconcile dispersion/state-energy conventions. Literature transfer alone does not prove that additional QM/reference validation is unnecessary.
- Execute GPU preflight and progressively longer both-leg stress tests, equilibration and at least three independent replicas per leg; inspect overlap, hysteresis, effective sampling and replica uncertainty.
- Calibrate α/H12 with an explicit reference route, validate fitted profiles and validate the physical shared-intermediate assembly. No calibrated MHETase barrier or long production run is claimed.

Calcium remains excluded by the chosen model scope. The separate one-step lane is untouched. Only inputs, scripts and small audit evidence are merged; full Systems, trajectories and MD results remain outside Git.

## Next execution milestones and deliverables

- First, verify the reference targets and review TI2 geometry/protonation and transferred potential conventions. Deliverable: approved model/reference record with documented limitations.
- Next, follow RUN_ON_GPU.md for preflight, both-leg stress tests and equilibration. Deliverable: stable trajectories and reviewed density, energy, active-site geometry and aligned RMSD diagnostics.
- Then collect at least three independent mapping replicas per leg, extending or refining windows according to measured overlap and effective sampling. Deliverable: complete diabatic-energy records and convergence/uncertainty diagnostics.
- Finally calibrate both legs, validate fitted profiles and reconcile the shared-I energy origin. Deliverable: a two-step profile with per-leg reaction energies, local barriers and independent-replica uncertainty, clearly distinguished from its calibration targets.

The immediate practical entry point is EVB_MHPet/RUN_ON_GPU.md after preparation in README.md. Wall time must be benchmarked on the available GPU; no overnight or cluster-production completion time has yet been established.

## Second handoff review: additional progress

The second Claude handoff adds MBAR/BAR sampling diagnostics, effective-sample estimates, forward/reverse work comparisons, intermediate/dispersion reports and conditional level assembly. The assembler’s incorrect post-hoc shared-I offset was removed, unknown uncertainty is preserved, and SD is distinguished from SEM. Synthetic analysis tests assess known free energies, poor overlap and correlated samples; they are not new MHETase production results.

The new source-pattern report and SI vector extraction are retained as supplied evidence. PDFs are still absent, so the new figure-derived +11.58/−22.04 kcal/mol alternatives have not replaced canonical targets. Local curvature agreement does not validate transferred reactive potentials; reported geometry and torsion findings still need physical review. The shared-I Hamiltonian mismatch remains a specific blocker to a validated joint profile. Calibration-route selection and all meaningful GPU equilibration/replica sampling milestones remain pending. See docs/REVIEW_CLAUDE_REVISION2_2026-11-17.md.
