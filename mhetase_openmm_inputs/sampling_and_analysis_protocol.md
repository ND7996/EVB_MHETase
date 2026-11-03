# Input-only sampling and analysis plan

**Planning document only. No preparation, relaxation, FEP, or simulation has been run.** All numerical settings in the manifests are starting placeholders until the state systems and EVB terms are validated.

## Keep the three coordinates distinct

- **Paper reaction coordinates:** the QM/MM study steered water O toward acyl carbon C1 (RC1) while separating Ser225 O1 from C1 (RC2). These describe geometric progress along the chemical reaction.
- **EVB mapping lambda:** the FEP schedule mixes the reactant and product state Hamiltonians. Lambda is a sampling parameter, not a distance, time, or direct reaction progress coordinate.
- **Diabatic energy gap:** the difference between the R and P state energies at sampled configurations. This is a useful diagnostic for mapping-window overlap; it is not either paper distance and is not automatically a reaction coordinate.

## Stage 0 — close the model-readiness gates

Before making run manifests, complete the product-state system and chemistry checks in `readiness.md` and `product_state_parameterization_plan.md`. Confirm identical particle inventory and mapping in R and P, chemically valid endpoint protonation, reconciled charges and nonbonded/bonded terms, all four mapped reaction bonds, and an explicitly restricted QM region. `build_mhetase_evb.py` now provides the direct force-scaffold construction path for audited R/P Systems, but it has not been run and it does not provide endpoint relaxation or lambda sampling. The stock workflow still does not directly honor the complete custom force/QM contract.

## Stage 1 — relax the two endpoints independently

Prepare and relax R and P as separate physical endpoint systems. Use the `relax_manifest.template.json` as a staged restraint plan inspired by GPX6 `genrelax`, not as an executable stock OpenMM manifest. A practical sequence is solvent/ions first with protein and substrate restrained, then progressively lighter positional restraints, then unrestrained endpoint equilibration. Preserve separate logs, coordinates, energy/force checks, and seeds for R and P. Confirm no bond/geometry distortions, water loss from the active site, or drift in the mapped reactive arrangement.

Do not use an EVB lambda schedule to select or relax the two endpoints: the stock `equilibrate_schedule` interpolates one EVB Hamiltonian and is not endpoint selection.

## Stage 2 — mapping-FEP pilot

After endpoint systems and EVB reactive terms are validated, begin with the existing R-to-P lambda grid only as a pilot. The current template uses 0.0, 0.1, …, 1.0. That spacing is not evidence of adequate sampling. Start with short pilot sampling, then inspect each adjacent pair for overlap in the diabatic energy-gap distributions and for stable, mutually consistent forward/reverse adjacent-window free-energy estimates. Add windows where overlap is weak; extend sampling where estimates vary strongly across blocks or replicas.

Important implementation detail: in the current mapping workflow, `equilibration_steps` and `production_steps` are global settings applied to every window. The schedule is reduced to each window's `state_lambdas`; per-window `steps`, temperature, timestep, and labels are not used by that run path, so they are omitted from the template. The 0.5 fs timestep, 10,000 equilibration steps, 50,000 production steps, 300 K, and sample interval of 100 in `fep_manifest.template.json` are provisional review values, not validated recommendations for this system.

Run independent replicas with distinct random seeds and separate output/record files. Keep the state systems, lambda values, and global per-window sampling settings matched across replicas. For initial mapping diagnostics, analyze each replica's run record separately; `mapping_fep_umbrella` flattens its input records and is not a replica-grouping analysis. After EVB offset/coupling are calibrated, the repository's `evb_profile_replicas` analysis can take one record file per replica and preserve the replica grouping. Samples from a trajectory are correlated, so report uncertainty using independent replicas and block-aware resampling rather than treating every saved frame as independent.

## Stage 3 — mapping-FEP diagnostics

Use `analyze_manifest.template.json` for mapping-FEP diagnostics only. Review per-window sample counts and energy-gap distributions, adjacent-window forward/reverse estimates, and whether added sampling or lambda windows change the results. Investigate poor overlap and hysteresis before interpreting an integrated free-energy difference. This analysis does not by itself produce the paper's RC1/RC2 surface or a calibrated EVB barrier.

## Stage 4 — calibrate and evaluate the EVB profile

Only after stable sampling and suitable reference data exist, fit the EVB state offset(s), coupling, and reactive bond terms to method-matched QM/MM reference information for this same reaction and environment. Ideally the reference should constrain the reaction profile and endpoint energy difference, not just one barrier value. Then create a separate, explicit EVB-profile analysis manifest with the fitted offset and coupling supplied and documented. In the current analyzer, omitted offset and coupling are interpreted as zero; the existing profile-analysis template must therefore not be used as a calibrated profile.

The paper's reported 18.22 kcal/mol value is a barrier estimated from steered QM/MM trajectories and a nonequilibrium work analysis. It is a comparison target with methodological uncertainty, not a standalone fit datum and not a source for guessed EVB Morse parameters, coupling, or state offset. The paper's 600 kcal mol⁻¹ Å⁻² steering constant is likewise a restraint setting for its geometric pulling protocol, not an EVB parameter.

## What to report

For a defensible first result, retain and report: endpoint validation evidence; exact state and atom mapping; QM-region and reactive-term definition; lambda schedule and per-window sampling; replica count and seeds; gap-overlap and forward/reverse diagnostics; block/replica uncertainty; fitted reference data and parameter values; and sensitivity to lambda density, sampling length, and parameter changes. Distinguish clearly between mapping-FEP diagnostics and a calibrated EVB free-energy profile.
