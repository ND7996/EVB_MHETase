> Current lab-input update: [Gaussian/Amber audit](LAB_GAUSSIAN_AMBER_AUDIT.md) and [new OpenMM commands](../README.md). The material below describes earlier routes and is retained for provenance.

# MHETase deacylation EVB: current status and next steps

For Linux installation and the single step-by-step operating workflow, use [P3_OPENMM_EVB_LINUX_WORKFLOW.md](P3_OPENMM_EVB_LINUX_WORKFLOW.md). This file records project status and evidence; older machine-specific paths in the audit history are not run instructions.

Updated: 3 November 2026  
Primary build route for the requested objective: P3-native 84,699-particle shared-solvent R/P pair with one reviewed P3-compatible parameter source  
EVB implementation: `D:\EVBOpenMM\src`

**Route clarification:** the reproduced 73,608-particle deposited Amber R System and its mapped product patch are a separate paper-reproduction/benchmark route. They are not the P3-native production endpoint pair and must not be combined with the 84,699-particle P3 solvent coordinates or P3 FFLD/OPLS terms. The P3 route is described in `P3_OPENMM_BUILD_AND_RUN_GUIDE.md`, `P3_OPENMM_EVB_STEP_BY_STEP.md`, and `P3_ENDPOINT_SYSTEM_ASSEMBLY_MANIFEST.md`.

## Current state

**Neither production P3 endpoint System nor a validated EVB model is built.** The P3 R/P shared-solvent coordinates and complete 84,699-atom map are available, but both production P3 System XML files are absent. The exact deposited 73,608-particle Amber R System exists only for the separate paper-derived route. The P3 product parameters, fitted EVB terms, and scientifically validated two-state surface are still absent.

### Separate paper-derived Amber route (not the active P3-native endpoint pair)

The exact deposited `wtstep2.top` and SMD restart `wtstep2_8764.rst` reproduce the saved R OpenMM System across bonded, torsional, CMAP, nonbonded particle/exception, settings and periodic-box records, with zero parameter deltas. Restart coordinates match the R PDB to 0.00050 Å RMS and 0.00085 Å maximum displacement. See `paper_R_system_source_reproduction_audit.json` and `..\pedro_paper_MD_inputs\README_provenance.md`.

R and mapped P each contain 73,608 atoms, with a complete unique element-consistent atom map and the same periodic box. Their PDB covalent graphs differ by the four expected endpoint edges: break C1–Ser O1 and water O–H2; form C1–water O and Ser O1–H2. An R-side water H1–H2 geometry harmonic is an auxiliary force, not a fifth chemical reactive pair. See `openmm_full_endpoint_mapping_audit.md`, `mapped_RP_covalent_graph_audit.md`, and `paper_R_to_P_local_patch_manifest.md`.

### Product parameters and System

The 73,608-particle paper route has a mapped 17-atom TPA monoanion, paired with an 11-atom regenerated Ser183. A same-source standard-Ser candidate is available from the deposited R prmtop, and the 28-atom R-to-P patch, bonded-term dispositions, boundary records and exception connectivity differences are inventoried. These are source candidates, not approved P parameters, and this route is separate from the P3-native 84,699-particle model.

The TPA product partial-charge vector and complete compatible bonded/LJ/improper terms remain missing. Ser183 peptide-boundary terms, local CMAPs and exceptions still require a full Amber-source reconciliation. No P System XML exists for this alternate route. Do not use P3 FFLD/OPLS parameters as direct replacements in the deposited Amber R System.

### Active P3-native endpoint route

The P3 R/P coordinates contain 84,699 particles each (8,091 dry solute atoms plus shared TIP3P solvent); the full R/P atom map is available. A static graph audit of the dry endpoints confirms the exact four mapped reactive bond changes and preservation of all five disulfides. Both production Systems are still missing. `initial.mae` and `SMT_param.log` have identical 8,199-edge topology. The active `mhetase_P3_reactant_endpoint.pdb` contains all FFLD edges plus five disulfide edges (8,204 total); those disulfides are absent from both MAE and FFLD and still need consistent bonded terms, charges, and exclusions/1–4 treatment. Both active R and P coordinates preserve the five SG–SG distances at 1.999–2.091 Å, with identical disulfide-site coordinates; this supports retaining the links but does not validate their parameters. A complete residue-charge sum shows every linked 10-atom FFLD CYS residue carries −1.000 e, compared with 0.000 e per OPLS-AA/M CYX reference residue (+10 e total across the ten sites). The backbone charge subtotals match; FFLD's full atom comments label the side-chain CB/SG types as thiolate (`RS−`), which explains the difference. Do not repair this by an arbitrary charge shift; use it as evidence that the current disulfide parameter source/protonation is unresolved and requires a consistent rebuild. The original `initial_structure.pdb` parser misses 26 modified-SMT/peptide edges, but that discrepancy is already corrected in the active R endpoint PDB. Product TPA parameters are also absent. Do not drop the disulfides or use the alternate paper Amber System or GROMACS acid candidate to fill these gaps. See `p3_endpoint_bond_change_audit.md`, `p3_ffld_serial_identity_audit.md`, `p3_mae_ffld_topology_comparison.md`, `p3_disulfide_geometry_audit.md`, `p3_disulfide_charge_reconciliation.md`, and `p3_product_parameter_recovery_audit.md`.

The P3 FFLD row identity/order was separately checked against all 8,091 PDB serials and elements; the converter now rejects any FFLD row whose encoded serial or element does not match the corresponding PDB atom. See `p3_ffld_serial_identity_audit.md`. This identity check does not resolve the disulfide force-field gap. A separate `initial_mae_p3_disulfide_topology_candidate.mae` now removes the two confirmed reverse duplicate bond records and adds the five coordinate-supported S–S edges; a static graph check confirms exact agreement with the active R endpoint and unchanged atom rows. It remains connectivity-only and is not approved for parameter generation until the linked-CYS force-field source is resolved. See `P3_DISULFIDE_TOPOLOGY_CANDIDATE_HANDOFF.md` and `initial_mae_p3_disulfide_topology_candidate_audit.json`.

The integrated P3 product parameter-coverage JSON copies now use the canonical four-field AtomReference schema for all 28 product-to-reactant atom mappings. All 28 P targets are present in the product endpoint PDB, their 28 unique R source atoms are present in the reactant endpoint PDB, and all mapped R/P elements match. The 11 Ser183 references were corrected from the charge-transfer ledger; in particular, product OG maps to R SMT183:O1 and product HG maps to R HOH562:H2. This corrects mapping metadata only; TPA charges remain absent and no product parameters were approved. See `reconcile_p3_product_parameter_coverage.py` and `p3_product_parameter_coverage_mapping_audit.md`.

### What the Pedro paper actually supplies

Platero-Rochart et al. studied the **deacylation step**. They steered two heavy-atom distances simultaneously: attacking-water O to acyl carbon C1 from 3.3752 to 1.2 Å, and acyl C1 to Ser225 O1 from 1.3713 to 2.0 Å. The Amber SMD steering harmonic was 600 kcal mol⁻¹ Å⁻² for each coordinate; the QM/MM calculation used DFTB3, a nominal 39-atom region with net charge −2, and 2 ps trajectories at 0.2 fs, 300 K and 1 bar. The deposited explicit `qmmm.in` mask lists 38 atoms; the paper/file discrepancy and link-atom accounting remain unresolved. Exact inputs and their atom mapping are in `external_reference\PLATERO_ROCHART_SMD_INPUT_AUDIT.md`.

The reported 18.22 kcal/mol is an ensemble barrier estimated from maxima of pulling work with the Jarzynski equality (the paper reports convergence after about 240 trajectories out of 1,500 generated). It is **not a single-geometry QM energy barrier or a direct EVB parameter**. The paper's supplied SI PDF contains figures/tables but no per-frame reaction trajectories, pulling-work series, QM gradients, or reaction free-energy grid. The large Zenodo archive contains classical MD inputs/trajectory files; it does not contain the reactive SMD series. The SMD archive contains `cv.in`, `qmmm.in`, and the starting restart only. See `external_reference\PEDRO_JCIM_SI_AUDIT.md` and `external_reference\PLATERO_ROCHART_SMD_INPUT_AUDIT.md`.

The paper constrains the heavy-atom attack and acyl-bond cleavage coordinates; it does not define a proton-transfer steering coordinate. The endpoint atom map supports a His528-mediated proton relay, but the current R/P EVB adapter contains no explicit transient His528–H bond or HIP state. The response of persistent C1–O2 bonding/valence through the tetrahedral/oxyanion region is also unvalidated. A concerted two-state R/P surface is therefore a testable model hypothesis, not yet proof that the paper's microscopic pathway has been reproduced.

The current EVBOpenMM implementation was checked directly: Morse reactive pairs come from bonded differences between endpoint Systems, while an extra manually selected soft-pair is nonbonded and does not create a transient His–H bond. The strict P3 adapter requires the four net R→P pairs. This confirms that the present scaffold can test net deacylation but does not explicitly encode the HIP relay state. The Pedro paper's “two steps” refers to acylation and deacylation across the full enzyme cycle; its simultaneous heavy-atom deacylation steering does not establish the timing of proton transfer. See `P3_TWO_STATE_MECHANISM_FEASIBILITY.md` for the implementation and paper-scope audit.

### EVB parameters and calibration

The four reactive Morse triplets, element-specific soft-pair parameters, cutoffs, relative state offset α, and coupling H12 are unset. The 18.22 kcal/mol barrier can be used as a calibration target only after matched endpoint Systems, reactive potentials and sampling exist. The current fit plan pairs it with the +2.6 kcal/mol reaction free energy from the separate Knott QM/MM umbrella study; label this as a cross-study target pair. The α/H12 fitter needs at least two independent raw mapping-FEP replicas. No such EVBOpenMM FEP samples exist yet. Matching two scalar targets alone cannot verify the His relay or tetrahedral/oxyanion path.

The P3 postprocessor `fit_p3_alpha_h12_from_two_targets.py` consumes the declared P3 raw-window schema and fits only α/H12 from saved EVBOpenMM diabatic samples. Its search grid remains empty in `p3_alpha_h12_calibration.template.json`; it requires at least two distinct replicas and does not launch OpenMM or collect samples. The user-selected 18.22/+2.6 kcal/mol mixed-study target pair is recorded in the P3 fit record with explicit provenance.

There is a workflow gap before P3 raw records can be generated: `p3_mapping_fep_run.py` requires the matched 84,699-particle production R/P Systems and reviewed P3 reactive-parameter inputs. Keep it fail-closed. Do not substitute the 73,608-particle paper Amber runner or collect calibration data from an unreviewed endpoint pair.

## Next steps

1. Resolve a source-consistent force-field treatment for all five disulfides, including their bonded terms, charges, exclusions/1–4 pairs, force-field provenance, and total-charge/ion accounting. The preferred P3 FFLD-derived route now has a specific external dependency: obtain a complete raw FFLD assignment for `initial_mae_p3_disulfide_topology_candidate.mae`; the current workstation has the parser but not the FFLD generator or a Maestro writer. Audit the resulting log before creating R. If unavailable, select a full Amber-compatible R/P rebuild as a separate route; do not mix it with P3 FFLD values. Details are in `p3_disulfide_parameter_source_decision.md`.
2. Build and statically audit the P3-native 84,699-particle R System, including shared TIP3P water and a documented ion model.
3. Obtain one compatible product parameter source for TPA (17 atoms, net charge −1), regenerated Ser183, peptide boundaries/CMAP, and state-specific exceptions; do not mix the paper Amber or unmatched GROMACS parameters into the P3 FFLD System.
4. Build and statically audit the matched P System; compare mapped atoms, masses, charges, forces, exceptions, box and solvent against R.
5. Obtain path-level evidence for the His relay and C1–O2 valence response; decide whether the concerted two-state representation is supported before fitting.
6. Fit/review four Morse terms and soft-pair inputs against mechanism-resolving references, then collect raw P3 mapping-FEP replicas and fit α/H12 to the explicitly chosen target pair with uncertainty/sensitivity.
7. Serialize and statically audit the P3 EVB scaffold. Relaxation, FEP, QM, MD and EVB calculations remain unrun under the prep-only instruction.

## Prepared files

- P3 endpoint assembly and path audit: `P3_ENDPOINT_SYSTEM_ASSEMBLY_MANIFEST.md`, `P3_TWO_STATE_MECHANISM_FEASIBILITY.md`
- Connectivity-only corrected MAE candidate (not parameter-ready): `P3_DISULFIDE_TOPOLOGY_CANDIDATE_HANDOFF.md`, `prepare_p3_mae_disulfide_topology_candidate.py`, `initial_mae_p3_disulfide_topology_candidate_audit.json`
- P3 builder and gated runner: `build_p3_mhetase_evb.py`, `p3_mapping_fep_run.py`, `p3_endpoint_relaxation_run.py`
- P3 force-field and product-parameter audits: `p3_disulfide_charge_reconciliation.md`, `p3_product_parameter_recovery_audit.md`, `p3_evb_parameter_fit_record.json`
- Product coverage mapping reconciliation: `p3_product_parameter_coverage_mapping_audit.md/.json` (28 mapped atoms verified against the active R endpoint; no parameter values changed)
- P3 postprocessor and blocked target template: `fit_p3_alpha_h12_from_two_targets.py`, `p3_alpha_h12_calibration.template.json`
- Separate paper-Amber route files: `build_mhetase_evb.py`, `paper_R_to_P_local_patch_manifest.json`, `mhetase_mapping_fep_run.json`; these are not the active P3 production endpoint pair.
- TPA RESP/GAFF2 handoff: `TPA_parameterization_P3_geometry\QM_RESP_NO_RUN_WORKFLOW.md`, `TPA_RESP_GAFF2_INPUT_HANDOFF.md`; this Amber-family route is not directly compatible with P3 FFLD/OPLS terms.
- Installation state and free-tool plan: `..\parameterization_toolchain\FREE_TOOLS_INSTALL_PLAN_AND_CURRENT_STATUS.md`

## Execution boundary

Static file, topology, parameter-provenance and code inspections only. No QM/RESP job, force-field assignment, OpenMM Context, energy/force evaluation, minimization, MD, FEP, or EVB run was performed.

### P3 intermediate geometry checkpoint (3 November 2026)

`audit_p3_reaction_intermediate_geometry.py` maps and measures the supplied R, `intermedia_structure.pdb` (I), and P coordinates. The mobile proton maps R water H2 → I His486 HE2 → P Ser183 HG. In I, His NE2–H2 is 1.010 Å; C1–attacking O is 1.874 Å and C1–leaving O1 is 1.749 Å, between the endpoint lengths. However, C1–O2 remains 1.225 Å, essentially unchanged from the R and P carbonyl lengths. This static geometry supports the assigned proton identity and records an intermediate-like geometry, but cannot establish a tetrahedral oxyanion, an energetic minimum, or a transition state. Therefore it is a path checkpoint, not a parameterization target. Any two-state EVB mechanism claim must be checked against the His NE2–H2, C1–water O, C1–Ser O1, and C1–O2 observables. Full distances, angles and input hashes are in `p3_R_I_P_reactive_geometry_audit.json/.md`. No energy or simulation was calculated.

### Explicit two-state path-validation input gate (3 November 2026)

The working and template EVB parameter records now carry the R/I/P reference distances and atom mapping from `p3_R_I_P_reactive_geometry_audit.json`. Their status is `reference_geometry_only_path_validation_pending`; no path energies or acceptance criteria are filled. The `load_fitted_parameter_record()` gate in `build_mhetase_evb.py` now requires a reviewed path pass, cited path/energy files, explicit acceptance criteria, and recorded checks for (1) His NE2–mobile H, (2) C1–attacking O, (3) C1–leaving O1, and (4) C1–O2 before a record can be labeled `reviewed_validated`. A PDB geometry checkpoint alone cannot satisfy the gate. This is metadata and loader preparation only; it does not evaluate an EVB path or build a System.

### Cross-source OPLS-AA/M candidate terms for the TPA acid group (3 November 2026)

A local GROMACS OPLS-AA/M source supplies candidate C1/O2/OH/HH nonbonded types and class-based bond, angle and aromatic-acid torsion terms. The four candidate acid-atom charges sum to +0.115 e; the ring charge distribution is required, and the complete −1 e TPA product charge set is still absent. The source is not yet fully reconciled to P3 FFLD 4.1.0 or EVBOpenMM exclusions/1–4 conventions, so this candidate is not loaded into the production P3 builder. The local source copy, parser, term matches and SHA-256 hashes are in `p3_opls_aam_benzoic_acid_transfer_audit.json/.md` and `opls_aam_source\oplsaam.ff`.



### EVBOpenMM candidate compatibility checkpoint (3 November 2026)

The local GROMACS acid candidate has no direct type-class mapping in the inspected EVBOpenMM OPLS-AA/M XML. The existing one-residue standard-Ser comparison has 2 sigma, 2 epsilon and 10 proper-torsion mismatches (charges, bonds and angles matched in that residue only). The candidate therefore cannot be inserted directly into the active P3 builder; the product TPA parameter set and production P System remain unavailable. See `p3_opls_acid_candidate_evbopenmm_compatibility.json/.md`.

### Reactive-particle index audit (3 November 2026)

A new static audit, `build_p3_reactive_particle_index_audit.py`, joins the full 84,699-atom R/P coordinate files to the bijective cross-state atom map and records both R and P topology indices for each of the four endpoint-derived reactive pairs. All mapped reactive atom references are present and element-consistent. The PDB ordering differs at the modified substrate region: for example, R C1 is particle 2596 while its mapped P TPA C1 is particle 8074. Therefore, use the explicit cross-state reference map and retain endpoint-specific PDB indices; never assume that identical numeric positions represent the same atom. See `P3_REACTIVE_PARTICLE_INDEX_AUDIT.md` and `p3_reactive_particle_index_audit.json`. This is structural bookkeeping only; no endpoint System or EVB parameters were created.

### LigParGen candidate for P3 TPA (3 November 2026)

A free, local OPLS-AA ligand-parameterization route is documented in `TPA_parameterization_P3_geometry\LIGPARGEN_TPA_PRODUCT_PREP_ONLY.md`. The mapped O3-negative and O4-negative 17-atom TPA SDFs are ready as future inputs. Yale's official guide states LigParGen can emit complete OpenMM ligand parameters; this may be a closer family match to P3 FFLD than the OPLS-AA/M candidate, but unit conventions, charge model, 1–4/exclusion rules and actual per-atom terms still need direct reconciliation. The Windows desktop installer is not installed and no input was submitted or typed. This ligand-only route does not resolve P3 disulfide or full-system source consistency.

An unexecuted `audit_ligpargen_tpa_openmm_candidate.py` is now prepared beside that handoff. It will load the official `NAME.openmm` wrapper and check atom/name order, element order, complete bond graph, angle paths, four-atom torsion-path presence and −1 e charge closure. It deliberately reports compatibility as unreviewed; proper/improper classification, Fourier multiplicity and direct comparison with P3 FFLD remain manual gates. The documented O3/O4 audit commands have not been run.

### Full shared-solvent endpoint PDB connectivity audit (3 November 2026)

The exact 84,699-atom R/P shared-solvent coordinate files now have a bounded record-level audit in `audit_p3_full_solvated_endpoint_graph.py`. It confirms a bijective, element-consistent map; expected reactive references; explicit substrate/disulfide CONECT records; and standard HOH O/H1/H2 grouping. The R and P files contain 25,537 and 25,536 HOH residues, respectively, because the attacking water is converted into product atoms. All five disulfides have explicit CONECT links in both files. The existing dry OpenMM graph audit independently reports exactly the intended two broken/two formed reactive edges and retained disulfides. Outputs: `P3_FULL_SOLVATED_ENDPOINT_CONNECTIVITY_AUDIT.md` and `p3_full_solvated_endpoint_connectivity_audit.json`. This does not reconstruct every full-solvent protein bond or verify bond orders/parameters; no production System or molecular calculation was created.

### P3 FEP runner/reporting interface audit (3 November 2026)

Static source inspection compared `p3_mapping_fep_run.py`, `p3_reaction_geometry_reporter.py`, EVBOpenMM's `collect_mapping_fep_samples()` / `collect_fep_window_records()`, and the diabatic energy sampler. The lambda schedule is assigned once per window; per-state energy reads snapshot and restore the active mapping lambdas. Raw FEP sample steps are production-relative within each window, while the P3 geometry reporter and DCD use global simulation steps. With the runner's required condition that equilibration and production lengths are multiples of `sample_interval_steps`, the production geometry rows and DCD frames can be aligned to the window's raw-energy samples; the geometry CSV and DCD also share the same global reporting cadence. This is a code-interface finding, not evidence that a calculation ran or that any sampled mechanism is valid.

The current `p3_mapping_fep_run.template.json` remains `blocked_pending_validated_systems_and_reviewed_parameters`: R/P production System XML paths point to planned relaxation outputs that do not exist; temperature, timestep, friction, equilibration/production lengths, sampling interval, platform and replica seeds are unset. Keep these unset until production endpoints and reviewed EVB reactive terms exist and the sampling protocol is selected. EVBOpenMM warns that timesteps above 1 fs can corrupt the barrier for its reactive Morse/soft-pair coordinates; the P3 workflow guide accordingly specifies no larger than 1 fs. No runner, OpenMM Context, energy evaluation, relaxation, FEP, QM or EVB calculation was run during this audit.

### Consolidated external parameter-input checklist (3 November 2026)

A fresh read-only inventory found no new product FFLD log or production endpoint System. The only full FFLD assignment remains the R-side P3_MHETase\SMT_param.log; the legacy SMT2param.ffld11 remains invalid for P, and the shared-solvent R XML remains audit-only. P3_EXTERNAL_PARAMETER_INPUT_CHECKLIST.md consolidates the exact corrected-R, product-TPA and reactive-reference data needed next, with audited input paths and acceptance checks. It does not fill missing charges or parameters. No new force-field assignment or molecular calculation was performed.

