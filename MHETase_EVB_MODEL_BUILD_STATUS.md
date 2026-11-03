# MHETase EVB model build status

Updated: 3 November 2026  
Project: `D:\MHETase`  
EVBOpenMM source: `D:\EVBOpenMM\src`

> **Scope correction:** this document records the separate 73,608-particle paper-derived Amber route. It is not the active P3-native model route. The requested P3 target uses the 84,699-particle shared-solvent coordinates and a single reviewed P3-compatible force-field source; see `mhetase_openmm_inputs/current_status_and_next_steps.md` and `P3_OPENMM_BUILD_AND_RUN_GUIDE.md`. Do not combine the two endpoint/parameter tracks.

## Overall status

**The full EVB model is not built or scientifically validated.** The full-system reactant coordinates, paper-derived Amber R OpenMM System, full product-coordinate candidate and complete R/P atom map exist. The matching full product System and reviewed EVB parameter record do not exist. No QM, RESP, OpenMM Context, energy evaluation, minimization, MD, FEP or EVB sampling has been run.

## Alternate paper-derived Amber route and structural evidence

Within this alternate paper-derived route, the documented workflow is the 73,608-atom R/P pair in `MHETASE_EVBOPENMM_FULL_SYSTEM_WORKFLOW.md`. The requested P3-native 84,699-particle route is separate and is not interchangeable with this Amber System.

A new read-only audit, `mhetase_openmm_inputs/audit_openmm_full_endpoint_mapping.py`, parsed the R and P coordinate files with OpenMM 8.6.1 and deserialized the R XML without creating a Context. It verified 73,608 atoms in each PDB, 73,608 mapping records, unique complete AtomReferences, element identity, all six reactive-center correspondences, an R System with 73,608 particles and identical R/P periodic box vectors. The R XML's particle charges sum to approximately zero. Separate XML audits confirmed R particle masses match the PDB elements and the four expected reactive-pair bond/exception states. Full results are in `openmm_full_endpoint_mapping_audit.md`.

The PDB atom order is not assumed identical across states. The full mapping is resolved by state, chain, residue ID and atom name; this is why the generic full-system adapter is the relevant builder. The audit did not inspect a P System because `mhetase_product_geometry_candidate_system.xml` is absent.

## Force-field and product-system status

The supplied paper describes an ff19SB protein with GAFF/RESP treatment for the custom acyl-Ser substrate. The local R OpenMM System was reconstructed from the deposited Amber prmtop. The exact force-field build inputs/version for that prmtop are not present; the paper's ff19SB statement and the deposited topology are evidence, but not a complete reproducible parameter provenance record. A fresh System generated from the currently installed ff19SB XML is not numerically identical to the deposited R protein parameters. Preserve the deposited R terms for unchanged atoms and reconcile every modified P-site term against a compatible source; do not replace the whole R protein from current XML by assumption.

The P geometry candidate contains released TPA (17 atoms; formal charge −1) and regenerated Ser183 (11 atoms), plus the full mapped protein/solvent. The TPA molecule has a C1 carboxylic acid and a C8 carboxylate. The P System still needs RESP partial charges, GAFF2 terms for TPA, regenerated-Ser/boundary terms, corrected local topology and state-specific exceptions. The P3 FFLD/OPLS product charge and term audits are useful separate source candidates, not parameters for direct insertion into the paper-derived Amber system.

A standard Ser183 internal-template match and several same-source P3 Ser/TPA term candidates exist, but these do not fill the paper-route product parameter set. Boundary and local backbone/CMAP terms, charge transfer, 1–4 rules and all changed exclusions must be reviewed. Preserve the R-system solvent, ions, particle identity and unchanged forces when constructing P.

## Reaction and model fidelity

The full R/P endpoint map has four net reactive pairs: break acyl C1–Ser O1; break attacking-water O–H2; form C1–water O; form Ser O1–H2. Water H1 remains with the oxygen that becomes the TPA acid OH. The mapped proton H2 passes through the proposed His528 relay (P3-local residue 486), but the current two-endpoint adapter has no explicit transient His–H bond or HIP diabatic state. C1–O2 remains connected in both endpoints; its tetrahedral/oxyanion valence response must be represented by state-specific chemistry and validated along the path. The P3 `intermedia_structure.pdb` is a partially transformed geometry, not evidence of a metastable intermediate or transition state.

The paper's scheme distinguishes acyl-enzyme, tetrahedral intermediate and released products; its SMD setup steered the two heavy-atom coordinates together. A two-state R/P EVB is therefore a hypothesis for the concerted overall path, not something established by the endpoint structures or the 18.22 kcal/mol barrier. Require path-level evidence for the His relay and C1–O2 region before claiming that the model reproduces the paper mechanism.

## EVB parameters and calibration

The parameter record remains unfilled: twelve Morse values across four reactive pairs, element-specific soft-pair terms, MM/QM cutoffs, state-energy offset α and coupling H12 are unset. The 18.22 kcal/mol sMD/Jarzynski barrier from Platero-Rochart et al. and +2.6 kcal/mol reaction free energy from the separate Knott QM/MM umbrella study are comparison/calibration targets with different methods. They do not determine the four Morse curves or soft-pair terms. The α/H12 fitter requires saved raw mapping-FEP replica data after endpoints and reactive potentials are fixed.

The deposited SMD inputs give the starting structure and simultaneous heavy-atom steering definitions, but no trajectory frames or pulling-work series. The supplied SIs do not contain a machine-readable reaction free-energy grid or per-frame QM/MM energies/gradients. The 38-versus-39 QM atom mask discrepancy and link-atom convention remain unresolved. The full-system R box is triclinic; use the audited box and valid cutoff settings, not defaults from the smaller P3 route.

## Next required work

1. Resolve and record the exact deposited R prmtop parameter lineage; choose compatible P-site parameter sources without replacing unchanged R terms.
2. Review the TPA microstate and atom order, obtain its RESP/GAFF2 parameters, recover regenerated Ser and peptide-boundary/CMAP terms, then build the full P System.
3. Audit P particle count/order, atom references, masses, total charge, coordinates, box, bonded forces, nonbonded exceptions and 1–4 conventions against R.
4. Establish reference-path evidence for the transient His relay and C1–O2 response; revise the reactive-state model if the current two-state representation cannot reproduce them.
5. Source/prepare the four Morse reference curves and justify soft-pair/cutoff values. Only then use independent raw mapping-FEP replicas to fit α/H12 to the declared targets and assess uncertainty/sensitivity.
6. Serialize and statically audit the EVB scaffold. Endpoint relaxation and FEP runs remain unexecuted and need separate authorization after the model gates pass.

## Key files

- `MHETASE_EVBOPENMM_FULL_SYSTEM_WORKFLOW.md` — primary full-system build/run instructions.
- `mhetase_openmm_inputs/audit_openmm_full_endpoint_mapping.py` and `openmm_full_endpoint_mapping_audit.md` — current full-coordinate/parser audit.
- `mhetase_openmm_inputs/TPA_PRODUCT_PARAMETERIZATION_HANDOFF.md` and `product_state_parameterization_plan.md` — missing P-state chemistry/parameters.
- `mhetase_openmm_inputs/forcefield_parameter_provenance_reconciliation.md` — deposited R parameter-source limits.
- `mhetase_openmm_inputs/evb_parameter_fit_record.template.json` and `qm_reference_data_audit.md` — EVB data requirements and literature targets.
- `P3_OPENMM_EVB_BUILD_HANDOFF.md` and `mhetase_openmm_inputs/p3_*audit*` — separate 8,091-atom FFLD/OPLS investigation.

## Verified full-system source reproduction (3 November 2026)

The deposited Amber `wtstep2.top` and SMD restart `wtstep2_8764.rst` rebuild the saved R OpenMM System exactly across bonds, angles, torsions, CMAP maps/torsions, nonbonded particle and exception records, settings, and periodic box. The audit found zero parameter deltas. The SMD restart coordinates reproduce the R PDB coordinates with 0.00050 Å RMS displacement and 0.00085 Å maximum displacement. See `mhetase_openmm_inputs/paper_R_system_source_reproduction_audit.json` and `pedro_paper_MD_inputs/README_provenance.md`.

The old CRYST1 headers described an earlier MD box. They were corrected to the audited SMD/R-System box; byte-hash reconstruction confirms that only each PDB's CRYST1 record changed. PDB CRYST1 rounds lengths and angles, so its reconstructed box differs from exact XML vectors by about 0.00037 nm, within the 0.0005 nm precision tolerance. The full atom-map audit passes for all 73,608 atoms and all six reaction-center correspondences. The product OpenMM System is still absent; this does not complete the EVB model.

## Newly verified no-run product parameter input route (3 November 2026)

A Windows input route is now documented in `mhetase_openmm_inputs/TPA_RESP_GAFF2_INPUT_HANDOFF.md`: installed VeloxChem RESP support plus the existing Chimera AmberTools/GAFF2 files. The O3/O4 equivalent-charge group is explicitly mapped to TPA local indices 16 and 17 in 1-based order. Antechamber help/version, the SLEaP prompt, VeloxChem/RESP imports, and GAFF2 data-file presence were checked; no molecular calculation or parameter generation was run. This reduces the tooling dependency, but it does not supply fitted TPA charges/terms or the missing product System.

## Full P-site parameter coverage audit (3 November 2026)

`mhetase_openmm_inputs/audit_full_P_local_parameter_coverage.py` and its JSON/Markdown reports resolve the complete 28-atom changed product site through the full R/P map: 17 TPA atoms plus 11 regenerated Ser183 atoms. The audit confirms 73,580 mapped environment atoms lie outside this local site and records all four reactive-pair correspondences. It also stores the R-side mass/charge/LJ values strictly as provenance, not P assignments. P-state TPA RESP/GAFF2 terms, regenerated-Ser/boundary/CMAP terms, and local exception changes are still missing; no P System or EVB scaffold exists.

## Prepared P3 TPA FFLD output audit (3 November 2026)

`mhetase_openmm_inputs/audit_future_p3_tpa_ffld_output.py` is prepared for use if a valid P3-compatible FFLD generator becomes available. A static syntax check passed. The script checks the SDF-to-CSV atom order, maps FFLD bonded rows by EVBOpenMM's documented input-row convention, checks charge closure and all bond/angle/proper/improper topology records (including duplicate records and improper centers), and reports O3/O4 parameter equivalence. This is only a future-output fragment checker; it does not generate or assign parameters and cannot approve the full P System. EVBOpenMM provides the FFLD parser/consumer, not the `ffld_server` generator. No valid TPA FFLD assignment is present, so this checker was not run on any FFLD output.

## Prepared isolated TPA QM/RESP inputs (3 November 2026)

`mhetase_openmm_inputs/TPA_parameterization_P3_geometry/QM_RESP_NO_RUN_WORKFLOW.md` now stages the free-tool sequence using installed Psi4 and VeloxChem: B3LYP/6-31+G(d) product geometry optimization, followed by RHF/6-31G** MK-RESP with equal O3/O4 charges. Both Python inputs passed static AST syntax parsing, but neither was invoked and no QM, ESP, or RESP output was produced. This is product-fragment parameter preparation, not the paper's QM/MM reaction-path dataset. The resulting charges, even after future review, still need GAFF2 terms and Ser boundary/CMAP compatibility before a P System can be built.

## Corrected R-local term inventory (3 November 2026)

`mhetase_openmm_inputs/audit_paper_R_local_site_force_provenance.py` resolves the mapped 28 product-site references to the actual R System particle indices before selecting force records. The corrected serialized-R inventory contains 30 harmonic bonds, 47 angles, 107 proper torsions, 2 CMAP torsions and 146 nonbonded exceptions touching at least one changed-site atom. The paired JSON retains source values and R atom references; these are not P assignments. This supersedes an initial zero-count report caused by comparing atom-reference tuples directly with integer particle indices. The P System remains absent, and no molecular parameterization or EVB simulation was run.

## Local patch-boundary and torsion audit (3 November 2026)

The detailed source-term partition in `mhetase_openmm_inputs/paper_R_local_site_patch_boundary_audit.json/.md` separates records wholly within the 28-atom changed site from records crossing to unchanged atoms. R-source counts are: bonds 28 internal + 2 boundary; angles 39 + 8; torsions 63 + 44; CMAP 0 + 2; nonbonded exceptions 116 + 30. The torsion classifier resolves 97 proper-path records and 10 improper-star records; 40 proper and 4 improper terms cross the boundary. Outside boundary atoms are confined to the neighboring peptide context (residues 181, 182, 184 and 185). The audit scripts are `audit_paper_R_local_site_patch_boundary.py` and `classify_paper_R_local_torsions.py`. These counts define where P-specific terms must be reviewed; they do not provide P parameters.

The local exception audit classifies the 146 R records as 30 1–2, 47 1–3 and 69 1–4 pairs; respectively, 2, 8 and 20 cross the site boundary. The full per-pair evidence is in `mhetase_openmm_inputs/paper_R_local_exception_path_classification.json`. Rebuild these categories from P covalent connectivity after adding product parameters; do not transfer the R scaled values automatically.

## Mapped endpoint covalent-graph check (3 November 2026)

OpenMM's PDB topology parser finds 51,876 graph edges in each endpoint. Mapping P edges back to R particle identity produces exactly 2 R-only edges (C1–Ser O1; water O–H2) and 2 P-only edges (C1–water O; Ser O1–H2), all within the 28-atom patch. This confirms the four chemical endpoint bond changes from the actual coordinate files. PDB topology does not encode force constants or reliably preserve bond order, so this is not a substitute for the P force-field audit. The separate R XML H1–H2 water-shape harmonic is auxiliary and must not be treated as a fifth chemical pair. See `mapped_RP_covalent_graph_audit.md/.json` and `audit_mapped_RP_covalent_graph.py`.

## Consolidated P-System patch contract (3 November 2026)

`mhetase_openmm_inputs/paper_R_to_P_local_patch_manifest.md/.json` consolidates the mapped 28-atom P patch, all R-side touching force records, PDB graph changes, exception path classes and source boundaries. It explicitly leaves every P parameter unassigned and lists the required product and EVB inputs. The JSON is generated by `build_paper_R_to_P_local_patch_manifest.py`. This makes the patch scope machine-readable; it does not create the missing P System or validate the two-state reaction model.

## Auxiliary water-pair adapter review (3 November 2026)

A source-level review of `mhetase_reactive_pair_override.py` and `build_mhetase_evb.py` agrees with the mapped graph audit: the adapter expects exactly four chemical R/P bond changes plus the R-only H1–H2 water-shape harmonic; it filters H1–H2 only from the chemical Morse-pair list and leaves the prebuilt endpoint Systems untouched. The builder explicitly requests state-dependent exclusion patches. This is source inspection, not runtime validation: the P System is absent, so the exact raw-pair guard, auxiliary harmonic energy contribution and exclusion bookkeeping have not been exercised on the matched pair.

## Full-system working input files (3 November 2026)

The expected driver paths now contain working copies, not only templates: `mhetase_openmm_inputs/mhetase_endpoint_relaxation_run.json`, `mhetase_mapping_fep_run.json`, and `evb_parameter_fit_record.json`. Their statuses are respectively `blocked_pending_product_system_and_protocol_review`, `blocked_pending_product_system_and_reviewed_evb_fit`, and `template_not_fitted`. They remain gated with null scientific settings; the P System is absent. The template files are unchanged. No input was marked ready and no relaxation, FEP or EVB command was run.

## Deposited Amber atom-type provenance audit (3 November 2026)

`audit_paper_R_prmtop_local_atom_types.py` parses the deposited `wtstep2.top` and reconciles all 28 mapped local atom names, masses, charges, and LJ values against the serialized R OpenMM audit. The source type inventory is C (3), CA (6), CT (2), H (1), H1 (3), HA (4), HW (2), N (1), O (2), O2 (2), OS (1), and OW (1). The two water hydrogens have epsilon zero; their stored sigma values differ between ParmEd and the OpenMM System but have no LJ effect. Product-side interpretation is in `paper_R_prmtop_local_atom_type_audit.md/.json`. R charges remain reactant-only; water OW/HW types cannot be retained for product hydroxyl atoms.

## Graph-based bonded and exception dispositions (3 November 2026)

`paper_R_local_bonded_term_disposition.json/.md` checks each R local bonded record against P connectivity. It classifies 27 retained-path bond candidates, 2 broken reactive bonds, 1 R-only auxiliary harmonic, 44 retained-path angles and 3 broken-path angles; among torsions, 88 proper/9 improper patterns remain and 9 proper/1 improper patterns break. The two R Cys182/Glu184 CMAP records remain topologically supported. These are connectivity dispositions only; parameter reuse still requires product atom-type/source review.

`paper_R_P_exception_connectivity_diff.json/.md` compares the R exception set to P graph-derived pairs: 133 shared, 13 removed/reclassified and 13 added; none of the shared pairs changes its 1–2/1–3/1–4 class. The exact pair lists and R/P graph classes are preserved. P numerical exceptions remain unassigned pending product charges/LJ values and the Amber scaling convention. The consolidated patch manifest now links these audits.

## P3 mapped intermediate geometry checkpoint (3 November 2026)

A new static coordinate audit, `mhetase_openmm_inputs/p3_R_I_P_reactive_geometry_audit.md/.json`, compares the explicit R/I/P atom map in the P3 endpoint and intermediate PDBs. It confirms the candidate mobile proton route R water H2 → I His486 HE2 → P Ser183 HG. In the supplied I coordinates, His NE2–H2 is 1.010 Å, C1–water O is 1.874 Å, and C1–Ser O1 is 1.749 Å. C1–O2, however, is 1.225 Å, essentially carbonyl-like and unchanged from the endpoint lengths. The coordinates alone cannot establish bond order, an oxyanion, a stable intermediate, or a transition state. Treat I as a structural checkpoint only. Evaluate these path observables in any proposed R/P EVB; a barrier match alone does not establish the paper mechanism.

### Explicit two-state path-validation input gate (3 November 2026)

The working and template EVB parameter records now carry the R/I/P reference distances and atom mapping from `p3_R_I_P_reactive_geometry_audit.json`. Their status is `reference_geometry_only_path_validation_pending`; no path energies or acceptance criteria are filled. The `load_fitted_parameter_record()` gate in `build_mhetase_evb.py` now requires a reviewed path pass, cited path/energy files, explicit acceptance criteria, and recorded checks for (1) His NE2–mobile H, (2) C1–attacking O, (3) C1–leaving O1, and (4) C1–O2 before a record can be labeled `reviewed_validated`. A PDB geometry checkpoint alone cannot satisfy the gate. This is metadata and loader preparation only; it does not evaluate an EVB path or build a System.

## P3 raw-sample provenance gate (3 November 2026)

The P3 mapping-FEP runner now stores SHA-256 hashes for the endpoint coordinates and Systems, atom map, QM partition, fixed EVB parameter record, run configuration, and serialized force scaffold in every raw-window file, together with the random seed and OpenMM/EVBOpenMM runtime identity. The P3 alpha/H12 postprocessor now requires all these provenance fields, rejects repeated seeds, and refuses to combine replicas if any model-file hash or runtime identity differs. This makes future calibration records auditable against the exact fixed model used to generate them. No raw samples currently exist, and no sampling or fitting was run.
