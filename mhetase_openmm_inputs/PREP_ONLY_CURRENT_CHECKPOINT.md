# MHETase EVB preparation: current checkpoint

Updated 3 November 2026. This note records what is ready, what is still missing, and the permitted next work. **Scope remains preparation only:** no QC/RESP/parameter-generation jobs, minimization, MD, FEP, or EVB calculation is authorized or performed.

## What the paper provides

Platero-Rochart and colleagues studied MHETase deacylation by steering two heavy-atom distances together: attacking-water O to acyl carbon C1 from 3.3752 to 1.2 Å, and C1 to the Ser225 leaving O1 from 1.3713 to 2.0 Å. Each coordinate used a 600 kcal mol⁻¹ Å⁻² steering constant. Their reported 18.22 kcal/mol is an ensemble pulling-work/Jarzynski barrier; it is a comparison/calibration target, not an EVB Morse parameter or a single-structure QM barrier. The SMD inputs do not define a separate proton-transfer coordinate or provide the reactive trajectories and per-frame energies needed to fit EVB.

The supplied P3 R/I/P atom map tracks the mobile proton from water H2, through His486 HE2 in the intermediate-like structure, to Ser183 HG in P. But the mapped two-endpoint EVB changes only R-to-P bonds: break C1–O1 and water O–H2; form C1–water O and Ser O1–H2. His is neutral in both endpoint states. Thus the current two-state endpoint model does not explicitly represent a protonated-His diabatic state or His–H reactive bond. It can be tested as an approximation; it cannot yet be described as having reproduced the paper's proton relay.

## What the supplied intermediate structure establishes

The static mapped structure places the mobile proton on His486 (NE2–H2 about 1.010 Å). Its C1–attacking-O and C1–Ser-O1 distances are intermediate-like (about 1.874 and 1.749 Å). However, C1–O2 remains about 1.225 Å, close to a carbonyl bond. This structure is not evidence by itself for a tetrahedral oxyanion, a stable intermediate, or a transition state. Retain it as a geometry checkpoint only.

## What is prepared

- The deposited 73,608-particle Amber R System and its product patch were reproduced/audited for the separate paper-reproduction route; they are not the P3-native production endpoints.
- The requested P3-native shared-solvent R/P coordinate candidates each contain 84,699 particles, with a complete map and four endpoint reactive bond changes. Both production P3 System XMLs are absent.
- The OpenMM/EVBOpenMM preparation scripts, P3 mapping checks, gated runner templates, calibration postprocessor, and parameter provenance audits are present under `mhetase_openmm_inputs`.
- A new static topology audit verifies that the supplied `P3_MHETase\initial.mae` and `SMT_param.log` have identical 8,199-edge graphs and matching ordered atom identities. The active `mhetase_P3_reactant_endpoint.pdb` contains all 8,199 FFLD edges plus five disulfide links (8,204 total); the original PDB parser missed the 25 modified-SMT bonds and CYS182–SMT183 peptide boundary, but the active endpoint includes them. Static coordinates place the five SG–SG distances at 1.999–2.091 Å; this supports retaining the links but does not validate their parameters. The five disulfide edges still need consistent force-field terms, charges, and 1–4/exclusion treatment. See `p3_mae_ffld_topology_comparison.md`, `p3_disulfide_geometry_audit.md`, and `p3_disulfide_charge_reconciliation.md`.
- A separate mapped R/P graph audit confirms 8,091 dry atoms and 8,204 bonds in each endpoint, with exactly two broken and two formed reactive bonds and all five disulfides retained. This verifies the endpoint bond map, not the path energetics or EVB surface. See `p3_endpoint_bond_change_audit.md`.
- The active P3 fit record preserves the requested α/H12 observable pair: 18.22 kcal/mol Platero-Rochart sMD/Jarzynski barrier and +2.6 kcal/mol Knott SCC-DFTB3/3OB umbrella reaction free energy. It labels the mixed-study/mixed-estimator provenance; both are targets, not fitted EVB parameters. Four Morse triplets, soft-pair values, cutoffs, α/H12 results, and raw FEP samples remain unset or absent.
- The active/template P3 records now contain the mapped R/I/P proton route, six structural distance observables (water O–H2, His NE2–H2, Ser O–H2, C1–attacking O, C1–leaving O1, C1–O2) and the reference-audit SHA-256. The final P3 builder now refuses a `reviewed_validated` record unless it cites reviewed path/energy evidence, covers the proton relay and C1–O2 response, and explicitly supports the two-state model. The current record remains pending with no path-energy files.
- Partial candidate records exist for parts of TPA and regenerated Ser, but none are approved as the complete P-state parameter set. The GROMACS OPLS-AA/M acid fragment is not directly compatible with the active EVBOpenMM/P3 parameter route.
- Read-only import checks verified the split toolchain: project-local Python 3.12 at `D:\MHETase\parameterization_toolchain\.local_tools\envs\mhetase-evb-tools\python.exe` provides Psi4 1.11, OpenMM 8.6.1, and RDKit 2026.09.1; `C:\Users\Nayanika\miniconda3\envs\quimica-echem\python.exe` provides VeloxChem; and project-local `mhetase-structure-tools` provides Open Babel and ParmEd. With `D:\EVBOpenMM\src` on `sys.path`, EVBOpenMM imports from that exact checkout. Chimera's bundled AmberTools utilities (`antechamber`, `parmchk2`, `respgen`, `sqm`, `sleap`) are present. This verifies software availability only; no chemistry or parameter-generation calculation was performed in this continuation.
- Updated `audit_p3_cyx_patch.py` and `audit_p3_source_endpoint_alignment.py` to load EVBOpenMM from the checked-out source path (or `EVBOPENMM_SRC`) explicitly; the project environment does not have EVBOpenMM installed as a site package. This prevents future audit launches from silently depending on whichever Python environment happens to be active.

## What is not built or validated

- No complete product-state TPA partial-charge vector and compatible bonded/nonbonded terms; no production P System XML.
- No matched, audited production R/P endpoint Systems.
- No fitted four Morse triplets, soft-pair parameters, state offset α, or coupling H12. The paper's 18.22 kcal/mol value alone cannot determine them.
- No mechanism-resolving reference energy/path dataset. In particular, His protonation and the C1–O2 valence change through the tetrahedral/oxyanion region remain unvalidated.
- Correction to older notes: the referenced GFN2-xTB JSON, Python driver, scan XYZ files, and scan folder are absent from the current D:\MHETase tree. Historical scan energies/geometries are unverified and must not be used. The P3 R/I/P atom-map and geometry audits remain available as structure-only evidence; see `qm_reference_data_audit.md`.
- No complete EVB scaffold has been calibrated and approved as a reaction model. Existing scaffold builders and FEP/relaxation runners are preparation code/templates, not completed model results.

## Next steps, in dependency order

1. **Resolve the P3 R parameter source.** Preserve the 25 SMT internal bonds and CYS182–SMT183 peptide boundary supported by MAE/FFLD; reconcile the five disulfide/CYX sites, force-field provenance, total charge and ion accounting.
2. **Build and statically audit the P3-native 84,699-particle R System**, including shared TIP3P water and a documented ion model.
3. **Complete product parameters within the same compatible P3 force-field route** for 17-atom TPA and regenerated Ser183, including peptide boundaries, CMAP terms and state-specific exceptions/1–4 pairs.
4. **Build and statically audit the matched 84,699-particle P System**, comparing mapped particles, masses, charges, forces, exceptions, box and solvent with R.
5. **Resolve reaction-path fidelity** with path-level evidence for C1–water O, C1–Ser O1, water O–H2, His NE2–H2, Ser O1–H2 and C1–O2/valence. Decide whether the concerted two-state EVB is supported before claiming it.
6. **Only after compatible endpoints and reference data exist**, fit the four Morse terms and soft pairs, collect mapping-FEP replicas, and fit α/H12 to the declared 18.22/+2.6 kcal/mol mixed-source target pair with uncertainty and sensitivity analysis.
7. Serialize and statically audit the P3 EVB scaffold. Relaxation, FEP, QM, MD and EVB calculations remain unrun under the prep-only instruction. The 73,608-particle paper Amber route remains separate.

## Files to consult

- `P3_OPENMM_BUILD_AND_RUN_GUIDE.md` and `P3_OPENMM_EVB_STEP_BY_STEP.md` — canonical P3-native build route and ordered input checklist.
- `P3_ENDPOINT_SYSTEM_ASSEMBLY_MANIFEST.md` — 84,699-particle endpoint inputs; confirms production P3 R/P Systems are absent.
- `current_status_and_next_steps.md` — detailed build status and dependency list.
- `P3_TWO_STATE_MECHANISM_FEASIBILITY.md` — mechanism/state-model scope and required path gates.
- `external_reference/PLATERO_ROCHART_SMD_INPUT_AUDIT.md` — exact deposited steering settings and their limits.
- `p3_product_parameter_recovery_audit.md` — product atom/term recovery and unresolved parameter evidence.

