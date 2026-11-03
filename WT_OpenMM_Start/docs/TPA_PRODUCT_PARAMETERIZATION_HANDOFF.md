# TPA product parameterization handoff

Updated: 3 November 2026  
Main target: the 73,608-atom paper-derived Amber/OpenMM R/P system for MHETase deacylation.

## Product-state target

The full P coordinate candidate is `D:\MHETase\mhetase_product_geometry_candidate.pdb`. Its 17-atom TPA fragment is mapped at chain Z/residue 1; regenerated Ser183 is at chain 1/residue 183. The full P endpoint has 73,608 atoms and uses the complete map in `mhetase_full_atom_mapping.json.gz`. The product TPA candidate is a monoanion (formal charge −1), with a C1 carboxylic acid and a C8 carboxylate. The two SDFs use O3-negative and O4-negative localized representations of the same graph.

The input atom order and proposed bond orders are in `mhetase_openmm_inputs/tpa_product_parameterization_input.json`. Current P3 coordinates and atom maps are in `mhetase_openmm_inputs/TPA_parameterization_P3_geometry/`. The product SDF/PDB structures contain no partial charges or approved force-field assignment.

## Main force-field route

The paper reports ff19SB for protein and GAFF/RESP for its custom acyl-Ser substrate. The existing R OpenMM System is derived from the deposited Amber prmtop and is the full-system reference. Its precise force-field build inputs/version are not available locally, and a newly generated current ff19SB System is not numerically identical to the deposited R protein. Keep the imported R System's unchanged terms as the reference; document each product-side replacement and show compatibility at the local boundary.

For P, obtain a full RESP charge set for TPA (17 atom charges summing to −1 e) and GAFF2 bonded/LJ/1–4 parameters. The P product also needs standard regenerated-Ser183 terms, peptide-boundary and backbone/CMAP treatment around Cys182–Ser183–Glu184, and state-specific exclusions/nonbonded exceptions. The existing P3 FFLD/OPLS audits supply candidate evidence for a separate small-system route only; do not copy OPLS charges or terms into the Amber R/P System.

The isolated-fragment Gaussian deck `TPA_parameterization_P3_geometry/TPA_product_P3_geometry_RHF_RESP.gjf` requests B3LYP/6-31+G(d) geometry optimization followed by HF/6-31G(d,p) MK ESP output. It is an input only, not a RESP fit, and is not the paper's full embedded QM/MM calculation. The coordinates preserve the mapped P3 geometry. Have the microstate, method and O3/O4 charge-equivalence constraints reviewed before any job is run. Then use a recorded AmberTools/RESP workflow and preserve atom mapping through GAFF2 assignment. No QM or RESP job has been run.

## Existing parameter evidence and gaps

Static same-source P3 FFLD analysis found candidates for 13 unchanged TPA atoms' LJ values and local terms, but all 17 product TPA partial charges remain unassigned. It also found product-specific acid-region terms still needed. These records are not compatible by default with the paper-derived Amber System.

A standard Ser template match and an 11-atom candidate Ser183 bundle exist. The internal template is promising, but peptide-boundary terms, backbone CMAP, exclusions, and full-system source compatibility still need review. The local charge-closure invariant for the 28-atom reactive region is −1 e; it is a bookkeeping check, not an atom-wise charge set.

## Build and audit sequence

1. Confirm the TPA monoanion microstate, atom order, acid proton HH, and O3/O4 equivalence constraints.
2. Generate and review RESP charges and GAFF2 terms for the 17 TPA atoms from the approved mapped geometry and method. Record software versions, restraints, atom order, total charge and source files.
3. Restore standard Ser183 chemistry and assign boundary/CMAP terms using a source compatible with the deposited R system. Preserve all unaffected full-system particles and terms.
4. Assemble `mhetase_product_geometry_candidate_system.xml` in the P PDB particle order; do not assume R and P share raw particle indices.
5. Audit P's 73,608 particles against the P PDB and full AtomReference map; check masses, charge, bonds, angles, torsions, impropers, constraints, 1–2/1–3 exclusions, 1–4 interactions, periodic box and force inventory. Verify the four EVB reactive-pair bond/exception changes.
6. Only after both Systems pass, use `build_mhetase_evb.py` with the complete mapping and a reviewed fit record.

## Current disposition

OpenMM 8.6.1 parses both full coordinate files; all 73,608 map entries match unique AtomReferences and elements, the six reaction-center correspondences are correct, the R XML has 73,608 particles, and the two boxes match exactly. The R System and map are ready as structural references. The product P System, approved TPA RESP/GAFF2 assignment, reviewed Ser boundary terms, fitted EVB values and validated reaction-path fidelity remain missing. No Context or simulation has been created.

## Verified full-system source reproduction (3 November 2026)

The deposited Amber `wtstep2.top` and SMD restart `wtstep2_8764.rst` rebuild the saved R OpenMM System exactly across bonds, angles, torsions, CMAP maps/torsions, nonbonded particle and exception records, settings, and periodic box. The audit found zero parameter deltas. The SMD restart coordinates reproduce the R PDB coordinates with 0.00050 Å RMS displacement and 0.00085 Å maximum displacement. See `mhetase_openmm_inputs/paper_R_system_source_reproduction_audit.json` and `pedro_paper_MD_inputs/README_provenance.md`.

The old CRYST1 headers described an earlier MD box. They were corrected to the audited SMD/R-System box; byte-hash reconstruction confirms that only each PDB's CRYST1 record changed. PDB CRYST1 rounds lengths and angles, so its reconstructed box differs from exact XML vectors by about 0.00037 nm, within the 0.0005 nm precision tolerance. The full atom-map audit passes for all 73,608 atoms and all six reaction-center correspondences. The product OpenMM System is still absent; this does not complete the EVB model.

## Parameterization route

- `TPA_RESP_GAFF2_INPUT_HANDOFF.md` — mapped charge/GAFF2 input route using the currently installed free tools; no calculations run.

- `full_P_local_parameter_coverage_audit.md` — atom-by-atom mapping and source needs for all 28 changed product-site atoms; R values are provenance only.
