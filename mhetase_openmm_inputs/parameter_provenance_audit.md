# Parameter provenance audit for the MHETase R and P states

**Audit date:** 2026-11-02  
**Scope:** identify force-field provenance and compare candidate product protein terms against the current R System. A protein-only candidate System was generated from the installed Amber19 ff19SB XML for static term extraction. No TPA parameters, complete P System, EVB parameters, QM fit, or simulation were generated/run.

## What the sources establish

- Platero-Rochart et al. describe ff19SB for the protein and GAFF/AMBER atom types with RESP charges for the manually modified acylated Ser225(TPA) residue. The reported charge workflow is RHF/6-31G** RESP on a B3LYP/6-31+G* optimized geometry using AmberTools antechamber. This is the paper’s **reactant/acyl-enzyme** setup; it does not provide released-TPA/regenerated-Ser parameters. DOI: 10.1021/acs.jcim.3c00772.
- The currently audited paper-derived R OpenMM System is Amber-family and has 73,608 particles. Its reactive-site values are recorded in `reactant_local_parameter_audit.md`.
- The P3 `SMT_param.log` begins with FFLD version 4.1.0, describes the 8,091-atom P3 `initial_structure.pdb`, and explicitly labels the assigned table “OPLSAA FORCE FIELD TYPE ASSIGNED.” It is provenance for the P3 starting model, not the paper’s GAFF/RESP product parameters.
- The isolated P3 `smt.pdb` contains 40 atoms; `SMTparam.ffld11` contains a 40-atom OPLS-AA assignment table and reports total charge 0. The fragment is not the released product endpoint, and its OPLS-AA values must not be copied into the Amber-family R/P Systems.
- `SMT2param.ffld11` is not a completed parameter file. It contains FFLD Lewis-structure warnings and a fatal unresolved error at atom 3, followed by “Skipping molecule.” Treat it as a failed attempt, not a parameter source.

## Consequence for the product state

The P endpoint needs one internally consistent parameterization compatible with the chosen R System. A standard Ser parameter source is now identified inside that System: all 39 standard Ser residues have identical within-residue parameters, and the P candidate SER183 has the matching 11-atom inventory. The CYS182–SER183–GLU184 boundary terms and backbone CMAP still require site-specific reconstruction/audit. The closest force-field-family reproduction of the Pedro setup is product-specific Amber/GAFF plus RESP for the complete TPA product fragment, together with compatible standard Ser225 and audited state-specific protein/solvent terms. This remains a proposed route, not a completed P state. The actual acid/monoanion assignment, charge symmetry for O3/O4, geometry, atom ordering, RESP restraint procedure, and parameter provenance must be recorded before building P.

In the active `quimica-echem` environment, OpenMM 8.5.1.dev-f7fa0c2 and RDKit 2026.03.2 import successfully. OpenFF, OpenMMForceFields, AmberTools, and ParmEd do not import; `antechamber`, `sqm`, `tleap`, `parmchk2`, and `resp` executables were not found in the checked environment binary directories. Therefore this environment supports structural/PDB/XML audits, SDF sanitization, protein-only ff19SB System construction, and template matching, but the paper-like product RESP/GAFF generation step is unavailable here. No substitute small-molecule force field or guessed TPA values have been selected.

A later protein-only OpenMM build using the bundled Amber19 ff19SB templates matched all 561 P-candidate protein residues and generated candidate local CYS182–SER183–GLU184 bonded/CMAP terms. This supplies a candidate context-term source, not an integrated P state. The exact CMAPs crossing the peptide boundaries are recorded in `ff19sb_product_site_context_terms_candidate.json`. The Amber19 template matcher still fails at TPA when that residue is retained, because no TPA template is supplied. See `ff19sb_product_site_context_audit.md` and `product_protein_plus_tpa_template_match_audit.json`.

A mapped static term comparison was then performed between the product protein-only Amber19 build and the paper-derived R System. It flags broad bond/angle/torsion/exception differences; 558 of 559 CMAP signatures match, with one additional candidate product-site CMAP. Therefore the generated Amber19 protein component is not a drop-in replacement for R. See `p_protein_vs_r_bonded_parameter_audit.md`; resolve the source/version difference before transferring any terms.

The original R prmtop atom types, masses, and charges have now been extracted for all 28 mapped P TPA/SER atoms (`mapped_product_fragments_R_atom_type_inventory.json`). This is a reactant reference inventory, not product parameter assignment; most importantly, the P TPA charge distribution and regenerated Ser terms remain to be derived and checked.

## Required next artifacts

1. A product-fragment parameterization record with method, geometry, formal charge, RESP settings, fitted atom charges, GAFF types, bonded/LJ terms, and O3/O4 symmetry treatment.
2. The standard Ser template candidate must be combined with audited site-specific peptide-boundary/CMAP terms and then checked in the complete P System.
3. A complete P OpenMM System XML on the exact P topology order, with atom-map, mass, total-charge, force-term and exclusion audits against R.
4. A separate EVB fit record for the four reactive Morse terms, soft-pair treatment, R/P energy offset and coupling, backed by mechanism-resolving reference data. Ordinary GAFF/RESP parameters do not determine EVB parameters.

Until these are present and reviewed, P is coordinates only and the reaction model remains **NO-GO for sampling**.

## Separate tool-environment update (3 November 2026)

The executable checks above applied to the `quimica-echem` package environment only. A later inventory found Antechamber 17.3, ParmChk2, RESPGen, SQM, SLEaP, and GAFF2 data files in Chimera's separate AmberTools bundle, plus VeloxChem 1.0rc4 `RespChargesDriver` in `quimica-echem`. See `TPA_RESP_GAFF2_INPUT_HANDOFF.md`. This establishes a possible tool route, not generated or approved parameters. The full AmberTools bundle lacks an ff19SB LEaP recipe, so the audited R System remains the unchanged environment reference.
