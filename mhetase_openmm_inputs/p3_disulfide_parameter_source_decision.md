# P3 disulfide parameter source decision

Updated: 3 November 2026

## Decision

The checked-out EVBOpenMM source contains an explicit OPLS-AA/M `CYX` residue template and disulfide patch. This is a traceable source candidate for representing the five P3 disulfide links. It is **not approved for direct insertion** into the P3 FFLD-derived system: the local charges and bonded terms do not match the P3 `SMT_param.log` assignments. Keep the P3 production R/P Systems unbuilt until one internally consistent source route is selected and reconciled.

## Structural evidence

The P3 structure contains five disulfides: CYS9–CYS50, CYS182–CYS487, CYS261–CYS278, CYS298–CYS306, and CYS535–CYS557. Their SG–SG distances are 1.999–2.091 Å in the R and P coordinate candidates. The active P3 R endpoint graph retains these links and all 8,199 FFLD-supported edges.

## Source comparison

The P3 FFLD records assign each linked sulfur an RS− label and charge −0.9 e. The EVBOpenMM OPLS-AA/M CYX source assigns SG charge −0.2175 e; its CYX residue also changes CB charge and hydrogen nonbonded values. Across ten linked cysteines, the audited OPLS candidate differs by +10.0 e in total charge relative to the P3 FFLD records. It supplies explicit S–S bond, C–S–S angle and C–S–S–C torsion terms through the OPLS source data.

The existing static comparison also finds differences in cysteine-local bonds, angles and torsions. Therefore, do not copy only the S–S bond or adjust the charge sum by hand. The complete linked-residue parameter treatment, exclusions/1–4 pairs, modified SMT boundary, total system charge and ion count must be reconciled together.

## Evidence files and source paths

- `p3_cyx_patch_audit.json` — atom-by-atom FFLD versus EVBOpenMM CYX comparison and term differences.
- `p3_opls_disulfide_support_audit.json` — OPLS XML residue/type source inventory.
- `p3_disulfide_geometry_audit.md` — structural SG–SG distances; geometry only.
- `p3_disulfide_charge_reconciliation.md` — pair-wise charge arithmetic and topology context.
- P3 assignments: `D:\MHETase\P3_MHETase\SMT_param.log` and `initial.mae`.
- EVBOpenMM templates: `D:\EVBOpenMM\src\evbopenmm\data\opls_aam\opls-aam-patches.xml` and `opls-aam.xml`; the regenerator source also has `regenerate\top_opls_aam.inp` and `regenerate\par_opls_aam.inp`.

## Required resolution before production R

1. Choose whether both endpoints will use a consistently parameterized P3 FFLD-derived route or a fully rebuilt, internally consistent alternative route. Do not make a local hybrid by mixing unmatched P3 FFLD and EVBOpenMM CYX terms.
2. Parameterize all ten linked cysteines and five S–S links under the chosen route, including charge, bonded terms, nonbonded exclusions and 1–4 interactions.
3. Preserve the MAE/FFLD-supported modified-substrate and peptide-boundary graph, then confirm the disulfide edges in the resulting topology.
4. Recompute complete-system charge and ion count from the final approved assignments.
5. Only then construct and statically audit the 84,699-particle solvated R System; apply the same source and rules to P.

This is a static source comparison and preparation note. No parameters were assigned, no System was generated, and no energy, minimization, MD, FEP, QC or EVB calculation was run.

## Parameter-generator availability and handoff

The installed EVBOpenMM OPLS module parses and converts an existing FFLD log; it is not an FFLD atom-typing/parameter-generation engine. `ffld_server` is not available in the prepared environment. The installed Open Babel 3.2.1 format list has SDF/MOL/MOL2 readers/writers but no Maestro `.mae` writer. Therefore the current workstation cannot regenerate the corrected P3 FFLD assignments from the available free tools.

The concrete next input for the selected P3 FFLD-derived route is a complete, raw FFLD assignment generated externally from `initial_mae_p3_disulfide_topology_candidate.mae`, preserving the 8,091 atom rows and including the five SG–SG links. The resulting log must be checked for all 8,204 endpoint bonds, ten linked-CYS assignments, charge closure, and term/exception provenance before serializing any R System. Do not edit `SMT_param.log` by hand or add guessed S–S force constants to the current log.

If that FFLD generator cannot be accessed, the separate alternative is a full R/P rebuild under one Amber-compatible protein/ligand force-field route. The installed Chimera AmberTools subset is not a complete AmberTools installation and does not provide the complete ff19SB/LEaP setup; the documented GAFF2 handoff alone cannot convert the P3 FFLD protein into an Amber system. Do not combine the two routes locally. Both routes remain preparation plans; no parameter-generation job was run.
