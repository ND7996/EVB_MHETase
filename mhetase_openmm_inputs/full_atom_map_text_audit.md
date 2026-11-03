# Full R/P atom-map text audit

**Result:** text-level and exact OpenMM PDB parsing checks pass for the full-system mapping.

## Verified from the files

- The R PDB, P candidate PDB, and compressed map each contain 73,608 records/pairs with contiguous serials 1–73,608.
- All map references are unique on both R and P sides; all are four-field records with the expected R/P state labels and integer residue IDs.
- By preserved serial, each mapped atom name and chain matches its corresponding raw PDB record, and R/P element identity matches.
- The six key reaction-center correspondences (serials 2597, 2598, 2599, 68233, 68234, 68235) match the declared C1, O2, Ser O, water O, water H1, and water H2 assignments.
- The audit does not assume R and P particle indices are equal because the explicit reference map is the cross-state identity source.

## Exact OpenMM PDB parser check

The project's `quimica-echem` environment contains OpenMM 8.5.1. Both exact PDBs were loaded through `openmm.app.PDBFile`; all 73,608 references per state were unique, all map endpoints existed, residue IDs (including extended solvent IDs) matched the map's integer IDs, and mapped elements agreed. The mapped R mass reference is stored in `r_mapped_particle_mass_reference.json.gz`; it records R System masses by both R and P `AtomReference` so the future P System can be checked without assuming equal particle indices or using periodic-table masses.

No EVBSystem was constructed and `ensure_atom_mapping_complete` was not invoked because validated product terms and EVB parameters are not yet available. Equivalent complete-reference and element checks were performed directly with OpenMM PDBFile.

The reproducible current-session check is `openmm_reference_mapping_audit.py` in the workspace root (OpenMM 8.5.1.dev-f7fa0c2). It parsed both 73,608-atom endpoint PDBs and matched every mapped AtomReference exactly by state, chain, residue ID, and atom name, with no duplicate references or element mismatches (73,608 pairs; zero errors). The same script parsed P3 `initial_structure.pdb` (8,091 atoms, 562 residues, two chains) and `intermedia_structure.pdb` (8,091 atoms, 561 residues, one chain), and printed the mapped SMT183/HIS486 atom inventories. These P3 structures are separate pathway/reactant references; they are not substituted for the full-system R/P endpoints.

Reproduce the text-level audit with `python mhetase_openmm_inputs/audit_full_atom_map_text.py`. Reproduce exact parsing and R mass-reference generation with `python mhetase_openmm_inputs/build_r_mass_reference.py` using the project's OpenMM-enabled Python from the workspace root. It deserializes XML and parses structures, but does not create a Context or run a workflow.
