# R OpenMM System particle audit

**Result:** the existing R OpenMM XML passes an ordered particle count and element-mass comparison against the R PDB.

- R PDB atom records: 73,608; serials are contiguous 1–73,608 and ordered.
- R System XML particles: 73,608.
- Every XML particle mass matches the corresponding Amber force-field mass class used for that PDB element. These are the exact masses to preserve across mapped R/P atoms (for example, Amber N = 14.01 Da); they need not equal OpenMM's periodic-table `Element.mass` (N = 14.00672 Da).
- Element inventory: C 2,600; Ca 1; H 47,610; N 728; Na 8; O 22,633; S 28.
- R System constraints: zero. The reactive water O–H bonds are explicit harmonic bonds in the XML, not constraints, so no R-side constraint promotion is needed for these pairs. Require the future P System to use a compatible constraint policy and explicitly inspect its reactive X–H terms.

The exact OpenMM 8.5.1 PDB parser and XML deserializer were subsequently used in the `quimica-echem` environment to verify reference mapping and record-order mass correspondence; see `full_atom_map_text_audit.md` and `r_mapped_particle_mass_reference.json.gz`. This establishes particle count/order and actual model masses; it does not prove all bonded/nonbonded terms are chemically attached or parameterized correctly. The complete force topology, exclusions, charges and product comparison remain necessary.

Reproduce with `python mhetase_openmm_inputs/audit_r_system_particles.py` from the workspace root.
