# Full-system OpenMM coordinate and R-System audit

Date: 3 November 2026  
Runtime: OpenMM 8.6.1  
Audit script: `mhetase_openmm_inputs/audit_openmm_full_endpoint_mapping.py`

## Passed checks

- OpenMM parsed 73,608 atoms from the R PDB and 73,608 from the P coordinate candidate.
- All 73,608 mapping records resolved by full AtomReference (state, chain, residue ID, atom name) to one unique atom in each OpenMM topology; mapped elements agree.
- All six declared reaction-center atom correspondences match the full map.
- The paper-derived R XML deserializes to an OpenMM System with 73,608 particles. Its particle charge sum is approximately 0 e; this reports the serialized particle charge arithmetic and does not independently validate the force field.
- R and P coordinate files have identical periodic box vectors (maximum difference 0 nm). Both rounded PDB CRYST1 boxes also agree with the authoritative R System XML box within 5e-4 nm; the remaining component delta is expected from PDB rounding of cell angles and lengths.
- Separate read-only XML audits confirm R particle masses match PDB element classes and that the four expected R/P reactive pair bond/exception states are present in R.

## Still missing

`mhetase_product_geometry_candidate_system.xml` is absent, so no product System or paired-system force/topology audit was possible. This check creates no Context and evaluates no energies. It does not validate every force term or parameter provenance in the existing R System.
