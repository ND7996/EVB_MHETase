# R/P OpenMM particle-audit contract

`audit_rp_particle_systems.py` is the static gate for the future product-state OpenMM XML. It does not create a Context or evaluate forces. Run it with the project's OpenMM-enabled Python only after a product System has been built and independently audited.

Expected P System path: `mhetase_product_geometry_candidate_system.xml` in the workspace root. The checker exits with `NOT READY` while that file is absent; the product PDB and TPA SDFs are not accepted as a substitute.

When the P XML exists, the checker will:

1. Parse each state PDB with OpenMM `PDBFile` and deserialize its own XML System.
2. Require each System particle count to match that state's own PDB topology and compare masses by that topology's reference-to-index order.
3. Require the 73,608-entry R/P atom map to be bijective over both parsed topologies and element-consistent.
4. Compare every R particle mass to the stored R mass reference, then compare every P particle mass to the mass of its mapped R identity. It never assumes R and P raw indices match and never substitutes periodic-table element masses for the serialized Amber model masses.
5. Compare the constraint pair sets and lengths after translating both states through the atom map. Constraint changes are not silently accepted.
6. Print force-class inventories for review.

This gate does **not** validate charges, force parameters, bond/angle/torsion/CMAP terms, nonbonded exceptions or exclusions, reactive Morse/soft-pair terms, energy/force finiteness, endpoint stability, or whether the two-state surface reproduces the paper's mechanism. Those remain separate required audits. No P System is currently present, so the checker cannot pass yet.

OpenMM serialized System particles do not store atom names. The checker cannot detect a permutation of same-mass atoms from XML alone. Preserve the construction provenance showing that each System was created directly from its own parsed PDB topology, and independently audit its bonded/nonbonded terms against that topology. A passing particle check is not by itself proof of complete atom-order identity.
