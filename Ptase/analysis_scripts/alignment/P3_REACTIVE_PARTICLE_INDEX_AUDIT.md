# P3 reactive particle-index audit

**Status:** `PASS_STATIC_REFERENCE_AND_INDEX_MAPPING`

This table maps the four R→P reactive bond changes to zero-based particle indices in both shared-solvent endpoint coordinate files. R and P PDB orders differ in the modified-ligand region, so numeric indices do not necessarily match. Cross-state identity is carried by the explicit atom map. PDB order matches the builder’s topology-index convention.

| EVB bond change | R atom A | R atom B | R indices | P mapped atom A | P mapped atom B | P indices |
|---|---|---|---:|---|---|---:|
| broken in P | 1:183 C1 | 1:183 O1 | 2596–2598 | Z:1 C1 | 1:183 OG | 8074–2590 |
| broken in P | 1:562 O | 1:562 H2 | 8088–8090 | Z:1 OH | 1:183 HG | 8089–2593 |
| formed in P | 1:183 C1 | 1:562 O | 2596–8088 | Z:1 C1 | Z:1 OH | 8074–8089 |
| formed in P | 1:183 O1 | 1:562 H2 | 2598–8090 | 1:183 OG | 1:183 HG | 2590–2593 |

R and P each contain 84,699 coordinate atoms. The full atom map is bijective; all listed reactive atoms exist and mapped elements match. EVB reactive identities are the canonical atom-reference pairs. The adapter uses the R state as the scaffold source and records P indices separately. Full serials, references and SHA-256 hashes are in `p3_reactive_particle_index_audit.json`.

The pairs are C1–Ser O1 cleavage; attacking-water O–H2 cleavage; C1–water O formation; and Ser O1–H2 formation. This audit supplies no Morse parameters, product force-field terms, or validation of proton-relay path fidelity. The P3 adapter’s two-state scope still lacks an explicit transient His486–H diabatic state.

Static file audit only. No OpenMM System was constructed and no energy, minimization, MD, FEP, QC, or EVB calculation was run.
