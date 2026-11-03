# P3 full shared-solvent endpoint connectivity audit

**Status:** `PASS_FULL_SOLVATED_REFERENCE_MAP_AND_REACTIVE_LINKS`

Both coordinate PDBs contain 84,699 atoms. The full cross-state atom map is bijective and element-consistent. This audit checks the four reactive atom identities across those files, explicit substrate/disulfide CONECT records, standard HOH O/H1/H2 residue grouping, and the existing dry-endpoint OpenMM graph audit (R_P_GRAPH_DIFFERS_BY_EXACTLY_FOUR_INTENDED_REACTIVE_BONDS__DISULFIDES_PRESERVED).

| Endpoint feature | R/P check |
|---|---|
| R acyl C1–Ser O1 CONECT | PASS |
| R attacking water O/H2 in HOH | PASS |
| P TPA C1–attacking-water-derived OH CONECT | PASS |
| P regenerated Ser183 OG/HG in same SER | PASS |

All five mapped disulfide pairs are explicitly present in both full coordinate files. R/P water residue counts are 25537 / 25536.

Cross-checking full-coordinate references against the dry OpenMM graph audit establishes the expected endpoint bond-change pattern. This supplements, but does not replace, the dry graph audit and does not reconstruct every full-solvent protein bond, determine bond orders or force constants, validate parameters, create Systems, or establish proton-transfer timing or EVB path fidelity. No OpenMM System/Context or molecular calculation was performed.

Machine-readable report with input hashes: `p3_full_solvated_endpoint_connectivity_audit.json`.
