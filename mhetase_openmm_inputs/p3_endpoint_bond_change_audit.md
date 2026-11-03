# P3 mapped R to P endpoint bond-change audit

**Status:** `R_P_GRAPH_DIFFERS_BY_EXACTLY_FOUR_INTENDED_REACTIVE_BONDS__DISULFIDES_PRESERVED`

The active dry endpoints each contain 8091 atoms and 8204 bonds. After applying the supplied one-to-one atom map, the graph differs by exactly 4 bonds, with no mapped element mismatches.

| Change | Mapped atoms |
|---|---|
| Broken R to P | `C1 (chain 1, residue 183)` / `O1 (chain 1, residue 183)` |
| Broken R to P | `O (chain 1, residue 562)` / `H2 (chain 1, residue 562)` |
| Formed R to P | `C1 (chain 1, residue 183)` / `O (chain 1, residue 562)` |
| Formed R to P | `O1 (chain 1, residue 183)` / `H2 (chain 1, residue 562)` |

The expected four changes are: break C1-Ser O1 and attacking-water O-H2; form C1-attacking-water O and Ser O1-H2. All five mapped disulfide edges are present in both endpoints.

This establishes endpoint graph consistency only; it does not establish proton-transfer timing, tetrahedral-intermediate energetics, parameter correctness, or EVB validity.

Reproduce with `python audit_p3_endpoint_bond_changes.py` from this directory. Input hashes are in `p3_endpoint_bond_change_audit.json`.
