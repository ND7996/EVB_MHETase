# Independent Open Babel check of P3 product TPA structures

**Result:** both SDF alternatives pass a structure-only parse and canonical-graph comparison. No partial charges or force-field parameters were generated.

Open Babel: `Open Babel 3.2.1 -- Aug 19 2026 -- 17:09:32`

| Input | Atoms / bonds | Formal charge | Localized negative atom | C8–O3 / C8–O4 | Canonical graph |
|---|---:|---:|---|---|---|
| `tpa_product_O3_negative_3D.sdf` | 17 / 17 | -1 | O3 | 1 / 2 | Same as other input |
| `tpa_product_O4_negative_3D.sdf` | 17 / 17 | -1 | O4 | 2 / 1 | Same as other input |

Both retain C1=O2, C1–OH and OH–HH in the mapped product fragment. The O3/O4 alternatives have identical Open Babel canonical SMILES, so they are resonance-localized graph representations of the same monoanion. The audit script checks the SDF atom-name order, explicit formal-charge record, key bond orders and Open Babel canonical output.

**Boundary:** Open Babel canonicalization validates molecular identity only. It does not provide product RESP charges, OPLS/GAFF bonded or Lennard-Jones parameters, or EVB reactive terms. Any atomic charges printed by Open Babel reporting plugins are intentionally excluded from this audit.
