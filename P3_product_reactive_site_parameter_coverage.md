# P3 product reactive-site parameter coverage

**Status:** candidate inventory only; no product atom parameter record is approved and no product OpenMM System exists.

| Fragment | Atom | Current source evidence | What remains |
| TPA | C1 | OPLS type 471; q=0.625 e; LJ=(3.75 A, 0.105 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| TPA | O2 | OPLS type 281; q=-0.43 e; LJ=(2.96 A, 0.21 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| TPA | C2 | OPLS type 145; q=-0.115 e; LJ=(3.55 A, 0.07 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| TPA | C3 | OPLS type 145; q=-0.115 e; LJ=(3.55 A, 0.07 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| TPA | H3 | OPLS type 146; q=0.115 e; LJ=(2.42 A, 0.03 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| TPA | C4 | OPLS type 145; q=-0.115 e; LJ=(3.55 A, 0.07 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| TPA | H4 | OPLS type 146; q=0.115 e; LJ=(2.42 A, 0.03 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| TPA | C5 | OPLS type 145; q=-0.115 e; LJ=(3.55 A, 0.07 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| TPA | C6 | OPLS type 145; q=-0.115 e; LJ=(3.55 A, 0.07 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| TPA | H6 | OPLS type 146; q=0.115 e; LJ=(2.42 A, 0.03 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| TPA | C7 | OPLS type 145; q=-0.115 e; LJ=(3.55 A, 0.07 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| TPA | H7 | OPLS type 146; q=0.115 e; LJ=(2.42 A, 0.03 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| TPA | C8 | OPLS type 271; q=0.715 e; LJ=(3.75 A, 0.105 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| TPA | O3 | OPLS type 272; q=-0.8 e; LJ=(2.96 A, 0.21 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| TPA | O4 | OPLS type 272; q=-0.8 e; LJ=(2.96 A, 0.21 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| TPA | OH | OPLS type 133; q=-0.82 e; LJ=(3.1656 A, 0.1554 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| TPA | HH | OPLS type 134; q=0.41 e; LJ=(0.0 A, 0.0 kcal/mol) | R-to-P charge/type/LJ and local bonded review |
| SER183 | N | OPLS type 238; q=-0.5 e; LJ=(3.25 A, 0.17 kcal/mol) | P3 boundary, CMAP, exceptions and full-system reconciliation |
| SER183 | H | OPLS type 240; q=0.3 e; LJ=(0.5 A, 0.03 kcal/mol) | P3 boundary, CMAP, exceptions and full-system reconciliation |
| SER183 | CA | OPLS type 224; q=0.14 e; LJ=(3.5 A, 0.066 kcal/mol) | P3 boundary, CMAP, exceptions and full-system reconciliation |
| SER183 | HA | OPLS type 140; q=0.06 e; LJ=(2.5 A, 0.03 kcal/mol) | P3 boundary, CMAP, exceptions and full-system reconciliation |
| SER183 | CB | OPLS type 135; q=0.145 e; LJ=(3.5 A, 0.066 kcal/mol) | P3 boundary, CMAP, exceptions and full-system reconciliation |
| SER183 | HB2 | OPLS type 140; q=0.06 e; LJ=(2.5 A, 0.03 kcal/mol) | P3 boundary, CMAP, exceptions and full-system reconciliation |
| SER183 | HB3 | OPLS type 140; q=0.06 e; LJ=(2.5 A, 0.03 kcal/mol) | P3 boundary, CMAP, exceptions and full-system reconciliation |
| SER183 | OG | OPLS type 154; q=-0.683 e; LJ=(3.12 A, 0.17 kcal/mol) | P3 boundary, CMAP, exceptions and full-system reconciliation |
| SER183 | HG | OPLS type 240; q=0.418 e; LJ=(0.5 A, 0.03 kcal/mol) | P3 boundary, CMAP, exceptions and full-system reconciliation |
| SER183 | C | OPLS type 235; q=0.5 e; LJ=(3.75 A, 0.105 kcal/mol) | P3 boundary, CMAP, exceptions and full-system reconciliation |
| SER183 | O | OPLS type 233; q=-0.5 e; LJ=(2.96 A, 0.21 kcal/mol) | P3 boundary, CMAP, exceptions and full-system reconciliation |

## Coverage summary

- 28 local product atoms: 17 TPA and 11 regenerated Ser.
- 0 of 28 have fully validated P-state parameter records.
- TPA C1, O2, OH and HH need product-group parameter generation; the other TPA entries are R-state transfer candidates only.
- The 11 Ser entries are same-source standard-Ser candidates, not validated site parameters.
- Ser candidate internal terms: 10 bonds, 15 angles, 18 propers, 0 impropers. Boundary terms still require review.

Do not feed these source candidates into EVB as if they were a finished P state. See the JSON ledger for atom references and provenance.

The 28 product-to-reactant atom references have been reconciled against the active P3 R and P endpoint structures; all mapped elements match. In particular, regenerated `SER183:OG` maps to `R SMT183:O1`, and `SER183:HG` maps to attacking-water `R HOH562:H2`. See `mhetase_openmm_inputs/p3_product_parameter_coverage_mapping_audit.md`. Parameter dispositions are unchanged.
