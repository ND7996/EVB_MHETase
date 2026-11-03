# P3 reactive-site atom charge-transfer ledger

**Status:** all 28 R source charges are mapped; the 17 product TPA partial charges remain blank; the 11 product Ser values are same-source candidates only.

The R-to-P local target is −1 e. The two formal-charge resonance representations of TPA are not partial charges.

| P fragment / atom | R source atom | R FFLD q (e) | P formal q, O3/O4 forms (e) | P partial-charge candidate (e) | Status |
|---|---|---:|---:|---:|---|
| TPA:C1 | `R/1/183/C1` | 0.625000 | 0 / 0 | — | missing product fit |
| TPA:O2 | `R/1/183/O2` | -0.430000 | 0 / 0 | — | missing product fit |
| TPA:C2 | `R/1/183/C2` | -0.115000 | 0 / 0 | — | missing product fit |
| TPA:C3 | `R/1/183/C3` | -0.115000 | 0 / 0 | — | missing product fit |
| TPA:H3 | `R/1/183/H3` | 0.115000 | 0 / 0 | — | missing product fit |
| TPA:C4 | `R/1/183/C4` | -0.115000 | 0 / 0 | — | missing product fit |
| TPA:H4 | `R/1/183/H4` | 0.115000 | 0 / 0 | — | missing product fit |
| TPA:C5 | `R/1/183/C5` | -0.115000 | 0 / 0 | — | missing product fit |
| TPA:C6 | `R/1/183/C6` | -0.115000 | 0 / 0 | — | missing product fit |
| TPA:H6 | `R/1/183/H6` | 0.115000 | 0 / 0 | — | missing product fit |
| TPA:C7 | `R/1/183/C7` | -0.115000 | 0 / 0 | — | missing product fit |
| TPA:H7 | `R/1/183/H7` | 0.115000 | 0 / 0 | — | missing product fit |
| TPA:C8 | `R/1/183/C8` | 0.715000 | 0 / 0 | — | missing product fit |
| TPA:O3 | `R/1/183/O3` | -0.800000 | -1 / 0 | — | missing product fit |
| TPA:O4 | `R/1/183/O4` | -0.800000 | 0 / -1 | — | missing product fit |
| TPA:OH | `R/1/562/O` | -0.820000 | 0 / 0 | — | missing product fit |
| TPA:HH | `R/1/562/H1` | 0.410000 | 0 / 0 | — | missing product fit |
| SER183:N | `R/1/183/N` | -0.500000 | 0 / 0 | -0.500000 | same-source Ser candidate; site review pending |
| SER183:H | `R/1/183/H` | 0.300000 | 0 / 0 | 0.300000 | same-source Ser candidate; site review pending |
| SER183:CA | `R/1/183/CA` | 0.140000 | 0 / 0 | 0.140000 | same-source Ser candidate; site review pending |
| SER183:HA | `R/1/183/HA` | 0.060000 | 0 / 0 | 0.060000 | same-source Ser candidate; site review pending |
| SER183:CB | `R/1/183/CB` | 0.190000 | 0 / 0 | 0.145000 | same-source Ser candidate; site review pending |
| SER183:HB2 | `R/1/183/HB2` | 0.030000 | 0 / 0 | 0.060000 | same-source Ser candidate; site review pending |
| SER183:HB3 | `R/1/183/HB3` | 0.030000 | 0 / 0 | 0.060000 | same-source Ser candidate; site review pending |
| SER183:OG | `R/1/183/O1` | -0.330000 | 0 / 0 | -0.683000 | same-source Ser candidate; site review pending |
| SER183:HG | `R/1/562/H2` | 0.410000 | 0 / 0 | 0.418000 | same-source Ser candidate; site review pending |
| SER183:C | `R/1/183/C` | 0.500000 | 0 / 0 | 0.500000 | same-source Ser candidate; site review pending |
| SER183:O | `R/1/183/O` | -0.500000 | 0 / 0 | -0.500000 | same-source Ser candidate; site review pending |

**R mapped FFLD sum:** -1.000000 e (28 atoms). **P Ser candidate sum:** -0.000000 e (11 atoms). **Required TPA product partial-charge sum:** −1 e; not yet assigned.

The next needed charge input is a reviewed 17-value TPA partial-charge set in the explicit atom order given in the JSON. Keep all TPA partial charges blank until a documented charge method produces them. The TPA formal charge −1 and O3/O4 localized formal assignments must not be pasted into EVBOpenMM as partial charges.

Reproduce with `audit_p3_reactive_site_charge_transfer_ledger.py`. No QM, RESP fit, force-field assignment, OpenMM energy, minimization, MD, FEP or EVB calculation is performed by this audit.
