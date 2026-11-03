# P3 disulfide geometry audit

**Status:** `FIVE_DISULFIDES_RETAINED_WITH_COVALENT_LENGTH_GEOMETRY_IN_R_AND_P`

The five SG-SG links have distances from 1.999 to 2.091 Å in R and 1.999 to 2.091 Å in P. The original, active R and active P endpoint structures preserve identical CB/SG coordinates at all five sites (maximum displacement 0.000000 Å).

| Disulfide | SG-SG distance (Å) | CB-SG-SG angles (degrees) | CB-SG-SG-CB dihedral (degrees) |
|---|---:|---:|---:|
| CYS9:SG-CYS50:SG | 1.999 | 101.4, 104.0 | 76.8 |
| CYS182:SG-CYS487:SG | 2.072 | 107.1, 104.8 | -100.4 |
| CYS261:SG-CYS278:SG | 2.041 | 105.1, 108.3 | 76.2 |
| CYS298:SG-CYS306:SG | 2.091 | 105.1, 105.7 | 89.3 |
| CYS535:SG-CYS557:SG | 2.018 | 108.6, 103.0 | -82.2 |

These are coordinate measurements, not force-field validation. They support retaining the links but do not supply or validate CYX charges, bond/angle/torsion values, or exception rules.

Input hashes and atom-index mapping are in `p3_disulfide_geometry_audit.json`. Reproduce with `python audit_p3_disulfide_geometry.py` from this directory.
