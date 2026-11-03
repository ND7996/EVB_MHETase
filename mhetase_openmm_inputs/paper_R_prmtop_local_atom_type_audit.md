# Deposited Amber prmtop local atom-type audit

The deposited `wtstep2.top` was parsed with ParmEd. For all 28 mapped R-site particles, atom order/name, mass, partial charge and epsilon reconcile with the prior serialized-R OpenMM audit within 2×10⁻⁷; sigma also matches wherever epsilon is nonzero. For water hydrogens, epsilon is zero, so sigma is physically irrelevant and ParmEd/Amber prmtop and OpenMM may store different arbitrary values. This confirms the atom-type source and local nonbonded provenance; R charges are not P charges.

| R type | Count in 28-atom patch |
|---|---:|
| C | 3 |
| CA | 6 |
| CT | 2 |
| H | 1 |
| H1 | 3 |
| HA | 4 |
| HW | 2 |
| N | 1 |
| O | 2 |
| O2 | 2 |
| OS | 1 |
| OW | 1 |

## Product-side disposition

- TPA ring and remote carboxylate atoms: R GAFF type/LJ values are candidate transfers only; check the product GAFF2 typing and recompute the full TPA RESP charge vector.
- C1/O2: retain only if product GAFF2 atom typing confirms compatible carbonyl types and bonded terms.
- Former water O/H1 (P TPA OH/HH): new product hydroxyl GAFF2 types and bonded terms are required; do not retain OW/HW water parameters.
- Former Ser O1 and water H2: use the standard Ser template candidates for the hydroxyl, with site-specific charge/bond reassignment.
- Ser peptide-boundary and CMAP terms remain subject to the separate R/P patch audit.

The JSON gives all 28 mapped atom references, exact R types and source values. These are provenance/candidates only; no product parameter assignment or OpenMM System was created.
