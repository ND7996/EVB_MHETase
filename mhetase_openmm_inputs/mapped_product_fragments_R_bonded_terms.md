# R bonded-term inventory for the mapped P TPA and Ser fragments

OpenMM parsed the original deposited Amber prmtop and returned the force-field terms that involve only the mapped 28 product-fragment atoms. The full atom-referenced values are in `mapped_product_fragments_R_bonded_terms.json`.

| R term inventory | Count |
|---|---:|
| Bonds internal to mapped TPA + SER atoms | 28 |
| Angles internal to mapped TPA + SER atoms | 39 |
| Periodic dihedral entries internal to mapped fragments | 63 |
| 1–4 pairs internal to mapped fragments | 49 |
| Bonds entirely within the distal TPA core | 13 |
| Angles entirely within the distal TPA core | 19 |
| Dihedral entries entirely within the distal TPA core | 29 |
| 1–4 pairs entirely within the distal TPA core | 21 |

Here “distal TPA core” means mapped product TPA atoms outside the directly transformed set C1, O2, OH, HH, OG and HG: the aromatic ring and the distal COO− group. Those atoms retain the same connectivity between the supplied endpoint graphs. Their R bond/angle/dihedral/1–4 terms are concrete candidate values to preserve if the selected P parameterization confirms the same GAFF atom types and term conventions. Their RESP charges are still not P values: the entire product TPA fragment charge distribution must be derived for its product chemistry.

A direct topology check confirms the distal TPA core connectivity agrees between R and the product PDB: all 13 R core bonds are present in P, and there are no R-only or P-only core edges. This is an undirected graph check; the PDB topology does not validate bond orders.

The other internal fragment terms include bonds and angles around the acyl carbon, attacking-water atoms, and acyl-Ser oxygen that change state or lie next to a changed bond. The extraction also omits peptide-boundary terms involving atoms outside these 28 fragments, so it does not fill the SER183 context or CMAP requirement.

All values are from the **R** prmtop. This is an inventory for product parameter disposition, not an assignment of R terms to P. There was no product parameterization, energy/force evaluation, minimization, EVB build, or simulation.
