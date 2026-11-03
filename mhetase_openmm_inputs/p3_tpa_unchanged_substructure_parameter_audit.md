# P3 TPA unchanged-substructure parameter audit

**Status:** source-matched candidates are identified for the unchanged ring/remote-carboxylate region only. Product TPA partial charges remain unassigned.

The 13 atoms are C2–C7, their four ring hydrogens, and C8/O3/O4. The four atoms C1/O2/OH/HH define the changed/new acid group.

## Nonbonded classes

Every unchanged atom's FFLD type has one unique sigma/epsilon pair in the P3 FFLD log, so those values are same-source LJ candidates. The same is not true of partial charges: types 145, 146 and 271 appear with multiple charge values in the same log. Thus atom type alone cannot justify copying a product charge; no P charge is assigned here.

## Bonded term inventory

| Product term family | Within unchanged substructure | Touches changed acid group |
|---|---:|---:|
| bonds | 13 exact type-signature candidates | 4 require product terms |
| angles | 19 exact type-signature candidates | 6 require product terms |
| proper_torsions | 24 exact type-signature candidates | 10 require product terms |

The exact candidate vectors and matching FFLD source rows are in the JSON. Bond/angle/proper entries touching C1, O2, OH or HH remain unassigned.

**Improper terms:** 6 of 8 have same-source candidates; the C1 acid improper and adjacent C2 improper remain product-specific.

## Charge requirement

Keep the P TPA partial-charge array blank until a reviewed, complete 17-value set exists in atom order `C1,O2,OH,HH,C2,C3,H3,C4,H4,C5,C6,H6,C7,H7,C8,O3,O4` and sums to −1 e. The O3/O4 SDF formal-charge records are not partial charges.

This audit does not create an OpenMM System or derive any force-field value. It narrows the unchanged source region that can be carried forward after the product atom typing and complete P-state charge model are reviewed.
