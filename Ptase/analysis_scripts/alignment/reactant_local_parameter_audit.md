# Reactant local parameter audit for product-state preparation

**Status:** static extraction from the serialized R OpenMM `System`; this is a reference inventory, not a product parameter set or a force-field validation. No System was deserialized into a Context and no energy or dynamics was evaluated.

## Source and indexing

Source: `mhetase_paper_amber_R_system.xml` and `mhetase_paper_amber_R.pdb` in the workspace root. The R audit records 73,608 particles, zero constraints, and OpenMM 8.5.1. The XML particle index is zero-based; the PDB serials in this local table are one-based and align as `particle_index = PDB_serial - 1` for the listed atoms. The force-field XML stores distances in nm, force constants in kJ mol⁻¹ nm⁻², epsilon in kJ mol⁻¹, sigma in nm, and partial charge in elementary charge.

The independent R particle audit confirmed all 73,608 ordered particle masses match the Amber mass class associated with their PDB elements. These model masses are rounded force-field values (for example N = 14.01 Da), not the more precise periodic-table `Element.mass`. The R System has no constraints; its reactive water O–H terms are explicit harmonic bonds. The future P System must be checked for a compatible constraint policy before deciding whether any reactive X–H constraint promotion is needed.

## Reactive-site nonbonded parameters in R

| PDB serial / atom | R charge (e) | sigma (nm) | epsilon (kJ/mol) | R chemical role |
|---|---:|---:|---:|---|
| 2597 SMT183:C1 | +0.663940 | 0.339967 | 0.359824 | Acyl carbon |
| 2598 SMT183:O2 | −0.549431 | 0.295992 | 0.878640 | Carbonyl oxygen |
| 2599 SMT183:O1 | −0.402287 | 0.300001 | 0.711280 | Acyl-Ser ester oxygen |
| 68233 HOH1:O | −0.834000 | 0.315075 | 0.635968 | Attacking water oxygen |
| 68234 HOH1:H1 | +0.417000 | 0.089090 | 0 | Water proton retained on TPA OH |
| 68235 HOH1:H2 | +0.417000 | 0.089090 | 0 | Transferred proton, ultimately Ser HG in P |

The R water entries correspond to the deposited TIP3P-like water model. They are **not** suitable P parameters for O/H atoms that become TPA OH/HH or Ser OG/HG. Similarly, the R C1/O2/O1 charges and LJ terms describe the acylated substrate environment and must not be copied blindly to the product topology.

## Selected R bonded terms surrounding the chemistry

| R bond | r₀ (nm) | k (kJ mol⁻¹ nm⁻²) | P-state consequence |
|---|---:|---:|---|
| C1(2597)–O2(2598) | 0.1218 | 533,627.36 | The same nuclei remain bonded, but P carboxylic-acid/carboxylate valence and charge distribution differ; derive/validate P terms. |
| C1(2597)–O1(2599) | 0.1358 | 327,021.44 | R ester bond; this harmonic term is replaced by the EVB reactive treatment in the state where bonded. |
| O1(2599)–CB(2600) | 0.1432 | 258,236.48 | Ser side-chain C–O identity is retained, but P uses standard Ser OG–CB chemistry; audit compatible local terms. |
| O(68233)–H1(68234) | 0.09572 | 462,750.40 | In P becomes TPA OH–HH, not a solvent-water parameter assignment. |
| O(68233)–H2(68235) | 0.09572 | 462,750.40 | R water bond; broken across endpoints and replaced by the reactive EVB term. |
| H1(68234)–H2(68235) | 0.15136 | 462,750.40 | Present as a harmonic water-geometry term in the serialized R bond force. It represents the HOH geometry through the H···H separation; it is not a chemical bond to parameterize as an extra deacylation Morse pair. |

The R XML also has angles around the acyl C1/O1 fragment and the water. For example, O2–C1–O1 (`p1=2597,p2=2596,p3=2598` in XML zero-based particle numbering, corresponding to PDB serials 2598, 2597, 2599) has equilibrium angle 2.15111922 rad and k 630.1104 kJ mol⁻¹ rad⁻². These are R state values and do not establish suitable P values for changed valence. A complete P comparison must include every bond, angle, proper/improper torsion, CMAP, nonbonded exception, and state-dependent exclusion—not just the terms tabulated here.

**EVB-specific warning and handling hypothesis:** `EVBSystem.get_forming_breaking_bond_pairs()` derives reactive pairs from `HarmonicBondForce` topology. It will see this R-only H1–H2 geometry term as a fifth pair if the unmodified R System is compared with a P System lacking that term. The source Amber topology also has this term in `BONDS_INC_HYDROGEN`, confirming it is part of the supplied water model. A plausible faithful EVB treatment is to retain the term as an R-only lambda-weighted harmonic contribution, explicitly exclude it from chemical Morse/soft-pair replacement, and retain the full R/P bond inventories when applying state-dependent exclusion patches. This requires an EVBOpenMM builder extension because the stock Morse replacement has no pair-list override. Validate the extension before use. The four-pair `reaction_map.json` remains the chemical reaction map, not the complete implementation-level harmonic inventory.

## What this audit establishes for P preparation

- Preserving nuclei and masses across R/P is compatible with reassigning charges, LJ and bonded terms according to each state's chemistry.
- The attacking water oxygen and H1 become part of the TPA acid fragment; they cannot retain water-model charges/LJ.
- Water H2 becomes Ser HG in the P endpoint; its P bonded/nonbonded parameters must be compatible with Ser hydroxyl chemistry.
- Regenerated Ser225 must use the P-state Ser residue chemistry; do not retain the custom acyl-Ser charges/types from R.
- TPA's product formal charge and atom-resolved charges must be derived as a whole product fragment. The candidate assignment is one COOH and one COO⁻ (net −1), with O3/O4 equivalence treated consistently.
- These R values are a provenance baseline for comparison. They do not supply GAFF/RESP product parameters, prove the proposed product protonation state, or fit Morse/coupling/energy-shift terms.

## Extraction method and limitation

Values above were read directly from the OpenMM XML `NonbondedForce/Particles` and `HarmonicBondForce/Bonds` entries, cross-referenced to R PDB serials. This is a read-only parameter inspection. No force evaluation, energy minimization, parameterization, or simulation was performed.
