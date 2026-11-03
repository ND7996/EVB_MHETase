# Product-state atom-by-atom parameter disposition

**Purpose:** explicit R→P handoff for parameter generation and the later OpenMM comparison. This assigns each product atom a parameterization disposition; it does not contain or invent parameter values. Atom indices below are local to the fragment handoff, not OpenMM particle indices.

## P-state fragment inventory and disposition

| P residue / atom(s) | Count | R identity / chemical change | P parameter disposition |
|---|---:|---|---|
| `TPA: C1` | 1 | R `SMT183:C1`, serial 2597; remains the electrophilic carbon but changes from acyl-enzyme ester to TPA acid/carboxylate center | **Reparameterize as product TPA.** New bonded terms/charges for the acid product; include in endpoint EVB reactive pair C1–water O. Do not retain R acyl-carbon terms as P values. |
| `TPA: O2` | 1 | R `SMT183:O2`, serial 2598; bonded to C1 in both endpoints, but electronic/valence environment changes | **Reparameterize as product TPA.** Not an endpoint forming/breaking Morse pair; validate C1–O2 bonded term, angles, charges and LJ against suitable reference. |
| `TPA: OH` | 1 | R `WAT20616:O`, serial 68233; attacking water oxygen becomes TPA hydroxyl oxygen and forms C1–OH | **Reparameterize as product TPA.** Replace water model terms; endpoint reactive pair C1–OH. |
| `TPA: HH` | 1 | R `WAT20616:H1`, serial 68234; retained water proton becomes the hydroxyl proton on OH | **Reparameterize as product TPA.** Replace water H terms with acid OH terms; audit OH–HH bond and associated angles. |
| `TPA: C2,C3,C4,C5,C6,C7,C8` | 7 | Correspond to the aromatic TPA ring/substituent atoms in R `SMT183`; the ring remains but the attached group chemistry and fragment charge distribution change | **Parameterize as part of the complete product TPA fragment.** Compare types/charges/LJ to R and explain every difference. Do not copy R RESP charges wholesale. |
| `TPA: H3,H4,H6,H7` | 4 | Corresponding aromatic hydrogens in R `SMT183` | **Parameterize with product TPA.** Mass/nuclear identity is preserved; charges/types must follow the product fragment fit. |
| `TPA: O3,O4` | 2 | Corresponding R `SMT183:O3/O4`; terminal carboxylate remains in the candidate P fragment | **Parameterize together as resonance-equivalent carboxylate oxygens.** Product TPA candidate net formal charge −1; constrain/evaluate O3/O4 charge equivalence unless a validated asymmetric environment justifies otherwise. |
| `SER183: OG` | 1 | R `SMT183:O1`, serial 2599; ester oxygen becomes standard Ser hydroxyl oxygen | **Use compatible product Ser parameters.** The R System’s 39 standard SER residues provide an exact within-residue parameter candidate (see `standard_ser_template_candidate_from_R.json`); still rebuild/audit the CYS182–SER183–GLU184 boundary terms and CMAP. Remove custom acyl-Ser P-state charges/types; endpoint reactive pair OG–H2 forms in P. |
| `SER183: HG` | 1 | R `WAT20616:H2`, serial 68235; water proton is assigned through His relay to Ser HG in P | **Parameterize as Ser hydroxyl H.** It is not a water H in P. Endpoint reactive pair OG–HG forms in P. |
| `SER183: N,H,CA,HA,CB,HB2,HB3,C,O` | 9 | Standard Ser225 backbone and beta carbon/hydrogens retained from the mapped residue | **Reuse compatible standard protein terms only after audit.** Check atom identity, ff19SB/protein force-field provenance, local angles/torsions/impropers and exclusions around OG. Product PDB topology must match its own System particle order. |

Count check: TPA 17 atoms + regenerated Ser183 11 atoms = 28 local product atoms. The atom map preserves the total 73,608-particle system; all other mapped protein, solvent and ion atoms are candidates for reuse only where chemical identity/environment is unchanged and a full per-atom comparison confirms it.

## Product molecule assignment to validate

The current candidate is TPA monoanion, net formal charge −1: the C1 group is COOH (`C1=O2`, `C1–OH`, `OH–HH`) and the C8 group is COO⁻ (`C8–O3/O4`). Regenerated Ser is neutral with OG–HG; His528 is neutral HID and Asp492 is deprotonated. Under these assignments, the reactive QM-region charge is expected to remain −2 (TPA −1 plus Asp −1), consistent with the paper's reported QM total charge, but this must be recomputed from the final explicit P atom inventory and input protonation before use.

The PDB CONECT graph is connectivity only. Confirm formal valence, aromaticity, bond orders, explicit H placement, resonance handling and fragment charge with the selected parameterization workflow. Compare both supplied O3-localized and O4-localized SDF representations; do not choose an asymmetric charge assignment without a documented reason.

The original prmtop atom-type and mapped internal-term inventories are now recorded in `mapped_product_fragments_R_atom_type_inventory.json` and `mapped_product_fragments_R_bonded_terms.json`. They support atom-by-atom comparison and candidate preservation of distal TPA-core bonded terms where the product force-field typing agrees; they do not supply the product RESP charge set or changed acid/Ser terms.

## Required output from parameterization (currently absent)

For each P atom, produce and audit: element/mass; residue/atom identity; force-field atom type; partial charge; LJ sigma/epsilon; all bonds, angles, proper/improper torsions and applicable CMAP terms; constraints; and nonbonded exception/exclusion classification. Include provenance and method for every value. In particular:

1. Use one consistent, documented parameterization route for product TPA and regenerated Ser compatible with the protein/solvent systems. If using GAFF/RESP to follow the paper's parameter family, generate product-specific values; do not relabel OpenFF/SMIRNOFF terms as GAFF.
2. Compare the complete product TPA fragment charge to −1 and the full endpoint System charge to the R System. Record the local QM region charge separately and verify whether its boundary/link-atom convention matches the paper.
3. Audit terms changed by the four endpoint reactive bonds and the persistent C1–O2 bond-order/electronic change. State-specific endpoint systems must have correct topology/exclusions before EVB force construction.
4. Keep the four endpoint Morse terms, soft-pair terms, state offset and coupling as separate EVB inputs; none is supplied by ordinary product force-field parameterization.

## Evidence sources

- `tpa_product_parameterization_input.json`, `tpa_product_O3_negative.sdf`, `tpa_product_O4_negative.sdf`
- `product_state_parameterization_plan.md`
- `reactant_local_parameter_audit.md`
- `mhetase_product_geometry_candidate_audit.json` and `mhetase_evb_reaction_spec.json` in the workspace root

No charges, GAFF atom types, bonded/LJ values, OpenMM product System, or EVB parameters were generated for this document.

## Local charge-conservation target

The current static audit confirms the R reactive group `SMT183 + HOH616` and mapped P group `TPA + regenerated SER183` each contain 28 atoms and have a total charge of −1 e using R FFLD partial charges versus P formal/candidate charge accounting. Therefore the eventual TPA+Ser product partial-charge assignment must close to −1 e. The TPA formal charge is not an atom-wise partial-charge set; do not substitute it for RESP/OPLS charges. See `p3_local_endpoint_charge_conservation_audit.md`.

The 34 Cys182–Ser183–Glu184 peptide-boundary terms now have same-source P3 FFLD term candidates (2 bonds, 8 angles, 20 propers, 4 impropers). Two proper terms use the standard-Ser Cβ type and were recovered by an exact type-signature match in the same FFLD file. They are not production-approved until the full P System, exclusions and disulfide treatment are audited. See `p3_product_ser_boundary_term_recovery_audit.md`.

A mapped P-state Ser183 candidate parameter bundle is now available at `p3_ser183_product_parameter_bundle_candidate.json/.md`, including all 11 atom records and its internal plus boundary bonded candidates from P3 FFLD. It is not production-approved and does not contain TPA or a whole P System.
