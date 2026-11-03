# R prmtop atom types mapped onto the product TPA and Ser fragments

The deposited Amber prmtop was queried for the original R atom type, mass, and partial charge for every atom in product candidate TPA (17 atoms) and SER183 (11 atoms). Identity follows the audited R/P atom map. The complete table is in `mapped_product_fragments_R_atom_type_inventory.json`.

The mapped R charges sum to −1.231683 e over the P TPA atom identities and +0.231683 e over the P SER atom identities, for a combined −1.000000 e. This agrees with the proposed P formal charges (TPA −1, neutral Ser) within 1e−6 e. It is a net-charge bookkeeping check only; it does not validate the product partial charges. This sum is stored in the JSON `charge_bookkeeping` record.

This inventory makes the R starting parameters traceable at atom level. It is not a P parameter file: TPA product protonation and bonding differ at C1/O2/OH/HH, the ester-bound Ser O1 becomes neutral Ser OG, and water H2 becomes Ser HG. Even atoms whose GAFF type names appear reusable must have their product charges and bonded environment checked; charges on an acyl-enzyme fragment cannot simply be carried over after bond cleavage and proton transfer. The R topology also assigns slightly different charges to its O3/O4 carboxylate oxygens (−0.787887 / −0.785844 e), so the product fit must explicitly document whether the product RESP treatment preserves or removes this asymmetry.

| P atom group | R parameter provenance | Product-state use |
|---|---|---|
| TPA ring and distal carboxylate atoms | R SMT183 GAFF/AMBER atom types and charges are recorded in the JSON. | Type/term reuse is a candidate only where the chemical graph and bonded environment remain equivalent; product fragment charges must be derived/validated as a whole. |
| TPA C1/O2/OH/HH | R C1/O2 and the former water O/H1 provide the mapped reactant types and charges. | Product acid valence and charges differ; parameterize the full TPA acid/monoanion fragment. |
| SER183 OG/HG | R SMT O1 and water H2 are the mapped nuclei. | Replace the acyl ester/water assignments with regenerated Ser hydroxyl parameters. |
| SER183 backbone/CB | R SMT parameterization is recorded atom-by-atom. | Use the standard-Ser source from the R System for P, not the custom acyl-SMT partial charges. |

The inventory was extracted from `wtstep2.top` through OpenMM’s `AmberPrmtopFile` parser. It does not resolve the exact original LEaP force-field revision, generate parameters, or validate energies. No full P System, QM fit, or EVB calculation was produced.
