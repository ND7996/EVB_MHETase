# MHETase deacylation reaction-state atom ledger

**Status:** structural/topology interpretation for input preparation only. This ledger does not assert that the P3 path snapshot is a minimum, does not assign a transition state, and does not authorize a simulation.

## Three descriptions that must stay distinct

| Description | What the files/paper establish | How to use it |
|---|---|---|
| **R endpoint** | Acyl-Ser225–TPA ester, separate attacking water, His528 HID. In the paper-derived 73,608-particle R model, C1=O2 and C1–O1 are present; water O–H1/H2 are present. | Parameterized reactant endpoint candidate; confirm exact R PDB/XML particle order and force terms. |
| **Paper/path intermediate valence structure** | Scheme 1 depicts tetrahedral chemistry during deacylation. The earlier MHETase QM/MM study (Knott et al., PNAS 2020) reports no metastable configurations along its 2D minimum-free-energy path. The P3 `intermedia_structure.pdb` has HIP486 with HE2, C1–O1 1.749 Å, C1–OH 1.874 Å, and C1–O2 1.225 Å; it is partly transformed and retains a carbonyl-like C1–O2 distance. | Interpret tetrahedral valence as a transient path region unless a distinct free-energy basin is demonstrated. Use P3 geometry as path/protonation evidence, not as a validated tetrahedral minimum or exact QM/MM snapshot. |
| **P endpoint candidate** | Product candidate has free TPA (chain Z/residue 1) and regenerated Ser225 (chain 1/residue 183), with His528 HID; mapped atom count is preserved. Product OpenMM System/parameters are missing. | Geometry and identity candidate only; must parameterize and audit before use. |

The full MHET hydrolysis has two catalytic stages: acylation and deacylation. The current project concerns the second stage only. Pedro et al.'s sMD drove water O–C1 approach and Ser225 O1–C1 separation in the same protocol. The earlier MHETase QM/MM 2D umbrella study reports one overall deacylation barrier and no metastable configuration along its MFEP. Here, “concerted/single-step deacylation” means no intervening metastable basin on the resolved path; the bond and proton motions may still be asynchronous, and the His528 relay remains part of the proposed atomic mechanism.

## Atom-by-atom endpoint correspondence

| Chemical nucleus/role | R reference (paper-derived PDB) | P reference (product candidate) | Path/intermediate evidence and status |
|---|---|---|---|
| Acyl carbon C1 | `R/1/183/C1`, serial 2597 | `P/Z/1/C1`, mapped serial 2597 | Electrophile throughout. |
| Carbonyl/oxyanion oxygen O2 | `R/1/183/O2`, serial 2598 | `P/Z/1/O2`, mapped serial 2598 | C1–O2 remains connected R→P, but electronic/bond-order and charge distribution changes along hydrolysis. A net bond-presence map alone does not describe that change. |
| Ser225 side-chain oxygen | `R/1/183/O1`, serial 2599 | `P/1/183/OG`, mapped serial 2599 | R has C1–O1 ester bond; P has Ser OG–HG hydroxyl. P3 path C1–O1 is elongated (1.749 Å), not absent. |
| Attacking water oxygen | `R/1/20616/O`, serial 68233 | `P/Z/1/OH`, mapped serial 68233 | Forms the new C1–O bond. P3 path candidate names this oxygen `OH` in SMT183; its C1–OH distance is 1.874 Å. |
| Water H1 retained on TPA | `R/1/20616/H1`, serial 68234 | `P/Z/1/HH`, mapped serial 68234 | Endpoint mapping says this H remains on the water-derived TPA hydroxyl. |
| Water H2 transferred through catalytic base | `R/1/20616/H2`, serial 68235 | `P/1/183/HG`, mapped serial 68235 | The product builder assigns water H2 to Ser HG. The structure-based map `p3_reactant_relay_product_atom_map.json.gz` maps this nucleus to P3 intermediate `HIP486:HE2`; `p3_R_I_P_reactive_geometry_audit.json` measures His NE2–H2 at 1.010 Å. This is a cross-structure identity mapping, not a shared PDB serial. The previously referenced xTB path files are absent from the current project tree and are not used as evidence. |
| His528 catalytic N | `R/1/486/NE2`, serial 7003 | `P/1/486/NE2`, mapped serial 7003 | HID at both endpoint candidates; HIP/HE2 appears in the P3 path snapshot. This transient N–H bond is absent from both endpoint topologies and is not among the four net R/P reactive pairs. |
| Asp492 catalytic support | `R/P/1/450/OD1,OD2` | Same mapped residue/atoms | Deprotonated endpoint assignment retained; audit its charge and interactions in both state systems. |

Atom-reference format above is `(state, chain, residue_id, atom_name)`. Serial numbers are identifiers in the paper-derived 73,608-atom model and must not be substituted for per-state OpenMM particle indices.

### Static proton-identity geometry cross-check

Distances below were independently measured from the fixed-column PDB coordinates in the listed structures. The P3 intermediate HE2 atom is assigned as the same nucleus as the paper-derived R water H2 based on the local path-coordinate reassignment metadata; serial numbers are structure-local and differ between files.

| Structure and proton identity | Proton–donor O distance (Å) | Proton–His NE2 distance (Å) | Proton–Ser O distance (Å) | Interpretation |
|---|---:|---:|---:|---|
| R paper-derived Amber PDB: water H2, serial 68235 | 0.958 to water O 68233 | 2.044 to His NE2 7003 | 3.475 to Ser O1 2599 | Reactant proton is on water; not yet bound to His or Ser. |
| P3 `initial_structure.pdb`: WAT616 H2 | 0.950 to WAT616 O | 2.048 to His486 NE2 | Not used for paper-residue-mapped comparison | Independent P3 reactant-like structure agrees with the water-bound assignment. |
| P3 `intermedia_structure.pdb`: His486 HE2, mapped from water H2 | Not a water O–H bond | 1.010 to His486 NE2 | 2.038 to the Ser225 O1 site | The path snapshot places the transferred nucleus on His; this is structural relay evidence, not proof of a transition state or intermediate minimum. |
| P product-coordinate candidate: water-derived H2, serial 68235, renamed Ser HG | Not a water O–H bond | 2.542 to His NE2 7003 | 0.976 to Ser OG 2599 | Terminal product assignment places H2 on regenerated Ser. The product audit says the active-site geometry was taken from the paper-derived candidate and rigidly aligned into the P3 frame; this is a static candidate, not an equilibrated endpoint. |

The R-to-P endpoint bond graph therefore correctly has water O–H2 broken and Ser OG–H2 formed, while the P3 path geometry independently supports the proposed intermediate His–H2 contact. These endpoint and snapshot measurements do not establish proton-transfer timing or a free-energy pathway. The current two-state EVB bond list still has no NE2–H2 Morse bond because that pair is absent from both endpoint topologies; any claim that the two-state surface reproduces the relay requires a path-level reference comparison.

## Bond ledger: endpoint differences versus path-only chemistry

### Net R → P differences currently mapped

| Pair | R | P | EVBOpenMM implication |
|---|---|---|---|
| C1–Ser O1/OG | bonded | broken | One endpoint reactive pair. |
| water O–H2 | bonded | broken | One endpoint reactive pair; reactive H constraints must be promoted before EVB force construction if present. |
| C1–water O | not bonded | bonded | One endpoint reactive pair. |
| Ser O1/OG–H2/HG | not bonded | bonded | One endpoint reactive pair. |

These four pairs are the correct **net connectivity** differences for the chosen endpoints. They do not establish that water H2 moves directly from water to Ser in the physical mechanism. The literature pathway assigns H2 first to His528 and then to Ser225; a one-barrier profile does not mean the proton relay is absent or that every bond changes at the same instant.

### Additional path chemistry that needs representation or validation

- The catalytic His528 NE2 accepts and later donates a proton in the proposed relay. The transferred atom is water H2 (serial 68235) by the endpoint map and product construction; `p3_reactant_relay_product_atom_map.json.gz` maps it to P3 intermediate HIP486:HE2. That transient NE2–H2 bond is not present in R or P, so EVBOpenMM's endpoint bond-difference discovery will not create a Morse pair for it automatically. The older cited xTB reference-point file is absent from the current project tree.
- The tetrahedral valence structure changes C1–O2 from carbonyl-like toward oxyanion/single-bond character while C1–Owater forms and C1–OSer remains. C1–O2 is connected in both endpoints, so it is not one of the four net forming/breaking pairs; state-specific partial charges and bonded terms must still reflect the different electronic structures.
- If method-matched QM/MM reference data show a real intermediate basin or require explicit His protonation, a third valence-state topology may be necessary. A three-diabatic representation could still have one concerted adiabatic path, but EVBOpenMM sampling/analysis support and the model definition would need to be checked. Do not silently change the two-state project target.

## How this feeds the OpenMM preparation

1. Keep the current two-endpoint R/P mapping as the baseline input hypothesis.
2. Build/audit the missing P-state OpenMM System with the atom map and endpoint chemistry above.
3. Obtain path-level reference data that includes the proton relay and tetrahedral valence region; compare the proposed two-state surface against it before claiming that the same mechanism was reproduced.
4. If two states cannot represent that reference behavior, revise the diabatic state model explicitly before fitting Morse terms, soft pairs, state shift, and coupling.
5. EVBOpenMM `set_qm_atoms` selects EVB force/nonbonded partitioning; it does not perform DFTB3 or any other QM calculation.

## Evidence sources in this project

- Platero-Rochart et al., JCIM 2023, Scheme 1 (journal page 4625; local copy `D:\MHETase\P3_MHETase\ci3c00772.pdf`).
- Knott et al., PNAS 2020, 117, 25476–25485, DOI: [10.1073/pnas.2006753117](https://doi.org/10.1073/pnas.2006753117), direct MHETase QM/MM deacylation free-energy surface.
- `D:\MHETase\P3_MHETase\initial_structure.pdb` and `intermedia_structure.pdb`.
- `D:\MHETase\P3_MHETase\EVB_setup_audit.md` for P3-to-paper residue alignment and P3 structure interpretation.
- `mhetase_evb_reaction_spec.json`, `mhetase_full_atom_mapping.json.gz`, and `mhetase_product_geometry_candidate_audit.json` for the paper-derived R/P endpoint atom mapping.
