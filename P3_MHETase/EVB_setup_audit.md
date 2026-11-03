# MHETase deacylation EVB setup audit

Audit date: 2026-11-02
Scope: P3 structure mapping, paper reaction definition, EVBOpenMM readiness.

## Model target

Target the overall deacylation reaction in Platero-Rochart et al. (JCIM 2023, DOI: 10.1021/acs.jcim.3c00772). The paper drove two heavy-atom coordinates together: attacking water O to the acyl carbon, and the Ser225(TPA) side-chain O away from that carbon. It reports a 39-atom, net-charge -2 QM region, DFTB3 in Amber20, and a WT barrier of 18.22 kcal/mol. This is a concerted overall-step target; the paper does not supply EVB parameters.

## Verified P3 to paper residue map

Sequence alignment to PDB 6QZ4 chain A is exact over all 561 P3 residues, with P3 residue n mapping to reference residue n+42. The aligned backbone RMSD is 0.99 A over 2,244 atoms, and 0.44-0.64 A over the key catalytic-site backbone residues.

- P3 SER89 -> paper SER131
- P3 GLY90 -> paper GLY132
- P3 SMT183 (acylated Ser225 plus TPA) -> paper SER225(TPA)
- P3 GLU184 -> paper GLU226
- P3 TRP355 -> paper TRP397
- P3 ARG369 -> paper ARG411
- P3 SER374 -> paper SER416
- P3 ASP450 -> paper ASP492
- P3 PHE453 -> paper PHE495
- P3 HID486 -> paper HIS528

## Reconstructed 39-atom region

The following P3 atoms form a 39-atom selection with partial charge -2.000 in the supplied whole-system FFLD parameter log, matching the paper's reported QM-region atom count and net charge. Verify the authors' convention for counting the three C-alpha/C-beta link hydrogens before claiming an exact reproduction of their QM boundary.

- SMT183, 19 atoms: O3, C8, O4, C5, C6, H6, C7, H7, C4, H4, C3, H3, C2, C1, O2, O1, CB, HB2, HB3.
- HID486, 11 atoms: CB, HB2, HB3, CG, ND1, HD1, CE1, HE1, NE2, CD2, HD2.
- ASP450, 6 atoms: CB, HB2, HB3, CG, OD1, OD2.
- WAT616, 3 atoms: O, H1, H2.

The reactive carbon is SMT183 C1, the carbonyl oxygen is O2, and the Ser side-chain ester oxygen is O1. In `initial_structure.pdb`, C1-O1 is 1.42 A, C1-O2 is 1.43 A, WAT616 O-C1 is 3.31 A, and WAT616 O-His486 NE2 is 2.88 A.

## What the two P3 structures contain

- `initial_structure.pdb` is the reactant-like acyl-enzyme state: SMT183 contains the Ser225-TPA covalent adduct; His486 is HID; WAT616 is a separate water.
- `intermedia_structure.pdb` is a partly transformed candidate geometry, not the released-product state: water-derived atoms are included in SMT183 as OH/HH; His486 is HIP with HE2; the Ser O1-C1 bond is elongated and the water-derived OH approaches C1. It has no separate WAT residue.
- No product-state PDB was found in P3_MHETase. The current `SMT2param.ffld11` cannot be parsed as an FFLD parameter file; its associated log contains a fatal Lewis-structure assignment message.

The proposed concerted endpoint state map is R -> P, with the net changes C1-O1 breaking, C1-Owater forming, Owater-H(transferred) breaking, and O1-H(transferred) forming. The paper describes His528 as the proton relay; the product endpoint returns His to HID. The existing intermediate geometry is useful for checking the pathway but is not being declared a stable intermediate.

## Parameter and software readiness

- `SMT_param.log` parses as 8,091 atom records, matching the 8,091 atoms in the reactant PDB; its FFLD atom-element sequence matches the PDB sequence and its total partial charge is -20.0028 (rounding around the reported -20 formal total). This is useful reactant-state provenance, but does not supply a validated product-state parameterization.
- EVBOpenMM supports explicit atom mapping and custom residue templates for covalent reactive states. It requires Morse parameters for every reactive bond, fitted to QM dissociation scans or a documented EVB source, and requires topology/exclusion audits before sampling.
- OpenMM 8.5.1 and the local EVBOpenMM checkout import in the `quimica-echem` environment (CPU and OpenCL platforms). GFN2-xTB is installed there, but it is not the paper's DFTB3 method and cannot be treated as a replacement without an explicit validation comparison.

## Next required work

1. Build a product-state PDB with the same atom inventory and explicit mapping; split Ser183 from the TPA product and retain the attacking water O and H atoms in their product locations.
2. Prepare and audit state-specific charges, bonded terms, nonbonded terms, reactive Morse terms, and exclusions for R and P. Do not use the paper's 18.22 kcal/mol barrier as the sole EVB parameter fit.
3. Establish suitable QM reference scans for the coupled bond/proton-transfer changes, then prepare and validate OpenMM state systems and consistent solvent.
4. Only after endpoint stability, topology/force audits, and parameter checks, run replicated EVB sampling and compare the resulting barrier/profile with the published result.
