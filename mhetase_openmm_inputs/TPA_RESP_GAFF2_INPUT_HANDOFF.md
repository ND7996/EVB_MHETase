# TPA RESP and GAFF2 preparation handoff (inputs only)

Updated: 3 November 2026  
Target: the paper-derived 73,608-atom Amber/OpenMM P endpoint.  
Execution boundary: this file prepares the route; no QM, RESP fit, GAFF assignment, LEaP build, OpenMM energy, minimization, MD, FEP, or EVB calculation was run.

## Mapped ligand input

The candidate TPA fragment has 17 atoms, formal charge −1, and singlet multiplicity. Use the atom order in `tpa_product_parameterization_input.json` and the `tpa_product_O3_negative_3D.sdf` / `tpa_product_O4_negative_3D.sdf` structures. In that stable 1-based order, the atoms are:

| Index | Name | Index | Name |
|---:|---|---:|---|
| 1 | C1 | 10 | C5 |
| 2 | O2 | 11 | C6 |
| 3 | OH | 12 | H6 |
| 4 | HH | 13 | C7 |
| 5 | C2 | 14 | H7 |
| 6 | C3 | 15 | C8 |
| 7 | H3 | 16 | O3 |
| 8 | C4 | 17 | O4 |
| 9 | H4 | | |

For the deprotonated C8 carboxylate, constrain O3 and O4 to equal RESP charges: VeloxChem `RespChargesDriver.equal_charges = [[16, 17]]` (the driver interprets these as 1-based atom indices). This symmetry constraint does not apply to O2 and OH at the protonated C1 carboxylic acid. Confirm the intended monoanion microstate before fitting; require the 17 fitted partial charges to sum to −1 e within numerical tolerance and preserve the table's atom order in the charge output.

## Static structure check

The reproducible audit `audit_tpa_resp_input_geometry.py` passes. It confirms both SDF candidates have the mapped 17-atom order, C8H5O4− formula, −1 formal charge and expected connectivity; their O3/O4 bond orders are the two localized resonance alternatives. The Gaussian input geometry matches the P3 product endpoint after translation to numerical precision and the full-system P coordinate candidate within 0.0011 Å maximum displacement. See `tpa_resp_geometry_mapping_audit.json`. This is a geometry/input check only; it does not validate optimized coordinates or charges.

## Tools verified on this workstation

- VeloxChem 1.0rc4 is already importable from `C:/Users/Nayanika/miniconda3/envs/quimica-echem/python.exe`; `RespChargesDriver` imports. Its installed code provides two-stage RESP fitting, Merz–Kollman grids, and explicit equal-charge groups. Package defaults are 4 grid layers, 1.0 points/Å², restraint strengths 0.0005 and 0.001, 50 fit iterations, and 1e−6 convergence threshold. These defaults are tool settings to review against the chosen RESP protocol; they are not a completed charge fit.
- Psi4 1.11 is available in `parameterization_toolchain/.local_tools/envs/mhetase-evb-tools`. Existing Gaussian decks under `TPA_parameterization_P3_geometry` remain inputs only. They describe a candidate geometry/ESP protocol and have not been run.
- Chimera's AmberTools bundle is at `C:/Program Files/Chimera 1.19/bin/amber18`. Its `antechamber` reports version 17.3. `antechamber`, `parmchk2`, `respgen`, `sqm`, and `sleap` executables are present; `gaff2.dat` and `leaprc.gaff2` are present. `AMBERHOME` must point to that `amber18` directory. Help-only checks verified the `antechamber` CLI; `sleap` opened and closed its text prompt. No molecular input was processed.
- The Chimera bundle does not contain `tleap.exe`, `resp.exe`, or `leaprc.protein.ff19SB`. It does contain `sleap.exe`, a text-mode LEaP replacement, but compatibility with the intended product assembly has not been exercised. Do not use this Amber18 bundle to regenerate the full protein; preserve the audited deposited R System. OpenMM 8.6.1 includes an Amber19 force-field XML, but that is not evidence that a newly generated whole-system model matches the deposited R topology.

## Recommended preparation sequence

1. Confirm the monoanion microstate and use the mapped, hydrogen-complete 3D ligand input. Keep a copy of the atom-order JSON beside every output.
2. Select and document the quantum geometry/ESP method, basis, conformer, grid, charge and multiplicity. The existing Gaussian input is not a completed calculation and is not an Amber RESP result. If using VeloxChem, record the actual SCF method, basis, RESP settings, equality constraints and software version; do not substitute a different electronic-structure method silently.
3. Generate the ESP data and perform the restrained fit only when calculations are authorized. Apply the O3/O4 equality group and verify the fitted total charge and per-atom ordering.
4. Feed the charge-bearing, atom-mapped structure to AmberTools `antechamber` with GAFF2 typing; use `parmchk2` to report missing bonded terms. Review every generated atom type, bond, angle, torsion, improper, LJ term, charge, exclusion, and 1–4 convention. A `frcmod` report does not itself validate the product force field.
5. Build the full P System by preserving unchanged R terms and replacing only the mapped reaction-site terms, including TPA, consumed water atoms, regenerated Ser183, and affected boundary/CMAP terms. Do not rebuild the protein wholesale from the Chimera Amber18 library.
6. Audit charge, 73,608-particle inventory and P-PDB order, mapped masses, local bonded terms, exceptions/1–4 terms, box, and the four EVB reactive-pair bond states before using the EVB scaffold builder.

### Prepared Psi4/VeloxChem inputs (not run)

Run-ready drafts are now in `TPA_parameterization_P3_geometry/QM_RESP_NO_RUN_WORKFLOW.md`: `optimize_tpa_product_psi4.py` prepares the isolated B3LYP/6-31+G(d) geometry step, followed by `fit_tpa_product_resp_veloxchem.py` for RHF/6-31G** MK-RESP with O3/O4 equivalence. `make_tpa_resp_mol2.py` then transfers charges onto the P3-coordinate ligand MOL2 only when supplied a completed human review JSON. Static syntax checks passed. None of these scripts has been invoked; no output XYZ, ESP, charges or MOL2 have been generated. The protocol is a product-fragment extension, not the full paper's QM/MM reaction path. The Gaussian decks remain archival alternative inputs; Gaussian is not installed.


### Future GAFF2 commands (not run)

First create `TPA_RESP.mol2` from the mapped TPA graph and geometry, inserting the 17 reviewed RESP charges into the MOL2 partial-charge column in the exact atom order above. Then the bundled utilities can be called from PowerShell after setting `AMBERHOME` as shown in `use_chimera_ambertools.ps1`:

```powershell
antechamber -i TPA_RESP.mol2 -fi mol2 -o TPA_GAFF2.mol2 -fo mol2 -c rc -nc -1 -at gaff2 -s 2
parmchk2 -i TPA_GAFF2.mol2 -f mol2 -o TPA_GAFF2.frcmod -s 2
```

`-c rc` reads charges already carried by the input MOL2; it does not calculate RESP charges. Inspect the output MOL2 charge sum/order and every assigned atom type. Review the FRCMOD terms before any OpenMM conversion. These commands are templates with placeholder filenames and have not been executed.

## Remaining gates

This route makes OpenFF Recharge and a full standalone AmberTools install optional for the product small-molecule handoff; they remain alternatives, not sources of automatic approval. The TPA RESP charges, GAFF2 product terms, approved Ser183/boundary/CMAP terms, P System XML, matched reaction-path reference data, and fitted/validated EVB record are still absent. Do not build a production P System by guessing values or copying P3 OPLS terms into the paper-derived Amber System.
