# TPA parameterization input from the P3 product geometry

This folder contains an **input-only** Gaussian deck generated from the audited P3 product TPA geometry. No QM or force-field parameterization job has been run.

## Files

- `TPA_product_P3_geometry_RHF_RESP.gjf`: two linked Gaussian steps. Step 1 starts from the P3-mapped TPA monoanion geometry and requests B3LYP/6-31+G(d) optimization. Step 2 reads the optimized geometry from the checkpoint and requests an HF/6-31G(d,p) Merz-Kollman electrostatic potential (`Pop=MK`).
- `TPA_product_P3_geometry_atom_map.csv`: explicitly maps Gaussian atom order back to the stable P3 atom names and PDB serials. Gaussian input coordinates are translated rigidly to the molecular centroid; the internal geometry is unchanged.
- `input_manifest.json`: charge, multiplicity, atom order, methods, source SDF hash, and limitations.

The species is C8H5O4-, net charge -1, singlet. This is an isolated gas-phase fragment input based on the product endpoint coordinates. It is not the paper's embedded QM/MM model. The Gaussian MK ESP is not itself a RESP charge set. After a chemist reviews successful logs, perform RESP with a versioned AmberTools workflow and explicit O3/O4 equivalence restraints, then assign GAFF2 bonded/LJ terms and resolve every missing or guessed term.

## Suggested next actions after the required software is available

1. Review the product atom map, protonation, and Gaussian input; ensure the selected acid/monoanion microstate is intended.
2. Run Gaussian optimization and ESP steps only on the approved workstation. Inspect convergence, geometry, charge, multiplicity, and output file integrity.
3. Extract RESP charges with a documented AmberTools version and constrained/equivalent O3/O4 carboxylate treatment. Verify the atom order against the CSV and charge sum of -1.
4. Assign GAFF2, inspect `parmchk2` output, and validate all atom types, bonded terms, LJ and 1-4 exceptions.
5. Use this GAFF2 result only in a complete, consistent Amber-family R/P build. Do not insert GAFF2 parameters into the P3 FFLD/OPLS candidate route without an explicit, validated common force-field rebuild.
6. Build and audit the complete P OpenMM System before any EVB fit.

The 18.22 kcal/mol sMD/Jarzynski barrier and +2.6 kcal/mol QM/MM reaction free energy are EVB calibration targets, not Gaussian/RESP inputs and not force-field parameters.

## Final P3 PDB serial-map correction (3 November 2026)

The CSV atom map's original PDB serials referred to an earlier coordinate file. A static comparison against `D:\MHETase\mhetase_P3_product_endpoint_candidate.pdb` found all 17 atom coordinates identical but corrected all 17 serial references (current TPA serials 8076–8092). The corrected CSV and audit JSON are recorded here. This repairs the atom-to-source-record reference only; it does not change the Gaussian deck's centered coordinates or generate parameters.

## Mapped 28-atom product local reference (3 November 2026)

The static preparation script `prepare_p3_product_local_fragment_reference.py` now extracts the mapped product local region from the final P3 product endpoint candidate:

- `mhetase_P3_product_TPA_SER183_local_28atom_geometry_only.pdb`: coordinates only, containing 17 TPA atoms and 11 Ser183 atoms. It is not a force-field topology.
- `mhetase_P3_product_TPA_SER183_local_28atom_atom_map.csv`: one-to-one local atom, source PDB record, and R/P map.
- `mhetase_P3_product_TPA_SER183_local_28atom_manifest.json`: validates counts, inputs, proposed endpoint bond changes, and limitations.

The PDB is only the shared geometry reference. Use the two TPA SDFs for alternate localized carboxylate bond-order representations and the separate Ser candidate for internal Ser parameter evidence. The script checks the atom inventory and the SDF charge/atom counts; it does not generate product parameters, an OpenMM System or EVB inputs. Its successful output status is `28_ATOM_GEOMETRY_AND_MAP_ONLY__NO_PRODUCT_PARAMETERS`.

Run the script only to regenerate these static files:

```powershell
& 'D:\MHETase\parameterization_toolchain\.local_tools\envs\mhetase-evb-tools\python.exe' 'D:\MHETase\mhetase_openmm_inputs\TPA_parameterization_P3_geometry\prepare_p3_product_local_fragment_reference.py'
```
