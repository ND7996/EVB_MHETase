# TPA product geometry and RESP input workflow

**Status:** inputs prepared; no Psi4 or VeloxChem calculation has been run.  
**Purpose:** prepare product-fragment charges for later GAFF2 assignment in the full Amber-family P endpoint. This is separate from the EVB reaction-path reference data and does not produce an OpenMM System.

## Prepared stages

1. `optimize_tpa_product_psi4.py` reads the audited 17-atom P3-mapped TPA O3-localized monoanion SDF and performs an isolated B3LYP/6-31+G(d) optimization with Psi4. The atom order is checked before optimization and is preserved in the written XYZ. This follows the geometry-method precedent recorded for the paper's substrate parameterization; it is a product-fragment extension.
2. `fit_tpa_product_resp_veloxchem.py` reads that optimized XYZ and requests RHF/6-31G** MK-RESP charges using VeloxChem. The driver uses two-stage restraints (0.0005 and 0.001), four MK shells at 1.0 points/Å², and the explicit O3/O4 equality group at 1-based indices 16 and 17. It checks 17 finite charges, total charge −1 e, and equality of O3/O4 before writing the proposed charge CSV/JSON.
3. After reviewing the charge file and fit log, copy `tpa_resp_charge_review.template.json` to `qm_resp_run/tpa_resp_charge_review.json`. Complete its reviewer, date, notes and all checks. `make_tpa_resp_mol2.py --review <completed-review.json>` then inserts the 17 values into an Open Babel MOL2 converted from the exact P3-coordinate SDF. It checks mapped order, element identity, coordinates, graph and the explicit review record before writing. Then pass that MOL2 to Chimera's GAFF2 Antechamber/ParmChk2 utilities using the commands in `TPA_RESP_GAFF2_INPUT_HANDOFF.md`. Review all types, bonded/LJ/1–4 terms and residue boundary effects before P-system assembly.

The initial O3-localized SDF is used as a single input representation. Equal O3/O4 RESP charges impose the documented carboxylate symmetry. The independent O4-localized alternative remains available for sensitivity comparison; do not average independently generated parameter sets without review.

## Run commands, when scientific calculations are authorized

PowerShell, from any directory:

```powershell
$qmPython = 'D:\MHETase\parameterization_toolchain\.local_tools\envs\mhetase-evb-tools\python.exe'
$respPython = 'C:\Users\Nayanika\miniconda3\envs\quimica-echem\python.exe'
& $qmPython 'D:\MHETase\mhetase_openmm_inputs\TPA_parameterization_P3_geometry\optimize_tpa_product_psi4.py'
& $respPython 'D:\MHETase\mhetase_openmm_inputs\TPA_parameterization_P3_geometry\fit_tpa_product_resp_veloxchem.py'
. 'D:\MHETase\parameterization_toolchain\use_mhetase_structure_tools.ps1'
Copy-Item 'D:\MHETase\mhetase_openmm_inputs\TPA_parameterization_P3_geometry\tpa_resp_charge_review.template.json' 'D:\MHETase\mhetase_openmm_inputs\TPA_parameterization_P3_geometry\qm_resp_run\tpa_resp_charge_review.json'
# Fill the review JSON after checking the actual Psi4/VeloxChem outputs, then:
& python 'D:\MHETase\mhetase_openmm_inputs\TPA_parameterization_P3_geometry\make_tpa_resp_mol2.py' --review 'D:\MHETase\mhetase_openmm_inputs\TPA_parameterization_P3_geometry\qm_resp_run\tpa_resp_charge_review.json'
```

The RESP command requires the optimized XYZ produced by the first. The MOL2 command requires the reviewed RESP JSON produced by the second and the Open Babel environment. Outputs go under `qm_resp_run`; none of these inputs has been executed as part of preparation.

## Interpretation boundary

These two jobs would produce an isolated product geometry and product-fragment RESP charges. They do **not** produce GAFF2 atom types/terms, Ser183 boundary/CMAP terms, the 73,608-particle P System, four EVB Morse curves, the 18.22 kcal/mol target fit, or validation of the His528 proton relay/C1–O2 path. The geometry/charge protocol is an adaptation of the paper's substrate-parameterization approach; it is not the paper's protein QM/MM mechanism calculation. The product microstate and method should be reviewed before running.
