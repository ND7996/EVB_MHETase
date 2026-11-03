# MHETase EVB: missing free tools and setup plan

Updated: 3 November 2026  
Project: `D:\MHETase`  
EVBOpenMM source: `D:\EVBOpenMM\src`

## What is ready on this computer

These free tools are already installed in isolated project-local environments:

| Use | Tool | Environment / activation |
|---|---|---|
| EVB and molecular mechanics | OpenMM 8.6.1, Python 3.12.16, SciPy 1.18.1 | `use_mhetase_evb_tools.ps1` |
| Quantum chemistry for later reference data | Psi4 1.11 | `use_mhetase_evb_tools.ps1` |
| Molecule maps and file handling | RDKit 2026.09.1 | `use_mhetase_evb_tools.ps1` |
| Structure conversion and topology inspection | Open Babel 3.2.1, ParmEd 4.3.1 | `use_mhetase_structure_tools.ps1` |
| Optional protein structure repair | PDBFixer 1.12 with OpenMM 8.6.1 | `use_mhetase_pdbfixer.ps1` |
| EVB implementation | EVBOpenMM source checkout | Exposed by the EVB activation script |
| Selected GAFF preparation utilities | Chimera-bundled AmberTools 17.3: Antechamber, ParmChk2, RESPGen, SQM, SLEaP | `use_chimera_ambertools.ps1` |
| RESP-capable chemistry package | VeloxChem 1.0rc4 `RespChargesDriver` | Existing `quimica-echem` environment |

The package environments are already prepared. Their pinned specifications and detailed history are in `mhetase-evb-tools.environment.yml`, `mhetase-structure-tools.environment.yml`, `mhetase-pdbfixer.environment.yml`, `FREE_TOOLCHAIN_INSTALLATION_COMPLETE.md`, and `parameterization_toolchain_audit.md`.

## Install and activate the tools now

Open PowerShell and run one of these commands for the task at hand:

```powershell
. 'D:\MHETase\parameterization_toolchain\use_mhetase_evb_tools.ps1'
python --version
psi4 --version
python -c "import openmm, rdkit, scipy; print(openmm.__version__, rdkit.__version__, scipy.__version__)"
```

For structure-file utilities:

```powershell
. 'D:\MHETase\parameterization_toolchain\use_mhetase_structure_tools.ps1'
obabel -V
python -c "import parmed; from openbabel import openbabel as ob; print(parmed.__version__, ob.OBReleaseVersion())"
```

For optional structure repair:

```powershell
. 'D:\MHETase\parameterization_toolchain\use_mhetase_pdbfixer.ps1'
python -c "import openmm, pdbfixer; print(openmm.__version__, pdbfixer.__file__)"
```

These are environment/import checks. PDBFixer is available if needed, but no structure repair should be applied automatically to the catalytic model because it could alter the active site or substrate state.

## Missing optional installations and exact next steps

### Full AmberTools and OpenFF Recharge on WSL

These are not installed. Native Windows attempts to install OpenFF Recharge failed while extracting the same required toolkit data file. WSL is absent, and Windows feature checks need administrator access. Prepared Linux environment files are already in this folder:

- `wsl-mhetase-openmm-evb.environment.yml`
- `wsl-mhetase-qm-parameterization.environment.yml`

An administrator must first enable WSL and Virtual Machine Platform and install Ubuntu. From an elevated PowerShell, use the Microsoft-documented `wsl --install -d Ubuntu`; restart if Windows requests it. Then finish Ubuntu's first-run setup, install Miniforge/Mamba using its official instructions, and create the environments:

```bash
mamba env create -f /mnt/d/MHETase/parameterization_toolchain/wsl-mhetase-openmm-evb.environment.yml
mamba env create -f /mnt/d/MHETase/parameterization_toolchain/wsl-mhetase-qm-parameterization.environment.yml
mamba run -n mhetase-openmm-evb python -c "import openmm, rdkit, scipy; print(openmm.__version__)"
mamba run -n mhetase-qm-parameterization python -c "import psi4, openff.recharge; print(psi4.__version__)"
```

The user/administrator must perform the Windows feature step; this process cannot enable OS features or restart the computer. WSL is an optional complete Amber/OpenFF route, not needed to use the currently installed Windows EVB environment.

### LigParGen 3.0 Windows app (optional candidate only)

The installer is not present locally. The official Yale download page requires an interactive human-verification step, so it cannot be retrieved unattended. If you choose this optional OPLS-AA/BOSS comparison route, download the Windows installer yourself from [Yale LigParGen 3.0](https://jorgensenresearch.com/ligpargen/download), save it as:

`D:\MHETase\parameterization_toolchain\installers\LigParGen Setup 3.0.0.exe`

Then run the prepared PowerShell installer:

```powershell
. 'D:\MHETase\parameterization_toolchain\install_ligpargen_user.ps1'
```

The script checks the vendor-listed SHA-256 before starting the visible per-user installer. Stop if the hash differs; re-check the current value on Yale's page first. LigParGen is optional and its OPLS-AA/BOSS output is not automatically compatible with P3 FFLD 4.1.0 or EVBOpenMM OPLS-AA/M. Installing it alone does not fill the missing production TPA/Ser product parameters.

## P3-specific limitation

There is no freely installed compatible FFLD 4.1.0 parameter generator in the current setup. EVBOpenMM reads existing FFLD assignments; it does not generate them. The available Amber/GAFF and LigParGen tools use different force-field lineages. They must not be mixed into the current P3 R System as a local patch. A complete alternative would need a deliberate, matched rebuild of both reaction endpoints and surrounding system under one declared force field.

The TPA product parameters, reviewed Ser boundary terms, production product System, and reaction-state EVB-specific terms are still missing. The paper's 18.22 kcal/mol barrier is a validation target; it does not determine the four reactive bond potentials, coupling, or other EVB parameters. No chemistry or simulation calculation is performed by this installation plan.

## Do not run during tool installation

This setup installs software and checks imports only. It does not launch QM/ESP or RESP jobs, assign product parameters, generate an OpenMM System, evaluate energies, minimize, run MD/FEP, or fit/sample EVB. Those scientific steps require prepared and reviewed inputs and remain separate from software installation.

## Related files

- `MISSING_FREE_TOOLS_INSTALLATION_PLAN.md` — prior detailed installation record and source links.
- `FREE_TOOLCHAIN_INSTALLATION_COMPLETE.md` — installed Windows environment details.
- `FREE_TOOL_INSTALLATION_STATUS.md` — concise status.
- `TPA_RESP_GAFF2_INPUT_HANDOFF.md` in `D:\MHETase\mhetase_openmm_inputs` — prepared separate GAFF2/RESP input route.
- `P3_OPENMM_BUILD_AND_RUN_GUIDE.md` — P3 OpenMM/EVB workflow and remaining model requirements.
