# Free tool installation and setup for MHETase EVB

Date: 3 November 2026

## Installation completed

A separate project-local toolchain is installed under `D:\MHETase\parameterization_toolchain\.local_tools`. It does not replace or repair the existing Conda installation.

| Tool | Installed version | Purpose |
|---|---:|---|
| Micromamba | 2.10.0, official Windows x64 build | Isolated environment and package management |
| Python | 3.12.16 | Compatible runtime for the selected Psi4 build |
| Psi4 | 1.11 | Free quantum chemistry program for later reference calculations |
| OpenMM | 8.6.1 | Molecular mechanics and EVB runtime |
| RDKit | 2026.09.1 | Small-molecule structure and atom handling |
| SciPy | 1.18.1 | Analysis and fitting dependencies used by EVBOpenMM |

The source in `D:\EVBOpenMM\src` was imported successfully from this environment. Version/import checks passed. These checks did not evaluate an energy or run QM, minimization, dynamics, FEP, or EVB.

## How to activate it

Open PowerShell and dot-source the prepared setup script:

```powershell
. 'D:\MHETase\parameterization_toolchain\use_mhetase_evb_tools.ps1'
```

This activates the isolated environment for the current PowerShell session, adds the existing EVBOpenMM source to `PYTHONPATH`, and changes the working directory to `D:\MHETase`.

Basic software checks:

```powershell
python --version
psi4 --version
python -c "import openmm, rdkit, scipy; print(openmm.__version__, rdkit.__version__, scipy.__version__)"
```

The pinned package specification is `mhetase-evb-tools.environment.yml` (Python 3.12.16, Psi4 1.11, OpenMM 8.6.1, RDKit 2026.09.1, and SciPy 1.18.1). Micromamba itself is version 2.10.0. The executable and environment are excluded from Git by the local `.gitignore` in this folder; do not commit the `.local_tools` directory.

## Installation plan and rationale

1. Leave the existing `quimica-echem` environment untouched because its Conda launcher currently fails.
2. Install the small, standalone Micromamba executable inside the project toolchain folder.
3. Create a clean Python 3.12 environment from conda-forge with Psi4, OpenMM, RDKit, SciPy, and pip.
4. Expose the existing EVBOpenMM source through `PYTHONPATH`, avoiding a change to that checkout.
5. Verify only executable versions and Python imports.

## What remains missing for the scientific model

- The P3 reactant uses an FFLD/OPLS parameter lineage. Psi4 can supply later quantum-chemistry reference data, but it does not generate validated product-state OPLS/FFLD parameters by itself.
- The project still has no approved product-state TPA/Ser225 parameters or production product OpenMM System. Do not combine GAFF/Amber product terms with the P3 OPLS system as a shortcut.
- The Chimera installation contains some AmberTools 17.3 utilities, but it is not a complete standalone AmberTools/LEaP/RESP installation. Current AmberTools conda packages do not target native Windows; OpenFF documents that it does not support/test native Windows and recommends WSL. WSL is not present here.
- If a full Amber/GAFF route is selected later, install AmberTools/OpenFF in WSL and rebuild both endpoints and the surrounding model consistently. That is a separate force-field route, not a patch to the current P3 model.
- The existing Gaussian `.gjf` input is not a Psi4 input deck; it needs a separately prepared and reviewed Psi4 input before any QM job is launched.
- No QM reference path, RESP fit, product parameter assignment, OpenMM energy/minimization, FEP, or EVB run has been performed.

## Next practical steps

1. Review/approve the product microstate, atom names, proton transfer assignments, and endpoint atom mapping.
2. Prepare a Psi4 input for the chosen QM region and target method, preserving atom order and documenting how it differs from the paper's reference protocol.
3. Obtain a force-field-consistent route for the P endpoint. For P3 OPLS/FFLD, this needs a compatible and reviewed parameter source or a decision to rebuild both endpoints under one alternative force field.
4. Only after those inputs are reviewed, run QM/parameter fitting and construct matched R/P OpenMM Systems.
5. Fit and validate the concerted two-state EVB parameters against the relevant QM reference path and the paper's reported barrier and reaction free energy. The reported barrier alone does not determine all EVB parameters.

The toolchain is installed and ready for prepared inputs. The chemical model itself is still incomplete.



### ESP and RESP tool boundary

Psi4 can write electrostatic-potential values on a specified grid (`GRID_ESP`), which is useful input for charge derivation ([Psi4 property documentation](https://psicode.org/psi4manual/1.0.0/oeprop)). Psi4 alone does not perform the RESP fit. OpenFF Recharge supports RESP fitting and can generate QC ESP data through Psi4, but its documentation describes the package as under active development and says OpenFF does not support or test native Windows; it recommends WSL ([OpenFF Recharge features](https://docs.openforcefield.org/projects/recharge/en/stable/), [OpenFF Windows guidance](https://docs.openforcefield.org/en/latest/install.html)). I attempted to install OpenFF Recharge 0.5.3 into the isolated environment. The package solve completed, but installation repeatedly failed while extracting `openff-toolkit-base`: a required data file was absent from the cached package. I removed the partial OpenFF dependencies, restored Pint 0.26.2, and re-imported OpenMM/Psi4/EVBOpenMM successfully. OpenFF Recharge remains uninstalled. The existing `quimica-echem` environment imports VeloxChem 1.0rc4 and exposes `RespChargesDriver`; its GAFF 2.11 database is present. This is a potential charge/GAFF route, not a compatible P3 FFLD/OPLS product parameter source.


## Follow-up installation attempt and WSL preparation (3 November 2026)

A second OpenFF Recharge 0.5.3 install was attempted with a completely separate, fresh Micromamba root. The solver again resolved the package set, but extraction failed on the same missing `openff-toolkit-base-0.19.0` amino-acid JSON data file. The failed retry root was removed. The working `mhetase-evb-tools` environment was not touched. This confirms native Windows package extraction is not a usable route in this setup.

Prepared WSL installation materials are now in `D:\MHETase\parameterization_toolchain`:

- `FREE_TOOLCHAIN_INSTALL_AND_SETUP_PLAN.md` gives the WSL/Ubuntu and Miniforge steps, package verification commands, and project-specific boundaries.
- `wsl-mhetase-openmm-evb.environment.yml` defines a Linux OpenMM/RDKit/SciPy environment.
- `wsl-mhetase-qm-parameterization.environment.yml` defines a separate Psi4/OpenFF Recharge/AmberTools environment.

WSL/Ubuntu is still absent. Installing it enables Windows system components, downloads a Linux kernel and Ubuntu, and can require a restart, so it has not been launched as part of this preparation. Official Microsoft/OpenFF/conda-forge references and the exact commands are recorded in the plan. No QM, RESP, GAFF, OpenMM or EVB calculations were performed.

The WSL bootstrap command was also attempted from an elevated process: `wsl.exe --install --distribution Ubuntu --no-launch` returned `The system cannot find the file specified`; Ubuntu remains uninstalled. See the install plan for the required Windows feature/build check and retry command.

A third isolated attempt pinned `openff-toolkit-base` to 0.18.0 instead of 0.19.0. It failed on the same missing amino-acid JSON resource. The disposable retry root was removed; the working OpenMM/Psi4 environment remains intact. The failure is therefore not solved by this version pin. WSL remains prepared for AmberTools, but Recharge package contents need explicit verification there.

A read-only Windows optional-feature query for WSL and Virtual Machine Platform also returned “The requested operation requires elevation.” This process lacks local Windows administrator rights. The exact Windows feature check and `wsl --install -d Ubuntu --no-launch` therefore need an elevated PowerShell session outside this process.
