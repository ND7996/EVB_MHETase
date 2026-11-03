# MHETase EVB free-tool installation status

Updated: 3 November 2026  
Project: `D:\MHETase`

## Installed and checked

- Project-local EVB/QM environment: Micromamba-managed Python 3.12.16, Psi4 1.11, OpenMM 8.6.1, RDKit 2026.09.1 and SciPy 1.18.1. The checked-out EVBOpenMM source imports from `D:\EVBOpenMM\src`.
- Separate structure-tools environment: Open Babel 3.2.1 and ParmEd 4.3.1.
- Chimera contains selected AmberTools 17.3 utilities, including `antechamber`, `parmchk2`, `respgen`, `sqm` and `sleap`; it is not a full standalone AmberTools/LEaP/RESP installation.

Activate the project environments with `use_mhetase_evb_tools.ps1` and `use_mhetase_structure_tools.ps1` in this folder.

## Not installed

- OpenFF Recharge failed three isolated native Windows installs while extracting the same missing toolkit data file. No partial install was retained in the working environment.
- Full AmberTools and OpenFF's supported Linux route need WSL/Ubuntu. WSL is absent; Windows feature checks required administrator access, and a prior install attempt returned “The system cannot find the file specified.”
- LigParGen 3.0's official Windows installer was not downloaded. A previous session encountered a Cloudflare human-check; this session's direct vendor request failed DNS resolution, so the current gate status could not be confirmed. Use the official page and confirm the current vendor hash before running any installer.
- Optional PDBFixer 1.12 is installed and import-checked in `.local_tools/envs/mhetase-pdbfixer-clean`; activation is provided by `use_mhetase_pdbfixer.ps1`.

## Prepared next steps

See `MISSING_FREE_TOOLS_INSTALLATION_PLAN.md` for WSL steps, environment creation commands, LigParGen checks and force-field compatibility limits. No scientific calculations or parameter assignments were performed in preparing these tools.

## Completed local installation: optional structure-repair environment

Installed on 3 November 2026 from conda-forge in a separate environment at `.local_tools/envs/mhetase-pdbfixer-clean`:

- PDBFixer 1.12
- OpenMM 8.6.1
- Python 3.12.16

Import checks passed for both `pdbfixer.PDBFixer` and OpenMM. The working `mhetase-evb-tools` and `mhetase-structure-tools` environments were not modified. The pinned specification is `mhetase-pdbfixer.environment.yml`; activate it in PowerShell with:

```powershell
. 'D:\MHETase\parameterization_toolchain\use_mhetase_pdbfixer.ps1'
python -c "import openmm, pdbfixer; print(openmm.__version__, pdbfixer.__file__)"
```

PDBFixer is an optional structure-preparation utility. No structure repair was run, and it does not generate or validate reactive-state parameters.

## Remaining installation gates

- Full AmberTools and OpenFF Recharge: prepared Linux environment files are ready, but WSL/Ubuntu is absent. WSL feature installation requires Windows administrator access and may require a restart. This process does not have that access.
- LigParGen 3.0: the official Yale page describes a per-user Windows installer, but its current download action requires interactive retrieval. No installer was acquired or executed here; verify the vendor hash at download time.
- No installation action changes the scientific status: the paired product System, product force-field parameters, and EVB reaction-state terms remain incomplete.

## Current Windows parameter-preparation route (audited 3 November 2026)

A full standalone AmberTools install and OpenFF Recharge are still absent, but the current project does not have to wait on WSL just to prepare the ligand route. Chimera's bundled AmberTools 17.3 includes Antechamber, ParmChk2, RESPGen, SQM, SLEaP and GAFF2 data files; its standard `tleap`/`resp` executables and ff19SB LEaP recipe are absent. VeloxChem 1.0rc4's `RespChargesDriver` is already importable in the separate `quimica-echem` Python environment. The exact input order, charge, and O3/O4 equivalence constraint are recorded in `mhetase_openmm_inputs/TPA_RESP_GAFF2_INPUT_HANDOFF.md`. This route is prepared only: no QM/ESP, RESP, atom typing, GAFF assignment, or product System was generated.

The full standalone WSL installation remains a useful alternative for a supported, complete AmberTools/OpenFF stack; it is not a prerequisite for preparing the documented VeloxChem plus GAFF2 route. WSL still requires administrator access here. LigParGen remains optional and force-field-incompatible with direct insertion into the paper-derived Amber route.


## Current follow-up (3 November 2026)

- Rechecked the installed project environments: Python 3.12.16, OpenMM 8.6.1, RDKit 2026.09.1, SciPy 1.18.1, ParmEd 4.3.1 and PDBFixer 1.12 import successfully. The Chimera AmberTools folder contains Antechamber, ParmChk2, RESPGen, SQM and SLEaP; `tleap` and standalone `resp` are absent.
- Checked the current official LigParGen 3.0 download page. Its Windows installer metadata gives SHA-256 `6f8f7afaeedaf644de802a504dc908e81e7bc430b4b22e6175de3bdea34608dd`, but the download form requires interactive Cloudflare Turnstile verification. I did not bypass that check and no installer was downloaded or run.
- Prepared `install_ligpargen_user.ps1`. After downloading the Windows installer through the official page into `installers`, run `.\\install_ligpargen_user.ps1`; it checks the vendor hash before opening the visible per-user installer.
- Full AmberTools/OpenFF Recharge remain gated on WSL/Ubuntu and Windows administrator setup. The prepared WSL environment files and exact commands remain in this folder. No system features were changed and no restart was initiated.
- Installation is tooling-only: no QM, RESP, GAFF/OPLS parameter assignment, OpenMM calculation or EVB run was performed. LigParGen OPLS-AA output would be a separate candidate branch, not a drop-in replacement for the current P3 FFLD/OPLS lineage.
