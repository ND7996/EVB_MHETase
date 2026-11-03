# Missing free tools: installation plan and current readiness

Updated: 3 November 2026  
Project root: `D:\MHETase`

## Ready to use

The project already has these free tools installed in isolated project-local environments:

- Micromamba 2.10.0 with Python 3.12.16, Psi4 1.11, OpenMM 8.6.1, RDKit 2026.09.1 and SciPy 1.18.1.
- The EVBOpenMM source at `D:\EVBOpenMM\src`, imported through the prepared activation script.
- Open Babel 3.2.1 and ParmEd 4.3.1 in a separate structure-tools environment.
- Some AmberTools 17.3 utilities bundled with Chimera, but not a full standalone AmberTools installation.

Activation scripts and pinned environments are under `D:\MHETase\parameterization_toolchain`.

## Missing tools and installation routes

| Tool | Purpose | Route and current status |
|---|---|---|
| Full AmberTools | Optional complete, current Amber package set | WSL/Ubuntu conda-forge environment is prepared but not installed. For this project, the existing Chimera AmberTools 17.3 GAFF2 utilities plus VeloxChem RESP provide a Windows input-preparation route; WSL is a fallback for a complete supported stack. |
| OpenFF Recharge | Alternative RESP fitting stack | Not installed after three identical Windows package-data extraction failures. It is optional if the documented VeloxChem RESP route is selected; the WSL YAML remains a fallback. |
| LigParGen 3.0 local app | Candidate OPLS-AA/BOSS ligand parameters for comparison | Yale advertises a Windows 10/11 per-user installer. It was not downloaded. A prior session observed a Cloudflare human-check step; the latest direct request failed DNS resolution, so the current download flow could not be rechecked. Obtain from the official page and verify current vendor hash before running. |
| PDBFixer (optional) | Protein structure repair/preparation | Installed and import-checked as PDBFixer 1.12 in a separate project-local Python 3.12 / OpenMM 8.6.1 environment; see `use_mhetase_pdbfixer.ps1`. |

Amber/GAFF or LigParGen output does not automatically match P3 FFLD 4.1.0 / OPLSAA or EVBOpenMM OPLS-AA/M. Do not mix terms or charges into the current P3 model unless both endpoints and all force-field conventions are reconciled under one declared route.

## WSL and prepared Linux environments

1. In administrator PowerShell, install WSL and Ubuntu with `wsl --install -d Ubuntu`. The standard installation enables Windows components and may require a restart. Complete Ubuntu's first-run setup.
2. In Ubuntu, install Miniforge/Mamba using the official Miniforge instructions.
3. Create the separate prepared environments:

   ```bash
   mamba env create -f /mnt/d/MHETase/parameterization_toolchain/wsl-mhetase-openmm-evb.environment.yml
   mamba env create -f /mnt/d/MHETase/parameterization_toolchain/wsl-mhetase-qm-parameterization.environment.yml
   ```

4. Check package availability only:

   ```bash
   mamba run -n mhetase-openmm-evb python -c "import openmm, rdkit, scipy; print(openmm.__version__)"
   mamba run -n mhetase-qm-parameterization python -c "import psi4, openff.recharge; print(psi4.__version__)"
   mamba run -n mhetase-qm-parameterization antechamber -h
   ```

5. If OpenFF Recharge reports missing package data again, record the exact build and missing file. Leave the working Windows environment untouched; do not assume WSL fixed the package defect until the installed files are checked.

The WSL YAML files are `wsl-mhetase-openmm-evb.environment.yml` and `wsl-mhetase-qm-parameterization.environment.yml` in the parameterization toolchain folder. The current workstation's WSL install attempt returned “The system cannot find the file specified”; Windows optional-feature queries required administrator elevation.

## LigParGen route

Official page: [Yale LigParGen 3.0 download](https://jorgensenresearch.com/ligpargen/download).

If the installer is obtained through that official page, place `LigParGen Setup 3.0.0.exe` in `D:\MHETase\parameterization_toolchain\installers` and verify the hash against current vendor metadata before running. A previously recorded hash is `6f8f7afaeedaf644de802a504dc908e81e7bc430b4b22e6175de3bdea34608dd`; confirm it is still current.

Use the mapped 17-atom TPA SDF only as a candidate input. Check atom order/names, molecular graph, formal charge −1, acid/carboxylate connectivity, resonance treatment, partial charge sum, bonded/LJ terms, exclusions and 1–4 conventions. LigParGen produces OPLS-AA/BOSS parameters. They are not part of the paper-derived Amber/GAFF route and must not be inserted into it without a justified, audited rebuild of both endpoints.

## Model work still needed

Tool installation alone will not finish the EVB model. The full paper-derived R System exists, but the product P System and approved TPA RESP/GAFF2 assignment are missing; regenerated Ser boundary/CMAP terms and exact deposited prmtop provenance need review. Preserve the deposited disulfide terms in the full-system route and audit them; the separate P3/FFLD branch has its own disulfide reconciliation problem. The transient His528 proton relay and C1–O2 valence response need path-level evidence. Four reactive Morse curves, soft-pair settings and raw mapping-FEP data remain required before alpha/H12 calibration. No QM, RESP, OpenMM energy, minimization, MD, FEP or EVB calculation has been run as part of this installation preparation.

## Official references

- [Microsoft WSL installation](https://learn.microsoft.com/en-us/windows/wsl/install)
- [Conda-forge AmberTools package and supported platforms](https://anaconda.org/conda-forge/ambertools)
- [Yale LigParGen 3.0 download and installation](https://jorgensenresearch.com/ligpargen/download)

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
