# Free tools for MHETase EVB: installation plan and prepared inputs

Updated: 3 November 2026  
Project root: `D:\MHETase`

## What is installed now

- Project-local Windows environment at `D:\MHETase\parameterization_toolchain\.local_tools\envs\mhetase-evb-tools`: Python 3.12.16, Psi4 1.11, OpenMM 8.6.1, RDKit 2026.09.1 and SciPy 1.18.1. EVBOpenMM imports from `D:\EVBOpenMM\src` through the prepared activation script.
- VeloxChem 1.0rc4 and its `RespChargesDriver` are available in the separate `quimica-echem` environment. Its GAFF 2.11 data are available there. This is a possible separate Amber/GAFF route; it does not provide P3 OPLS/FFLD parameters.
- Chimera contains some AmberTools 17.3 executables, but not a complete standalone AmberTools installation. `antechamber`, `parmchk2`, `respgen`, `sqm`, and `sleap` were found; standalone `tleap` and `resp` were not found.

Activation and current environment details are in `FREE_TOOLCHAIN_INSTALLATION_COMPLETE.md`.

## What could not be installed on native Windows

OpenFF Recharge 0.5.3 was attempted in three isolated project-local environments: two with the solver-selected `openff-toolkit-base` 0.19.0 and one pinned to 0.18.0. All three failed extracting the same required amino-acid JSON resource, and all partial roots were removed. The working OpenMM/Psi4 environment was not changed and its imports still pass. A WSL install is still the supported platform route for AmberTools/OpenFF, but it must verify this noarch package resource rather than assume a platform switch fixes it.

AmberTools 26.0 has no Windows build on conda-forge. OpenFF says native Windows is unsupported/untested and recommends WSL. Microsoft says `wsl --install` enables Windows components, installs a kernel and Ubuntu, and may require a restart. WSL/Ubuntu is not currently installed, so I did not change Windows features or trigger a restart during this preparation.

## Prepared WSL environment definitions

Two YAML files are ready beside this plan:

- `wsl-mhetase-openmm-evb.environment.yml`: OpenMM, RDKit and SciPy for EVBOpenMM on Linux/WSL.
- `wsl-mhetase-qm-parameterization.environment.yml`: Psi4, OpenFF Recharge and AmberTools for later QM/ESP/RESP and GAFF preparation.

They are intentionally separate to reduce dependency conflicts and keep the Amber/GAFF route distinct from the current P3 OPLS/FFLD lineage. Installing the packages does not validate or fit parameters.

### Installation steps when WSL can be installed

1. In an elevated PowerShell window, install WSL and Ubuntu with `wsl --install -d Ubuntu`. Restart Windows if requested, then complete Ubuntu's first-run username setup. This is the only system-level step; all scientific packages below install in the Linux user's home directory.
2. In Ubuntu, install Miniforge/Mamba in the user's home directory, following the official OpenFF instructions. A typical x86-64 setup is:

   ```bash
   curl -L -o Miniforge3.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
   bash Miniforge3.sh -b -p "$HOME/miniforge3"
   source "$HOME/miniforge3/etc/profile.d/conda.sh"
   conda install -n base -c conda-forge mamba -y
   ```

3. Create the two prepared environments from the Windows project files, visible in WSL under `/mnt/d/MHETase`:

   ```bash
   mamba env create -f /mnt/d/MHETase/parameterization_toolchain/wsl-mhetase-openmm-evb.environment.yml
   mamba env create -f /mnt/d/MHETase/parameterization_toolchain/wsl-mhetase-qm-parameterization.environment.yml
   ```

4. Verify package availability only (no molecular calculations):

   ```bash
   mamba run -n mhetase-openmm-evb python -c "import openmm, rdkit, scipy; print(openmm.__version__)"
   mamba run -n mhetase-qm-parameterization python -c "import psi4, openff.recharge; print(psi4.__version__)"
   mamba run -n mhetase-qm-parameterization antechamber -h
   ```

   If the conda solver reports a platform/version conflict, leave the current Windows environment intact and adjust only the WSL YAML pins. Do not mix Amber/GAFF parameters into the existing P3 OPLS system.

5. For EVBOpenMM in WSL, set `PYTHONPATH=/mnt/d/EVBOpenMM/src` for the session, or make a Linux-local clone of that source if file access through `/mnt/d` is slow. Keep the Windows project artifacts in `D:\MHETase` as the record of inputs and outputs.

## What is prepared already

- Existing isolated P3 product geometry, atom map, manifest and Gaussian input are in `D:\MHETase\mhetase_openmm_inputs\TPA_parameterization_P3_geometry`.
- The existing Windows OpenMM activation script is `use_mhetase_evb_tools.ps1`.
- The Chimera AmberTools activation script is `use_chimera_ambertools.ps1`.
- EVB R/P atom mapping, endpoint assembly requirements, product parameter audit, mechanism feasibility audit and step-by-step OpenMM guide are in `D:\MHETase\mhetase_openmm_inputs`.

## Still required before the chemical model is ready

1. Install WSL/Ubuntu, then create and import-check the prepared Linux environments.
2. Have a chemist approve the TPA product microstate, proton placement and mapped atom order.
3. Choose one consistent endpoint force-field family. For the current P3 path, recover the exact FFLD 4.1.0 settings/source and obtain reviewed product TPA plus Ser225 boundary terms. The free Amber/GAFF path is an alternative that requires rebuilding both R and P endpoints consistently.
4. Only after the user requests computations, prepare the relevant QM reference path, derive/validate parameters, build matched R/P OpenMM Systems, and fit/check the concerted EVB model. The paper's barrier and reaction free energy are comparison targets, not enough information to determine every EVB term.

No QM, ESP/RESP fitting, GAFF assignment, OpenMM energy/minimization, MD, FEP or EVB calculation has been run in this preparation.

## Official installation references

- [Microsoft WSL installation](https://learn.microsoft.com/en-us/windows/wsl/install) and [WSL basic commands](https://learn.microsoft.com/en-us/windows/wsl/basic-commands)
- [OpenFF installation and Windows guidance](https://docs.openforcefield.org/en/latest/install.html)
- [OpenFF Recharge installation](https://docs.openforcefield.org/projects/recharge/en/latest/getting-started/installation.html)
- [conda-forge AmberTools package and supported platforms](https://anaconda.org/conda-forge/ambertools)


## WSL install attempt on this workstation

I attempted `wsl.exe --install --distribution Ubuntu --no-launch` from an elevated process. Windows returned `The system cannot find the file specified` immediately, and no Ubuntu distribution was installed. Check Windows optional features (`Microsoft-Windows-Subsystem-Linux` and `VirtualMachinePlatform`) and Windows build/virtualization support from an administrator PowerShell session; if enabled after changes, restart Windows and retry `wsl --install -d Ubuntu --no-launch`. The Linux package YAMLs remain staged and ready once Ubuntu can start.


A read-only feature query for `Microsoft-Windows-Subsystem-Linux` and `VirtualMachinePlatform` returned “The requested operation requires elevation” for both. The Codex process does not have Windows administrator rights even when its filesystem command is escalated. Therefore the WSL feature check/install must be run by the user or an administrator in an elevated PowerShell window; this is why the Linux-only dependencies could not be installed here.

## Newly identified free local ligand tool: LigParGen 3.0 (installation pending)

The Yale Jorgensen group now offers a local LigParGen 3.0 Windows installer. The official page describes a Windows 10/11 64-bit, 170 MB per-user installer, says BOSS/Python/RDKit are included, and lists OpenMM outputs. It is free; no molecule needs to be sent to the web service when using the local application. The installer name is `LigParGen Setup 3.0.0.exe`; the official page lists SHA-256 `6f8f7afaeedaf644de802a504dc908e81e7bc430b4b22e6175de3bdea34608dd`.

I could not retrieve the installer in this session: the official download page contains a Cloudflare Turnstile human-verification widget before its download action, and the desktop UI runtime is unavailable. I did not solve or bypass the human check. Download the installer manually from [the official Yale LigParGen page](https://jorgensenresearch.com/ligpargen/download) into `D:\MHETase\parameterization_toolchain\installers\LigParGen Setup 3.0.0.exe`, then verify it in PowerShell before installation:

```powershell
Get-FileHash 'D:\MHETase\parameterization_toolchain\installers\LigParGen Setup 3.0.0.exe' -Algorithm SHA256
```

The result must match the official SHA-256 above. The page says it installs for the current user without administrator rights.

After installation, use the already prepared mapped P3 product molecule `D:\MHETase\mhetase_openmm_inputs\p3_TPA_product_O3_negative_geometry.sdf` (or the O4 resonance representation) locally. The product is a −1 ion: choose the page's `1.14*CM1A` option (the documentation says the 1.14 scaling is dropped for charged molecules), not the neutral-only LBCC option. Save the OpenMM output and confirm 17 atoms, names/order/map, total charge −1, acid/carboxylate connectivity and O3/O4 resonance treatment.

This tool's OPLS-AA/BOSS output is a **candidate source**, not proof of compatibility with P3 FFLD 4.1.0 / OPLSAA or the EVBOpenMM OPLS-AA/M protein. Compare its TPA terms and a matched reactant molecule against the actual R source; reconcile charge, atom typing, bonds/angles/torsions, impropers, geometric LJ mixing and 1–4 conventions before adopting it. If the sources cannot be reconciled, both R and P must be rebuilt and audited under one declared force-field route. This does not create the missing mechanism-matched reaction path or EVB Morse/soft-pair parameters.



## Native Windows structure-preparation tools installed (3 November 2026)

A separate project-local environment was installed at `D:\MHETase\parameterization_toolchain\.local_tools\envs\mhetase-structure-tools` with Open Babel 3.2.1 and ParmEd 4.3.1. The existing `mhetase-evb-tools` environment was left unchanged. Import/version checks passed for both packages, and `obabel -V` reports Open Babel 3.2.1.

Activate it for a PowerShell session with:

```powershell
. 'D:\MHETase\parameterization_toolchain\use_mhetase_structure_tools.ps1'
python -c "import parmed; from openbabel import openbabel as ob; print(parmed.__version__, ob.OBReleaseVersion())"
obabel -V
```

The reproducible package specification is `mhetase-structure-tools.environment.yml`. These tools help convert/inspect molecular structures and topology files; they do not assign validated P3 OPLS-AA/M product parameters or fit EVB terms.

## Still blocked: AmberTools/OpenFF on Linux

WSL/Ubuntu is still unavailable. A fresh `wsl.exe --install --distribution Ubuntu --no-launch` attempt returned `The system cannot find the file specified`; previous optional-feature checks required administrator elevation. Therefore AmberTools and OpenFF Recharge were not installed. The prepared WSL environments and setup instructions remain in the files listed above; an administrator must enable WSL/Virtual Machine Platform and restart if Windows requests it before the Linux installations can proceed.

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

