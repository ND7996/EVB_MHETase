# Free tools: installation plan and current status

Updated: 3 November 2026  
Project: `D:\MHETase`  
Scope: install and prepare software only. No molecular calculations or structure repairs were run.

## Installed and verified

| Component | Installed location / version | Status and role |
|---|---|---|
| Micromamba | `parameterization_toolchain\.local_tools\micromamba.exe`, 2.10.0 | Project-local environment manager |
| Python + OpenMM + RDKit + SciPy | `...\envs\mhetase-evb-tools`; Python 3.12.16, OpenMM 8.6.1, RDKit 2026.09.1, SciPy 1.18.1 | EVBOpenMM runtime, structures and fitting utilities |
| Open Babel + ParmEd | `...\envs\mhetase-structure-tools`; Open Babel 3.2.1, ParmEd 4.3.1 | Format conversion and topology inspection |
| PDBFixer + OpenMM | `...\envs\mhetase-pdbfixer-clean`; PDBFixer 1.12, OpenMM 8.6.1 | Optional structure-preparation utility; no repair was run |
| Psi4 | `...\envs\mhetase-evb-tools`; 1.11 | Available for later QM reference calculations |
| VeloxChem RESP driver | Existing separate `quimica-echem` environment; 1.0rc4 | Available for later RESP charge fitting; not a force-field compatibility solution |
| Chimera-bundled AmberTools utilities | Existing Chimera installation; 17.3 | `antechamber`, `parmchk2`, `respgen`, `sqm`, `sleap` found; not a complete standalone AmberTools install |

The current EVB environment imports EVBOpenMM from `D:\EVBOpenMM\src`. Activation scripts and pinned environment YAML files are alongside this document. Latest checks confirmed imports and versions for the three project-local environments above.

### Activate the environments in PowerShell

```powershell
. 'D:\MHETase\parameterization_toolchain\use_mhetase_evb_tools.ps1'
# Or, for file conversion/topology inspection:
. 'D:\MHETase\parameterization_toolchain\use_mhetase_structure_tools.ps1'
# Optional structure repair tools:
. 'D:\MHETase\parameterization_toolchain\use_mhetase_pdbfixer.ps1'
```

## Missing tools and installation route

### Full AmberTools and OpenFF Recharge

These are **not installed**. AmberTools is not available here as a complete native Windows environment, and OpenFF does not support/test native Windows. Their prepared Linux environment definitions are:

- `wsl-mhetase-qm-parameterization.environment.yml` — Psi4, OpenFF Recharge and AmberTools
- `wsl-mhetase-openmm-evb.environment.yml` — Linux OpenMM/RDKit/SciPy runtime

Install route, once WSL is available:

1. From an administrator PowerShell session, check Windows build/virtualization support and enable WSL plus Virtual Machine Platform; install Ubuntu with `wsl --install -d Ubuntu`. Restart only if Windows requests it, then finish Ubuntu's first-run setup.
2. Install Miniforge/Mamba in the Linux user's home directory.
3. Create the two environments from the YAML files under `/mnt/d/MHETase/parameterization_toolchain/`.
4. Import-check the packages and run `antechamber -h`; keep the chemistry and EVB environments separate.

**Current blocker:** `wsl.exe --status` returns “The system cannot find the file specified.” Prior WSL setup/feature checks could not proceed because Windows administrator access is unavailable to this process. No Windows features were changed and no restart was initiated. The WSL install therefore remains a manual administrator step.

**Rechecked 3 November 2026:** `C:\Windows\System32\wsl.exe` is present, but `wsl.exe --status` exits with code 1 and the same “system cannot find the file specified” message; this launcher alone does not mean WSL is installed. The current conda-forge AmberTools package listing publishes Linux and macOS builds and no `win-64` build, so a supported complete AmberTools environment cannot be installed into the existing native Windows micromamba environment. See [conda-forge AmberTools package platforms](https://anaconda.org/conda-forge/ambertools) and [Microsoft's WSL installation guide](https://learn.microsoft.com/en-us/windows/wsl/install). No install was attempted because WSL setup requires Windows features and administrator access.

### LigParGen 3.0 (optional)

No installer is present. Its official Yale download requires interactive human verification, so it was not downloaded or launched. If you want this optional OPLS ligand tool, retrieve it through the official page, verify the SHA-256 against the official value recorded in `MISSING_FREE_TOOLS_INSTALLATION_PLAN_AND_SETUP.md`, then use `install_ligpargen_user.ps1`.

LigParGen is not required for the present full-system Amber route and its OPLS output is not a drop-in parameter source for the paper-derived Amber system or P3 FFLD/OPLS lineage. Keep it as a separate comparison branch unless all parameters and conventions are reconciled.

## Project-specific recommendation

The installed OpenMM/EVBOpenMM stack is sufficient for the eventual EVB runtime once matched reactant and product Systems and fitted reaction parameters exist. The chemistry utilities help prepare and inspect inputs; they do not supply the missing product-state parameters. For the currently audited full Amber system, the next software gap is full AmberTools, but it is not necessary to install optional LigParGen. The current scientifically relevant inputs still missing are reviewed product-state TPA parameters, regenerated Ser boundary/CMAP terms, a complete product System and validated EVB reaction terms. No package installation can substitute for those data.

## What was and was not done

- Installed project-local packages were left intact; current import/version checks passed.
- No new install was possible for full AmberTools/OpenFF because WSL is unavailable and admin setup is required.
- No LigParGen installer was downloaded because the official page requires interactive verification.
- No QM, ESP/RESP, atom typing, force-field assignment, OpenMM Context/energy calculation, minimization, MD, FEP or EVB calculation was run.
- Nothing here marks the chemical EVB model complete.

### LigParGen candidate for P3 TPA (3 November 2026)

The official Yale LigParGen 3.0 guide describes a local Windows desktop tool that outputs OPLS-AA organic-ligand parameters for OpenMM. Two mapped 17-atom TPA monoanion SDF inputs (O3-negative/O4-negative) and the full structural term inventory are already prepared. The tool is not installed and no parameter job was run. See `..\mhetase_openmm_inputs\TPA_parameterization_P3_geometry\LIGPARGEN_TPA_PRODUCT_PREP_ONLY.md`. Treat its result as a candidate pending direct comparison to the P3 FFLD source, especially charges, 1–4/exclusion rules and boundaries; it cannot solve disulfide or whole-system consistency alone.
