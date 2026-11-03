# Product parameterization toolchain audit

Date: 2026-11-03

## Corrected inventory

The earlier PATH-only check missed locally bundled tools. The active `quimica-echem` Python environment contains OpenMM, RDKit, NumPy, SciPy and VeloxChem. VeloxChem provides a RESP driver, a GAFF 2.11 XML data file, and source APIs to generate residue XML/PDB files suitable for OpenMM. Chimera 1.19 bundles AmberTools 17.3 utilities including `antechamber`, `parmchk2`, `respgen`, `sqm` and `sleap`; the `antechamber -h` command was verified after setting `AMBERHOME`. Presence of these files does not establish that Chimera supplies a complete standalone LEaP/RESP workflow.

The Gaussian input is still only an input deck; no Gaussian executable was found. The original Conda launcher fails on this host and no usable WSL distribution or Docker command was detected. Micromamba and Psi4 have since been installed in a separate project-local environment; the original Conda installation remains untouched. See the installation update below.

## What this does not establish

No product RESP charges, GAFF2 term assignment, OPLS product assignment, product endpoint System, or production EVB model has been generated. VeloxChem API/data presence is not evidence of calculated or validated parameters. Existing P3 FFLD/OPLS provenance and R/P compatibility issues remain.

## Calculations not run

No QM, RESP, parameter generation, OpenMM Context/energy/minimization/MD/FEP, or EVB calculation was run. See `parameterization_toolchain_audit.json` for machine-readable inventory and limitations.

## Installation update (3 November 2026)

A project-local Micromamba installation and isolated Python 3.12 environment are now present under `D:\MHETase\parameterization_toolchain\.local_tools`. Psi4 1.11, OpenMM 8.6.1, RDKit and SciPy imports were verified, including importing the existing EVBOpenMM source. This changes tool availability only; no chemistry calculation or model parameterization was run. See `parameterization_toolchain\FREE_TOOLCHAIN_INSTALLATION_COMPLETE.md`.

