# Tutorial 01 — Gas-phase SN2 EVB mapping-FEP

The **foundational** EVBOpenMM tutorial. Read it before the PME-in-solvent tutorial
(`tutorials/02_pme_solvent_sn2/`).

## What you'll learn

This walkthrough teaches the empirical valence bond (EVB) method and how EVBOpenMM implements
it, end-to-end, on the simplest reactive system: the symmetric chloride exchange (a textbook
SN2), `Cl⁻ + CH₃–Cl′ → Cl–CH₃ + Cl′⁻`, **in the gas phase**. With no solvent and no periodic
box, the bare EVB machinery is fully exposed: the two diabatic states, the 2×2 coupling
Hamiltonian and its ground-state formula, the lambda-mixed *mapping potential* the dynamics
integrate, and the calibration knobs `alpha` (reaction energy) and `H12` (barrier). You build the
EVB force scaffold **one force family at a time** (`auto_build_forces=False`), inspect the
per-state diabatic energies, run a short mapping-FEP, read the three standard EVB plots, and
re-analyze the same trajectory at many `(alpha, H12)` values to see how calibration works. All of
this carries over unchanged to the condensed phase.

## Layout

```
tutorials/01_gas_phase_sn2/
├── README.md                                   (this file)
└── gas_phase_sn2_walkthrough/
    ├── gas_phase_sn2_walkthrough.ipynb         (the executed walkthrough)
    ├── .gitignore                              (ignores outputs/)
    ├── inputs/                                  (portable, scrubbed inputs)
    │   ├── pdb/   CH3Cl_Cl-.pdb, Cl-_CH3Cl.pdb  (reactant / product bonding patterns)
    │   ├── mol/   CH3Cl.sdf, Cl-.sdf            (ligand definitions for parameterization)
    │   └── openff_cache/                        (pre-built ligand parameter cache)
    └── outputs/                                 (created on run; git-ignored)
```

## Setup

The notebook is environment-agnostic: it locates the repository by walking upward for a directory
that contains both `pyproject.toml` and a `tutorials/` folder, then puts EVBOpenMM on the import
path. You only need an environment with EVBOpenMM and its parameterization dependencies.

1. **Install EVBOpenMM and its dependencies.** From the repository root, install the package with
   its optional parameterization extras so that `openff-toolkit`, `openmmforcefields`, and `rdkit`
   are available (these are needed to parameterize the ligands). For example:

   ```
   pip install -e ".[openff]"
   ```

   (Use whatever environment manager you prefer; the notebook does not assume any particular
   environment name or install location.)

2. **Register a Jupyter kernel** for that environment so the notebook can run against it:

   ```
   python -m ipykernel install --user --name <your-kernel-name> --display-name "Python 3"
   ```

   The notebook's saved kernel name is `python3`; select your EVBOpenMM environment's kernel when
   you open it.

3. **GPU is optional.** The system is six atoms, so the CPU platform runs the whole notebook in a
   couple of minutes. The notebook automatically picks CUDA when available and falls back to CPU
   (then Reference) otherwise — no configuration needed.

## Running it

Open `gas_phase_sn2_walkthrough/gas_phase_sn2_walkthrough.ipynb` in Jupyter and run all cells, or
execute it headless from the repository root:

```
jupyter nbconvert --to notebook --execute --inplace \
  --ExecutePreprocessor.kernel_name=python3 \
  tutorials/01_gas_phase_sn2/gas_phase_sn2_walkthrough/gas_phase_sn2_walkthrough.ipynb
```

Outputs (trajectories, CSVs, the parameter cache) are written under
`gas_phase_sn2_walkthrough/outputs/`, which is git-ignored.
