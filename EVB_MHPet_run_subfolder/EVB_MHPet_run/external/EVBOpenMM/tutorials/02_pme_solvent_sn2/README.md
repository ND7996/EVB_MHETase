# CH3Cl/Cl- EVB + PME Tutorial (primary)

A short EVB mapping-FEP walkthrough for the CH3Cl/Cl- model reaction in a
**periodic box with PME (Ewald) electrostatics** — the recommended boundary
condition for EVBOpenMM. It builds the two diabatic states, solvates a periodic
box, minimizes, runs a short mapping-FEP, and plots the EVB free-energy profile.

## Environment

You need a Python environment with **EVBOpenMM and its dependencies** installed
(`openmm`, `openff-toolkit`, `openmmforcefields`, `rdkit`, plus `numpy` and
`matplotlib`). Any environment manager works (conda/mamba, venv, ...); from the
repository root, for example:

```bash
pip install -e ".[openff]"
```

Register that environment as a Jupyter kernel and select it when you open the
notebook:

```bash
python -m ipykernel install --user --name evbopenmm --display-name "Python (EVBOpenMM)"
```

Launch Jupyter from the EVBOpenMM repository root so the notebook can locate its
local assets automatically. A GPU is optional — the notebook falls back to CPU.

## Layout

- `ch3cl_cl_evb_pme_mapping_fep_walkthrough/`: self-contained tutorial folder
  - `ch3cl_cl_evb_pme_mapping_fep_walkthrough.ipynb`: the executed notebook
  - `inputs/`: local PDB, SDF, and cached OpenFF parameter files
  - `outputs/`: runtime products (git-ignored)

## Boundary conditions: PME vs a non-periodic cutoff

The chemistry, atom map, and reactive Morse bond are independent of the
boundary; this tutorial uses PME:

| Aspect | PME (this tutorial) |
|--------|---------------------|
| Solvate | `solvate_periodic_box_states` |
| Runtime | nothing extra — PME lives in the System |
| Electrostatics | periodic Ewald, one exact PME force per state |

Two periodic rules the notebook enforces: **neutralize the box** (PME adds a
uniform background on a net-charged cell) and keep **every box edge >= 2 x
cutoff** (minimum-image).

## Notes

- The run is intentionally short and the `alpha`/`hij` are **uncalibrated demo
  values**, so the reported free energies are for learning the workflow, not
  converged thermochemistry.
- A production reactive run additionally applies
  `add_state_dependent_onethree_exclusion_patches()` (per-state 1-2/1-3/1-4
  topology), a reactive-distance restraint, and calibrated `alpha`/`hij`. See
  `tools/sn2_pme_validation/` and `tools/sn2/run_sn2_replica.py`.
