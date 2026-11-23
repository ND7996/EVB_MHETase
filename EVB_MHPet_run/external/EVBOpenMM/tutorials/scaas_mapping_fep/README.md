> **Legacy tutorial (non-periodic boundary).** EVBOpenMM's recommended boundary
> is now periodic **PME** — see `tutorials/02_pme_solvent_sn2/`. This SCAAS
> spherical-droplet walkthrough is kept for reference and for users who
> specifically need a non-periodic droplet.

# CH3Cl/Cl- EVB + SCAAS Tutorial

This is a first notebook for running a short EVB + SCAAS simulation. It uses
the CH3Cl/Cl- model system, writes the standard EVB output files, and finishes
with the EVB free-energy profile.

## Environment

You need a Python environment with **EVBOpenMM and its dependencies** installed
(`openmm`, `openff-toolkit`, `openmmforcefields`, `rdkit`, plus `numpy` and
`matplotlib`); from the repository root, for example `pip install -e ".[openff]"`.
Register it as a Jupyter kernel and select it when you open the notebook:

```bash
python -m ipykernel install --user --name evbopenmm --display-name "Python (EVBOpenMM)"
```

Launch Jupyter from the EVBOpenMM repository root so the notebook can locate
its local assets automatically.

## Layout

- `ch3cl_cl_evb_scaas_mapping_fep_walkthrough/`: self-contained tutorial folder

Inside that notebook folder:

- `ch3cl_cl_evb_scaas_mapping_fep_walkthrough.ipynb`: the executed tutorial
  notebook
- `inputs/`: local PDB, SDF, and cached OpenFF parameter files used by the
  notebook
- `outputs/`: runtime products written by the notebook; these are ignored by git

## Notes

- The run is intentionally short so it is easy to launch and rerun.
- The reported free energies are useful for learning the workflow, not for
  converged thermochemistry.
- The notebook keeps its cell outputs so collaborators can inspect the expected
  behavior before rerunning it locally.
