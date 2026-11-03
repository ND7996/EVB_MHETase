# Product-state chemistry validation

## Result

The structural endpoint audit passes for the current reactant and candidate product coordinate files. The full atom mapping is bijective over 73,608 atoms; elements match across the map; the candidate product contains the expected 17-atom TPA and 11-atom Ser183 fragments; and the reactive water residue is absent. The mapped distal TPA core has 13 bonds in each endpoint graph with identical connectivity.

The candidate P endpoint has the intended net bond changes: C1–O1 (Ser acyl link) and water O–H2 are absent; C1–OH (water-derived oxygen attached to TPA), Ser OG–HG, and OH–HH are present. Thus PDB connectivity is consistent with the chosen endpoint graph. This check says nothing about bond order, protonation energy, or partial charges.

## Product System gate

**System status: NOT READY.** `mhetase_product_geometry_candidate_system.xml` does not exist. Consequently, no P-state partial charges, force constants, nonbonded parameters, constraints, exclusions, or total charge have been checked. The audit must be rerun after a complete P System is built; only then can it verify the product TPA charge (−1), neutral Ser183 fragment charge, full-system charge conservation, unchanged-region nonbonded parameters, and presence/absence of the state-specific reactive harmonic bonds.

## How to rerun

From the workspace root, run:

```powershell
C:\Users\Nayanika\miniconda3\envs\quimica-echem\python.exe mhetase_openmm_inputs\audit_mhetase_product_state_chemistry.py
```

Exit code 2 is the expected fail-closed result while the P System XML is absent. Exit code 0 means the structural checks passed and a present P System passed the script's limited charge/nonbonded/reactive-bond checks. Neither result validates an EVB surface or constitutes a simulation.

## Limits

This is a static topology and parameter gate only. It does not construct an OpenMM Context, minimize, run molecular dynamics, calculate a free-energy profile, fit EVB parameters, validate bond order, establish the His528 proton relay, or reproduce the tetrahedral/oxyanion electronic structure. Those require a complete product parameter set and suitable reaction-path QM/MM reference data.
