# Spherical droplet (SCAAS) version of the two-step EVB

From 22 December 2026 the production method is a spherical droplet, not the periodic box. Results made with the periodic box (PME, 96 A cubic box) stay in the repository and are labelled "periodic box, PME"; they are not mixed with droplet results.

All droplet output lives in its own folder `runs/spherical/<structure>/droplet<R>_leg<N>/` (the periodic inputs under `runs/pedro/` are only read).

## What is the droplet
* Centre: the acyl carbon C1. Radius 25 A (main), 30 A (comparison). Set with `RAD`.
* Everything of chain 1 (protein, substrate, the reacting water) is kept in the system. Only bulk water and ions are cut: those with the oxygen (ion) within the radius of C1 stay, in the periodic image nearest to C1.
* The same solvent molecules are kept in all three states of a leg, so the atom maps stay a bijection. Leg 1 (R, I) is carved from the periodic equilibrated R frame, leg 2 (I, P) from the periodic equilibrated I frame.
* No force-field rebuild: `carve_droplet.py` deletes particles and their terms from the lab-parameterised state Systems, so no parameter can change (checked: bonded and nonbonded energies equal the original for the kept atoms).
* Boundary (EVBOpenMM `enable_scaas`, Q6 style): radial wall and polarisation restraint on the waters, shell restraint (10 kcal/mol/A^2) on heavy atoms beyond 85 % of R and on the ions, stiff restraint (200 kcal/mol/A^2) holding every protein atom outside R at its starting position. The charge correction uses the charge inside the sphere.
* Electrostatics: plain Coulomb, non-periodic. MM-MM cutoff 2.0 nm; pairs that involve the reactive (QM) atoms are not cut (9.9 nm), as EVBOpenMM requires for a gap that does not depend on the cutoff.

## Files
| script | job |
|---|---|
| `carve_droplet.py` | build the droplet folder (3 state Systems, maps, topologies, `droplet.json`) |
| `droplet_common.py` | `build_droplet_leg`: scaffold + SCAAS |
| `equilibrate_droplet.py` | minimise, heat 5 x 20 ps, hold 400 ps (NVT; no barostat). Leg 1 keeps C1-Ow <= 4.0 A and Hw2-NE2 <= 2.5 A as in the periodic runs |
| `run_droplet_fep.py` | 51-window mapping-potential FEP, same protocol as the periodic runs |
| `inspect_droplet.py` | read-only: how many waters / residues a radius would cut |
| `../../cluster/run_droplet_step.sbatch`, `analyze_droplet.sbatch` | the cluster jobs |

## Known approximations (state them when reporting)
* Protein outside R is frozen and unsolvated (vacuum) but still interacts electrostatically with the inside; charged groups there are not neutralised. EVBOpenMM has `neutralize_outside_sphere` (off here) if a radius test shows an edge effect.
* alpha and H12 must be refitted on the DROPLET wild type (same Pinto targets: 19.35 / +11.36 kcal/mol for step 1, 1.86 / -21.82 for step 2) before any mutant number is read. They only enter the analysis, so no new sampling is needed to refit.
* Compare R = 25 A with R = 30 A on the wild type before trusting the absolute numbers.

## Test options (24 Dec 2026)
- Second replica of a structure (noise check): `REPLICA=2 STEP=1 VIDX=1 sbatch cluster/run_droplet_step.sbatch` (same carved droplet, new equilibration and sampling seeds). Analyse with `REPLICA=2` (outputs get a `_rep2` suffix, the replica-1 reference files are not overwritten).
- Neutralised periphery: `DROPLET_NEUTRALIZE=1 TAG=_neut` in front of the same commands (output under `runs/spherical_neut/`); every protein residue centred beyond R is made neutral in all states (EVBOpenMM `neutralize_outside_sphere`). Needs its own wild-type droplet and alpha/H12 refit (`TAG=_neut` also for `analyze_droplet.sbatch`). Sandbox check on wild type step 1: 48 residues changed, -4.0 e moved.

## Free-energy profile plots (27 Dec 2026)
`cluster/plot_droplet_profiles.sbatch` (array = variant line; set A1 H1 A2 H2 to the droplet wild-type values) writes `plots/droplet_profiles/<V>_leg<N>.csv/.json` for each finished structure;
`python scripts/droplet/plot_profiles.py combine --leg N --out plots/droplet_profiles/stepN_overlay plots/droplet_profiles/*_legN.csv` overlays them (wild type in black, a profile with a hole dashed).

## Snapshots of a droplet run (28 Dec 2026)
`python scripts/droplet/snapshot_droplet.py --droplet-dir runs/spherical/<V>/droplet25_leg<N> --leg <N> --dcd <replica>/trajectory.dcd --lambdas 1.0 0.5 0.0 --out plots/droplet_snapshots/<V>_leg<N>`
writes a PNG (6 A slice through the sphere + shell counts of waters and enzyme atoms) and a multi-model PDB for PyMOL. The DCD reader is built in (numpy only).
