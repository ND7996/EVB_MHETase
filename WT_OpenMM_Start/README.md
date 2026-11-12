# Wild-type MHETase: short OpenMM run

Use this folder for a **restrained classical endpoint test** of wild-type MHETase deacylation. The uploaded Amber v2 inputs include the acyl-enzyme reactant **R** and regenerated-Ser/TPA product **P**. This is MHETase, not a PETase model, apo-enzyme simulation, or reactive EVB run.

## What is ready

Both structures and their complete classical OpenMM Systems are present in `amber_lane/inputs/`. Each has **84,679 particles**, a **9.613 nm periodic box**, explicit water and **10 Na+**, with net charge approximately zero. The full R-to-P atom map passes; mapped masses agree. Particle order differs around the reaction site, so use the map for R/P comparisons.

The force-field family is **Amber ff14SB + TIP3P + GAFF2/Psi4-RESP**. The XML Systems already contain the endpoint masses, charges, bonded terms, exclusions and Lennard-Jones terms. Running these endpoints needs no parameter generation, EVBOpenMM, Voth/RAPTOR compiler, AmberTools, Psi4 or Schrödinger installation.

The supplied starting PDBs are only partially minimized. The command below continues restrained PME minimization before short NVT dynamics. A completed smoke run demonstrates execution and finite energies; it does not establish equilibrium or parameter accuracy.

## 1. Install with Conda

From the repository root:

```bash
git pull --no-rebase
cd /home/hp/nayanika/github/EVB_MHETase/WT_OpenMM_Start
conda env create -f environment.yml
conda activate mhetase-wt-short
python -c "import openmm, numpy; print('OpenMM', openmm.__version__)"
```

If this environment already exists, activate it without recreating it. OpenMM 8.6.1 and NumPy are sufficient for the short-run commands.

## 2. Check both endpoints

```bash
python scripts/run_wt_short.py --mode audit
```

This checks XML/PDB particle counts, finite coordinates, bond-length plausibility, PME/box settings, charge neutrality, explicit solvent/ions, full atom mapping and mapped masses. Expect `classical_endpoint_inputs_passed: true`, `pairs: 84679`, `common_ions: 10`, and `evb_ready: false`. The latter is expected: this is a conventional endpoint test.

## 3. Run the short wild-type reactant test

```bash
python scripts/run_wt_short.py --mode run --state R --run
```

Default: **200 maximum PME minimizer iterations**, heavy-solute positional restraints of **1,000 kJ mol−1 nm−2**, then **2,000 steps at 0.5 fs = 1 ps**, **300 K**, Langevin friction **5 ps−1**, CPU with **2 threads**, NVT. The restraints remain active throughout. The minimizer is bounded; reaching its iteration cap does not prove convergence. This is one seeded endpoint run, not a replica convergence study.

For a GPU with a working CUDA platform:

```bash
python scripts/run_wt_short.py --mode run --state R --platform CUDA --output-dir runs/wt_short_cuda --run
```

For an initial timing check:

```bash
python scripts/run_wt_short.py --mode run --state R --steps 20 --minimize-iterations 20 --output-dir runs/wt_timing --run
```

For the product, independently:

```bash
python scripts/run_wt_short.py --mode run --state P --run
```

`--state both` runs R and P sequentially. Existing endpoint output folders are preserved; choose a new `--output-dir` when repeating a run.

## 4. Inspect the outputs

Generated files stay under ignored `runs/wt_short/R/` (or `P/`):

- `run_summary.json`: status, actual settings, platform, hashes, minimization force checks, finite-energy checks and elapsed time.
- `trace.csv`: step/time, energies, temperature and speed, written every 100 steps.
- `trajectory.dcd`, `minimized.pdb`, `final.pdb`: trajectory and coordinates for inspection.
- `checkpoint.chk`, `state.xml`, `restrained_system.xml.gz`: restart/provenance files. Checkpoints are hardware/platform dependent; the runner does not automatically resume them.

The terminal prints progress after minimization and every reporting interval. There can be a pause during PME minimization. Stop and inspect any nonfinite values, distorted geometry or growing energies; retain the summary. Temperature fluctuations in a short run are expected. No reaction or free-energy profile is produced by classical endpoint MD.

## Change duration or hardware

Edit **`amber_lane/configs/wt_short.json`**:

| Field | Default | Meaning |
| --- | --- | --- |
| `steps` | 2000 | MD duration; `steps × timestep_fs / 1000` gives ps. 20,000 steps gives 10 ps. |
| `minimize_max_iterations` | 200 | Bounded minimization budget; increase if inspecting preparation. Zero is rejected because OpenMM treats it as unlimited. |
| `report_interval` / `checkpoint_interval` | 100 | Output and checkpoint frequency, in steps. |
| `cpu_threads` | 2 | CPU worker threads. |
| `platform` | CPU | CPU, CUDA, OpenCL or auto; installed platform/driver required. |
| `restraint_k_kj_mol_nm2` | 1000 | Solute heavy-atom restraints retained in this initial test. |

Keep **0.5 fs** initially. Do not interpret a longer restrained run as unrestrained production equilibration. Use the measured `md_seconds_per_step` in your own summary to estimate runtime; hardware and minimizer costs vary.

## Exploratory EVB mapping-FEP execution test

The later `amber_lane.zip` and uploaded builder scripts supply **unfitted trial values** and revised ipso-improper endpoint Systems. A separate repaired workflow is now available for testing the EVB mapping code; it does not turn those values into a validated enzyme model.

Install EVBOpenMM into this environment once, then run from `WT_OpenMM_Start`:

```bash
python -m pip install -e /home/hp/nayanika/github/EVBOpenMM
python scripts/run_wt_evb_trial.py --mode fep --allow-provisional --run
```

This is actual dynamics under the lambda-weighted **reactive mapping force field**, not the classical endpoint runner. It uses 3 windows (1, 0.5, 0), 10 preparation plus 20 production steps each, 0.25 fs, one seed and 12 saved samples: **0.0225 ps total**. These lengths exercise code only; they cannot resolve a free-energy profile or an enzyme barrier. α and H12 are not required to collect raw mapping samples and are not fitted or applied here.

The explicit provisional choice uses C/O/H soft-pair C=90 and a=2.5 in the library's per-atom conventions, MM/QM cutoffs of 1.0 nm, and the supplied gas-phase Morse candidates. The soft-pair form also includes the state-dependent Coulomb contribution implemented by EVBOpenMM. The original scientific parameter record remains incomplete; no reviewer approval is fabricated. The test uses the existing partially minimized structures, not the newer relaxed structures mentioned in the upload's status document, which were not included.

The integration fixes the ion-label assumption, restores nonshared constrained bonds and the reactive-water angle using native Amber terms, and synchronizes PME charge scales with lambda. The corrected endpoint-comparison helper reorders coordinates with the explicit map. The tested EVBOpenMM revision is `dedf301eb9b0021a4be200327cea53f5b7f034c6`; later revisions need rechecking because the adapter uses private library attributes. `EVBOPENMM_SRC`, if set, may point to the checkout root or its `src` folder; otherwise the installed package is used.

Outputs stay under ignored **`runs/evb_trial/`**: the scaffold/metadata, finite PME checks, `raw_mapping.json`, trajectory, topology, final coordinates and checkpoints. Records are saved after each completed window; an interrupted file is marked incomplete. No barrier/PMF is generated. Edit **`amber_lane/configs/evb_trial.json`** for window spacing and trial length. More windows and longer runs do not calibrate the missing terms or establish the His528 mechanism.

For an energy/force-only check, use a separate output directory:

```bash
python scripts/run_wt_evb_trial.py --mode check --allow-provisional --output-dir runs/evb_check
```

The earlier gated `p3_mapping_fep_run.py` is not the entry point for these new trial inputs. For physical EVB results, complete the requirements below first.

## What is still missing for EVB/FEP

The classical endpoint parameters are supplied. The **scientifically calibrated reactive EVB Hamiltonian remains incomplete**; exploratory default values are available above:

1. Reviewed **C/O/H soft-pair C/a parameters** and a compatible **QM-region nonbonded cutoff**. The MM PME cutoff is 1.0 nm and is already set.
2. Reaction-path reference data to validate/refit the four **gas-phase candidate Morse terms**, the His528 proton relay, and the C1–O2 valence response. The current four-pair two-state adapter has no explicit transient His–H pair.
3. An Amber-compatible EVB scaffold checked against the intended endpoint definitions, and ion-aware mapping/count support. The older builder still gates on 84,699 atoms/water-only extensions; this v2 lane has 84,679 atoms including ions. Do not change a count constant and assume the EVB builder is validated.
4. Adequate endpoint preparation, mapping-FEP sampling, then justified fitting of **state offset α and coupling H12**. These are not needed for the classical short run and are not supplied by a structure alone.
5. Independent scientific review of fragment charge/protonation assumptions and aromatic improper treatment. The archive's improper audit does not itself resolve every parameter-quality question.

The literature barriers/reaction energies are comparison observables, not missing force-field coefficients to insert. Do not mark the incomplete EVB record ready to bypass these steps.

## Replacing structures with the lab structures

A lab starting structure will not necessarily be a drop-in PDB replacement. New atom names/order, missing hydrogens/residues, protonation, ligand connectivity, water/ion composition or box require rebuilding **both state Systems**, new consistent coordinates, and a new explicit atom map under the same force-field family. Even with the same atom inventory, verify identity/order, topology, charge, periodic box, geometry and active site before minimizing. Update `states.R`, `states.P` and `atom_map` in the config, then repeat the audit and timing test. The present count is a verified input property, not a universal enzyme size.

## Files and teaching

- [Updated proposal with public workshop links](project_docs/MHETase_project_proposal_updated_with_Kemp_EVB_Workshop.docx) and [WT setup revision](project_docs/WT_SETUP_REVISION.md).
- [Amber input inventory](amber_lane/README.md) and [upload provenance](amber_lane/provenance/input_merge.json).
- [New MHETase hands-on workshop](../workshop/mhetase_wt/README.md); the [water workshop](../workshop/evb_lab/README.md) remains available.
- [Historical extended EVB preparation](docs/EVB_PREPARATION_LEGACY.md), retained for context; use the current input paths above.
- Tests: `python -m unittest discover -s tests -v`.

Only necessary endpoint inputs, parameter provenance, code and teaching material are added to Git. Generated run results, trajectories and working XML files stay under ignored `runs/`.
