# Kemp elimination: one EVB method, Q6 and OpenMM

The goal is to teach EVB using **Listov et al., “Complete computational design of high-efficiency Kemp elimination enzymes”**, Nature (2025), [DOI:10.1038/s41586-025-09136-2](https://doi.org/10.1038/s41586-025-09136-2), and to prepare a full Q6-to-EVBOpenMM port.

**The workshop and reduced OpenMM EVB demonstration run now. Full reproduction of the paper's enzyme free-energy profiles is not validated. A native shortened Q6/QFEP reconstruction now runs and is documented below.** The live teaching model uses a reduced reactive core, with explicitly illustrative coupling/offset. It must not be presented as the paper's full enzyme calculation.

## Native Q6 hands-on and replica sampling

The actual seed101 shortened Qdyn6/Qfep6 calculation gives **9.82kcal/mol**, reactionDG−37.46; it does not reproduce the reported13.2±0.6. It uses51windows but only10.2ps production, with documented reconstructed preparation stages. The second replica gives 8.10; the two-replica mean is 8.96, sample SD 1.216, SEM 0.860 kcal/mol. This does not establish convergence. [View native output](demo_results/native_q6_short/profile.html).

Build/install Q6 using [the pinned compiler and setup instructions](docs/NATIVE_Q6_REPRODUCTION.md), then from the repository root:

```bash
python Kemp_EVB/scripts/run_q6_workshop_replicas.py --qdyn /absolute/path/Q6/src/Qdyn6 --qfep /absolute/path/Q6/src/Qfep6 --seeds 101 202 --run
```

This runs both short replicas, QFEP and the replica comparison automatically; it resumes completed stages on repetition. Each replica can require about an hour or more on CPU. Open `Kemp_EVB/runs/q6_workshop_replicas/comparison/replicas.html`. Sample SD describes the between-replica spread; **SEM=SD/√n** estimates the precision of the mean under independence assumptions. Two replicas are a teaching example, not a convergence study. Shared short-run/model bias is not captured. Full-protocol and30-replica cluster commands are in the same native instructions.

## Full enzyme: relaxation through production

This route imports the deposited Q-OPLS coefficients and both reactive states into EVBOpenMM, with a **changed, nonperiodic droplet boundary**. It is not an exact Q6 reproduction. Raw mapping production is available; a calibrated physical activation barrier is not yet established.

Install once, or activate your existing `kemp-openmm` environment:

```bash
cd /home/hp/nayanika/github/EVB_MHETase
git pull --no-rebase
cd Kemp_EVB
conda env create -f environment.yml
conda activate kemp-openmm
python -m pip install -e /home/hp/nayanika/github/EVBOpenMM
```

Run the complete short workflow with **one command**:

```bash
python scripts/full_enzyme.py --mode run --config configs/full_enzyme_short.json
```

This performs bounded, constrained descent followed by L-BFGS minimization, heating, equilibration and mapping production. The default case has **6,330 atoms, 771 waters, 22 reactive atoms and three forming/breaking Morse pairs**. The short preset uses one replica and 21 windows. It tests the complete workflow; its short sampling does not establish convergence.

Results are in `runs/full_enzyme_short/`: `topology.pdb`, `trajectory_*.dcd`, `trace_*.csv`, `energies.csv`, `replica_101_raw.json`, `relaxation.json`, `progress.json`, `latest_state.xml` and the transactional restart database `run.sqlite`. Load the PDB before the DCD. The trace records potential/kinetic energy, temperature and speed. Each invocation uses a separate trajectory/trace segment.

Pause at an approximate time budget and continue with identical settings:

```bash
python scripts/full_enzyme.py --mode run --config configs/full_enzyme_short.json --resume --max-runtime-seconds 10800
```

For a fresh timed run, omit `--resume`. The budget is checked between integration chunks and minimizer iterations; it is not a hard scheduler wall-time guarantee. Ctrl-C also preserves the last committed checkpoint. Resume requires the same configuration, inputs, force code, OpenMM and platform/hardware. Do not delete `run.sqlite`: samples and restart cursors are committed together there. A crash can leave a trajectory segment ahead of the committed checkpoint; use the energy records/step numbers to identify overlapping frames rather than blindly concatenating segments.

Inspect sampling diagnostics after a complete or paused run:

```bash
python scripts/full_enzyme.py --mode diagnose --config configs/full_enzyme_short.json
```

### View the source-parameter EVB comparison

```bash
python scripts/full_enzyme.py --mode profile --bins 18 --open
```

No dynamics rerun or coupling guess is needed. The new archive supplies `qfep.inp`: **constant H12=100.4 kcal/mol**, **native alpha=−110.0 kcal/mol**. With the current Morse energy convention correction+44.5, the total P offset is−65.5 kcal/mol. The default profile route reads these archived values and mixes energies per sampled frame before conditional-bin exponential averaging. It does not fit the enzyme barrier to13.2.

Output is under `runs/full_enzyme_short/profile_source_qfep_bins18_min20_skip0/`: HTML, SVG, CSV and a detailed summary. The offset-adjusted gap axis does not force the transition state to zero. The uploaded21-window short run gives about **9.57 kcal/mol** at18 coarse bins, **not a validated reproduction of the paper's13.2**. [See the plotted result and limitations](demo_results/source_parameter_comparison/README.md).

The default reporting resolution remains40 bins if `--bins` is omitted. It leaves unresolved bins visible and suppresses a whole-profile barrier across a disconnected curve.18 coarse bins resolve the uploaded short dataset without interpolation, but do not add sampling. The `--min-points` threshold is per window/bin. Original author settings (51 windows,51 bins,minimum1000,skip4000 records/window) are retained as provenance rather than blindly imposed on50-record windows. Actual extra skip defaults to0; use `--skip-samples` only if enough production records remain.

Explicit `--coupling/--offset` still selects the older illustrative eigenvalue-of-binned-diabatic-curves construction. That is a different calculation, not the preferred archived-parameter comparison. All prior target-fit graphs remain illustrations. [Recovered input, parameter matching and convention details](docs/ARCHIVED_QFEP_PARAMETERS.md).

### Workshop: many combinations, without more simulation

```bash
python scripts/full_enzyme.py --mode scan --open
```

This reads the existing short-run energies and opens an offline interactive viewer. It computes25 combinations (H12=60,80,100.4,120,140; Q-convention offsets−130,−120,−110,−100,−90 kcal/mol), then finds target-matching couplings where possible at each fixed offset. Defaults are18 coarse bins, minimum20/window/bin and chosen target13.2. Switch candidates using the dropdown or clickable table; the viewer starts with the archived-parameter computed profile in blue; enable the optional amber baseline when comparing candidates. Forward barrier **and reaction free energy** are reported for every candidate.

For the uploaded run, five different combinations match13.2. The saved target-matched example keeps archived alpha−110 and uses H12≈**88.721774**, giving a workshop barrier≈**13.2000** and conditional reaction ΔG≈**−47.8122 kcal/mol**. Selection prefers the offset closest to the archived offset; it is not a unique physical fit. [Saved viewer, table and comparison](demo_results/workshop_parameter_scan/README.md).

All outputs are labelled **WORKSHOP ONLY / NOT A PREDICTION**. No new dynamics, interpolated bins, artificial peak or vertical energy scaling is used. Raw records and archived parameters remain unchanged. Matching one barrier does not establish coupling/offset uniquely, reaction thermochemistry, convergence or transfer validity. A longer simulation is not required for this teaching exercise; it remains relevant to independent physical validation.

Outputs: `runs/full_enzyme_short/workshop_scan_target13.2_bins18_min20/scan.html`, `combinations.csv`, `scan.json` and `selected_example/profile.html`. Grid values can be changed with `--couplings` and `--offsets`; `--target-barrier` chooses another teaching target and `--no-refine` keeps only the grid.13.2 is the Des27.7-IN computed mean used here as an imposed workshop target, not a universal barrier. Use an appropriate explicit target for another case. Curves use a common raw-gap axis so different offsets can be compared without forcing a TS coordinate to zero.

### Grey paper reference, blue computed curve and x = 0

**Grey horizontal line/band = paper Q6 barrier13.2±0.6 kcal/mol (replicaSD), not a full paper profile. Blue = selected computed OpenMM profile. Optional amber = archived-parameter OpenMM baseline on the same saved samples.** The default blue curve uses archived parameters and gives9.57; target-matched candidates are selectable and labelled as teaching fits. ChangingH12/alpha cannot change the grey paper reference. A different teaching target is drawn separately.

The blue diamond marks the coarse binned maximum. The raw energy-gap axis explicitly marks0, but a maximum need not lie there. The optional **Centre selected profile maximum at x = 0 (display only)** subtracts the same original peak coordinate from both computed curves; it does not change energies, barriers, raw records or the physical model. An energy-gap zero is equality of diagonal energies, not a requirement for the true transition state.

### Physical calibration status

The simulation engine is **OpenMM through EVBOpenMM**. This archive resolves the missing author analysis-input values, and its Q-index-normalized reactive FEP parameters match the Des27 inputs. It does **not** supply the independent reference-calibration dataset or validate transfer from Q6 SCAAS/LRF to the changed finite droplet. More sampling and reference/boundary validation remain necessary before reporting a physical barrier. No further file is needed for the source-based comparison command above. [Evidence and status](docs/REFERENCE_CALIBRATION_STATUS.md).

### Fit an explicitly chosen barrier target (illustration only)

```bash
python scripts/full_enzyme.py --mode target-fit --target-barrier 13.2 --coupling 10 --bins 18 --open
```

This holds the chosen coupling fixed and fits only the extra product offset to the selected forward-barrier target. It does not rescale the plotted energy axis, insert a peak or interpolate missing bins. The fit refuses disconnected resolved curves at the selected resolution. A connected coarse curve is not proof of adequate finer-scale sampling.

For the uploaded short run,40 bins were fragmented;18 coarse bins were connected. At illustrative H12=10, the fitted extra offset is **−224.516 kcal/mol**, giving the imposed **13.200 kcal/mol** barrier and an unvalidated reaction free energy of **−172.923 kcal/mol**. The [saved comparison](demo_results/target_fitted_13p2/README.md) shows both before and after. This numerical match is **not independent prediction or physical/reference calibration**; one barrier cannot determine both coupling and offset, and it does not validate the reaction free energy. The13.2 target is the published Des27.7-IN computed mean, not recovered author parameter values.

### Longer production and settings

Change the following keys in `configs/full_enzyme_short.json` **before starting a new run**:

| Setting | Purpose |
| --- | --- |
| `relaxation_steps`, `relaxation_lbfgs_iterations` | Bounded descent and subsequent minimization limits; inspect actual stopping conditions in `relaxation.json`. |
| `heating_steps_per_temperature`, `equilibration_steps` | Initial heating and equilibration lengths. |
| `lambda_schedule` | Mapping windows, decreasing strictly from 1 to 0. |
| `window_equilibration_steps` | Discarded equilibration at each window. |
| `production_steps_per_window` | Collected production length per window. |
| `sample_interval`, `trajectory_interval` | State-energy sampling and DCD frequency. |
| `checkpoint_interval` | Restart frequency; use a multiple of `sample_interval`. |
| `platform`, `cpu_threads` | `CPU` by default; use `CUDA` only with a working OpenMM CUDA installation. |
| `seed` | Independent replica seed; use a separate output directory for every replica. |

The longer template uses 51 windows × 800,000 steps at 0.25 fs = **10.2 ns production**, plus equilibration. It can take substantially longer than a night, especially on CPU. Start it in a **new directory**:

```bash
python scripts/full_enzyme.py --mode run --config configs/full_enzyme_production.json --output-dir runs/full_enzyme_production
```

The stage modes `prepare`, `relax`, `equilibrate` and `production` are also available. Use `--resume` when continuing an existing run; production requires a saved equilibrated state. Production here means collecting mapping/FEP records, not a fitted adiabatic trajectory or proof of convergence. Coupling/reference calibration and uncertainty analysis remain necessary before reporting a physical barrier. [Validation details](docs/FULL_ENZYME_ADAPTATION.md).

The previous importer had an incorrect normal LJ epsilon conversion from square-root coefficients. That is corrected and directly regression-tested against the native pair potential. Earlier full-enzyme engineering results are superseded. The reduced teaching exercises below are separate.

## Ready-to-teach workshop pack

The [Kemp workshop folder](../workshop/kemp_evb/README.md) now includes a timed 30-minute talk, 30-minute participant worksheet/PDF, instructor guide, installation instructions, offline viewers and the small raw-energy sample needed for recomputation on a fresh checkout. From this project folder:

```bash
python ../workshop/kemp_evb/start_workshop.py
```

The saved-viewer route needs no numerical installation. The optional practical runner performs a real OpenMM core evaluation and reanalyses the included energies without long MD. All source-comparison and workshop target-match labels remain explicit.

## Start the workshop in OpenMM

```bash
cd /home/hp/nayanika/github/EVB_MHETase
git pull --no-rebase
cd Kemp_EVB
conda env create -f environment.yml
conda activate kemp-openmm
python -m pip install -e /home/hp/nayanika/github/EVBOpenMM
python scripts/kemp_protocol.py --mode audit
python scripts/kemp_protocol.py --mode evb-demo
```

Activate an existing environment instead of recreating it. `evb-demo` evaluates 81 geometries with **OpenMM CustomCVForce**, and checks the lower two-state eigenvalue at every point against the uploaded **EVBOpenMM** implementation. The core follows proton transfer, N–O opening and C–N shortening along an imposed geometric path. Included terms are the published three Morse terms and state-specific C–N harmonic terms. The rest of the enzyme Hamiltonian is omitted. It is an energy/force exercise, not MD or an activation-free-energy calculation.

Open `runs/Des27_7_IN/evb_teaching/teaching_evb.html` in a browser. It works offline: change H12 and the extra product-state offset to see mixing and the avoided crossing. The controls are **illustrative**, not fitted paper parameters. Recomputed browser curves are algebraic responses of the evaluated diabats, not new molecular simulations.

For another combination, use a new output directory:

```bash
python scripts/kemp_protocol.py --mode evb-demo --coupling 20 --offset -10 --output-dir runs/teaching_combination_02
```

This is sensitivity teaching, not fitting to the paper's barriers. The x-axis is imposed geometric progress; it is not physical time, a sampled free-energy coordinate or a forced transition state at zero.

## Saved results for the audience

The [recorded demo-results index](demo_results/README.md) includes the executed EVB teaching CSV/interactive viewer, native-Morse component checks, and an actual short Amber/OpenMM protein–substrate trajectory, topology PDB and energy trace. These are **our workshop exercises**, not reproduced published enzyme barriers. The [workshop](../workshop/kemp_evb/README.md) has slides, PDF, speaker notes and a 30-minute practical.

## Q6 versus OpenMM

The [comparison guide](../workshop/kemp_evb/index.html#comparison) separates shared EVB theory from differences in force fields, units, solvent/electrostatics, file formats, sampling and validation. Q6 does not inherently mean OPLS and OpenMM does not inherently mean Amber; those are model choices. The engine-independent theory is the focus of the workshop.

[Published results versus the executed demonstrations](docs/PAPER_AND_DEMO_RESULTS.md) explains which numerical comparisons are meaningful.

## What the supplied data contain

The paper's GitHub repository [denovoKemp](https://github.com/Fleishman-Lab/denovoKemp), inspected at commit `c2a74217e57f8e8f1ae620efa551b7e18bf7c6f0`, is a **Rosetta enzyme-design** workflow. Its Rosetta ligand `.params` file is not an OpenMM or Q6 force field. The EVB/MD inputs are instead deposited at [Zenodo 14563437](https://doi.org/10.5281/zenodo.14563437), supplied here as `EVB_Simulations.zip`.

This project includes only necessary nonempty starting inputs, compressed losslessly where appropriate, with [source hashes](inputs/source_manifest.json):

- Four Amber starting complexes and native ligand `SUB.lib`/`SUB.frcmod`.
- Four Q6 cases, each with `.pdb.gz`, `.top.gz` and `.fep`: `Des27_7_IN`, `Des27_7_OUT`, `Des27_WT_IN`, `Des27_WT_OUT`.
- Nonempty Q6 equilibration/production templates. **20 production and 5 equilibration files were empty in the upload**; they are listed in the manifest rather than silently invented.
- Paper facts/uncertainties in [paper_reference.json](docs/paper_reference.json), and the inspected library's [backend capability audit](docs/evbopenmm_backend_audit.json).

The `WT` filename means the baseline **Des27 design**, not a naturally evolved wild-type Kemp enzyme. For Des27.7-IN, the Q6 file has 6,330 atoms, 4,017 solute atoms and 771 waters; its reactive region has 22 atoms and charge −1 in both states. Case sizes differ. Numerical FEP/PDB identities are authoritative: some source comments say Asp100/SUB251, whereas the actual PDB identities are **Asp162/SUB257**.

## Amber works with OpenMM—but is a separate lane

| Purpose in the paper | Engine/force field | Environment |
| --- | --- | --- |
| Conventional MD | Amber24, ff19SB + GAFF2/RESP | OPC, periodic box |
| Reaction EVB | Q6, OPLS-AA + native FEP state changes | TIP3P, SCAAS sphere and local reaction field |
| Our optional compatibility exercise | OpenMM reading Amber-generated prmtop/inpcrd | Restrained vacuum classical smoke; neither paper lane is reproduced quantitatively |

Prepared Amber topology/coordinate files for Des27.7-IN are included, with provenance and hashes. Therefore the optional protein smoke runs in the minimal OpenMM environment **without AmberTools**:

```bash
python scripts/kemp_protocol.py --mode amber-smoke --run
```

AmberTools is needed only to rebuild the inputs or prepare another case. For rebuilding, create the larger environment once:

```bash
conda env create -f environment-amber.yml
conda activate kemp-amber-openmm
python scripts/kemp_protocol.py --mode amber-build
python scripts/kemp_protocol.py --mode amber-smoke --run
```

When rebuilding, AmberTools builds `runs/Des27_7_IN/amber_inputs/system.prmtop` and `system.inpcrd` from the supplied structure/OFF/frcmod. OpenMM reads them using `AmberPrmtopFile` and `AmberInpcrdFile`; no force-field substitution occurs during this import. The environment uses **AmberTools26/GAFF2 2.2.30**, so this is not an exact Amber24 reproduction. Logs retain the original close-contact and charge warnings. The vacuum complex has charge −12; that is not a neutral periodic production system. Bounded restrained minimization precedes **100 steps at 0.5 fs, 100 K**. The tested starting structure had a severe close contact; minimization reduced its very large force. A finite 0.05 ps run is a compatibility test, not proof of equilibration or parameter quality.

Edit `configs/amber_smoke.json` for the short duration, report interval and platform. Do not copy the paper's 4 fs/HMR conventional-MD timestep into reactive EVB. Outputs are DCD, matching PDB, CSV and summary under `runs/Des27_7_IN/amber_smoke/`.

## What is needed for the full paper EVB in your EVBOpenMM

1. **Import the complete Q6 topology and FEP changes**: bonded terms, all 22 reactive charges/types, state-dependent angles/torsions/impropers, geometric LJ, exclusions and 1–4 terms—not only three Morse curves.
2. **Match solvent and electrostatics.** The uploaded EVBOpenMM core matches the inspected reference revision. Its SCAAS validation document explicitly states **no LRF** and excludes exact Q6 equivalence. Implement/validate the paper's Q6 local-reaction-field treatment, or declare and independently validate a changed model; substituting PME is not exact reproduction.
3. **Obtain the fitted α/H12 and Qfep reconstruction settings/reference calibration.** These are not verified in this upload. Zero entries in FEP `[off_diagonals]` do not establish a fitted zero coupling. Published activation barriers are not H12 values or targets to fit separately for each design.
4. Recover the empty window/equilibration inputs and resolve path/restart/atom-selection placeholders. Validate the R/P states and state-energy zero conventions against native Q6.
5. Establish matched-coordinate energy/force, boundary and analysis agreement before long sampling. Then reproduce the protocol and assess replicas/convergence. The paper used **30 replicas per case**, **30 ns equilibration/replica**, and **51 × 200 ps = 10.2 ns mapping per replica**. A workshop test cannot reproduce that sampling in 30 minutes.

[Full port and validation plan](docs/OPENMM_PORT_PLAN.md). Existing water/MHETase examples remain separate and do not supply Kemp parameters. The current project does **not** provide a command falsely labelled a finished full-paper EVB reproduction.

## Components and tests

```bash
python scripts/kemp_protocol.py --mode reactive-demo
python -m unittest discover -s tests -v
```

The component replay checks the source Q6 Morse expression and forces in an actual OpenMM Context. Native Q6 Morse wells have minimum **−De**. Switching these three wells to zero-minimum form changes the P−R energy zero by −44.5 kcal/mol; if changing only this convention, an additional **+44.5 kcal/mol product-state offset** is required to preserve the same energy gap. This is bookkeeping, not a physical target or a fitted enzyme correction.

Generated working files stay in ignored `runs/`. Small, labelled recorded teaching results are included under `demo_results/` as requested.

Native Q6 reconstruction status, recovered-template provenance and execution commands are in [NATIVE_Q6_REPRODUCTION.md](docs/NATIVE_Q6_REPRODUCTION.md). A first-stage native Q6 check has executed; the published replica barrier has not been independently reproduced.
