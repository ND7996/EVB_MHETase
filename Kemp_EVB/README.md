# Kemp elimination: one EVB method, Q6 and OpenMM

The goal is to teach EVB using **Listov et al., “Complete computational design of high-efficiency Kemp elimination enzymes”**, Nature (2025), [DOI:10.1038/s41586-025-09136-2](https://doi.org/10.1038/s41586-025-09136-2), and to prepare a full Q6-to-EVBOpenMM port.

**The workshop and reduced OpenMM EVB demonstration run now. Full reproduction of the paper's enzyme free-energy profiles is not implemented or validated.** The live teaching model uses a reduced reactive core, with explicitly illustrative coupling/offset. It must not be presented as the paper's full enzyme calculation.

## Full-enzyme EVBOpenMM adaptation (new, experimental)

This is the selected route: import the deposited Q-OPLS coefficients and both reactive states into EVBOpenMM, using its supported nonperiodic electrostatics. It is a **different boundary/electrostatics model**, with separate validation; it is not an exact Q6 reproduction. The reduced teaching exercise below remains available.

After installing the environment and your EVBOpenMM checkout as shown below:

```bash
python scripts/full_enzyme.py --mode validate
python scripts/full_enzyme.py --mode trial
```

Run these from `Kemp_EVB`. The default case is `Des27_7_IN`, with **6,330 atoms, 771 waters, 22 reactive atoms and three forming/breaking Morse pairs**. Select another supplied case with `--case Des27_7_OUT` and a separate `--output-dir`.

The trial writes `runs/full_enzyme_validation/validation.json`, `replica_101_raw.json`, `trajectory.dcd`, `topology.pdb` and `energies.csv`. It uses one replica, three windows, 10 equilibration and 20 production steps per window at 0.1 fs. These are construction/dynamics checks, **not sufficient FEP sampling or a physical activation barrier**. No fitted coupling or offset is invented. Production-length settings and profile fitting are deliberately not offered for this experimental importer until Hamiltonian validation is complete.

The imported host and state-change terms use geometric LJ mixing. The changed model uses a finite droplet, nonperiodic Coulomb interactions within 9.9 nm, a flat-bottom harmonic wall on water oxygens, and frozen native outer protein atoms. It does not implement Q6 LRF or claim SCAAS equivalence. The native negative-minimum versus EVBOpenMM zero-minimum Morse convention requires a **+44.5 kcal/mol correction to P relative to R** when comparing the raw diagonal gaps; this is bookkeeping, not calibration. Raw records retain the library convention. See [validation and remaining work](docs/FULL_ENZYME_ADAPTATION.md).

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

The [comparison guide](../workshop/kemp_evb/COMPARISON.md) separates shared EVB theory from differences in force fields, units, solvent/electrostatics, file formats, sampling and validation. Q6 does not inherently mean OPLS and OpenMM does not inherently mean Amber; those are model choices. The engine-independent theory is the focus of the workshop.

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

The initial minimization attempt produced NaN coordinates during minimization. It remains an unresolved validation issue. The engineering trial therefore tests direct short integration from the supplied geometry; it does not bypass a validated relaxation stage for production.
