# Archived extended EVB preparation guide

This is the pre-v2 guide, retained for historical preparation details. Its original 84,699-atom, non-neutral systems, micromamba setup, and readiness statements are superseded by [the current README](../README.md). It is not the short-run procedure.

# Wild-type MHETase EVB project

This guide explains the Linux setup, the supplied Amber endpoint candidate, and the checks still required before the wild-type MHETase deacylation EVB calculation can run. It distinguishes static input checks from molecular simulations.

## Current status

A separate Amber lane is now present in `amber_lane/`. It contains R and P OpenMM Systems, parameterization records and first-pass Morse candidates. The Systems deserialize, contain 84,699 particles each, and match the complete atom map. They are candidate inputs, not reviewed production Systems: both have net charge −10 e with no explicit counterions; the supplied force checks show very high starting forces; two aromatic sp² improper warnings remain in the LEaP log; and reactive soft-pair values and cutoffs are missing. The R and P PDBs differ in particle-index order around the changed Ser/TPA region, so always use the explicit atom map.

EVBOpenMM itself supports an Amber14 host and Lorentz–Berthelot Lennard-Jones mixing. The MHETase builder now has a separate Amber route and passes a syntax/import check, but it has not built an EVB scaffold because the EVB record is incomplete. Keep the Amber and OPLS-AA/FFLD lanes separate. Read `amber_lane/README.md` for the audit results and Linux commands.

## What the reaction model represents

The calculation concerns the second chemical stage of MHET hydrolysis: the Ser225–TPA acyl-enzyme plus attacking water becomes regenerated Ser225 plus TPA. The endpoint map contains four net bond changes: form C1–water O, break C1–Ser O1, break water O–H2, and form Ser O1–H2. The proposed pathway transfers H2 through His528 and changes the C1–O2 bond character in the transient tetrahedral/oxyanion region. Knott et al. found one overall deacylation barrier and no metastable tetrahedral basin on their minimum-free-energy path; the tetrahedral configuration is not itself the transition state.

The P3 adapter detects only the four net endpoint bond changes. It does not add a transient His528–H bond or a His-protonated diabatic state. The pathway test must therefore check the His relay and C1–O2 response before claiming the model reproduces the mechanism.

The selected comparison numbers are 18.22 kcal/mol for the Pedro-group steered-QM/MM/Jarzynski estimate and +2.6 ± 0.07 kcal/mol for the separate Knott QM/MM umbrella-sampling reaction free energy. They come from different protocols. They are calibration comparisons, not Morse parameters and not a value to assign directly to H12. Knott's same-study barrier, 19.8 ± 0.10 kcal/mol, should be shown as a separate comparison.

## Step 1 — Install Linux prerequisites

Use a Linux terminal. On Ubuntu or Debian, install the basic command-line tools:

```bash
sudo apt-get update
sudo apt-get install -y git curl bzip2 gzip ca-certificates
```

These are operating-system tools: Git downloads the two code repositories, curl downloads the Micromamba installer, and bzip2/CA certificates support package and secure-download handling.

Install Micromamba, the isolated Python-environment manager:

```bash
"${SHELL}" <(curl -L micro.mamba.pm/install.sh)
micromamba shell init -s bash -r "$HOME/micromamba"
source "$HOME/.bashrc"
```

The first line runs Micromamba's installer. The second connects it to Bash. The third reloads the shell settings so the `micromamba` command is available in this terminal.

## Step 2 — Download the project and EVBOpenMM separately

The project scripts import EVBOpenMM from a separate checkout. Keep the two folders side by side under one source folder:

```bash
mkdir -p "$HOME/src"
cd "$HOME/src"
git clone https://github.com/ND7996/EVB_MHETase.git
git clone https://github.com/Martin-Floor/EVBOpenMM.git
cd EVBOpenMM
git checkout dedf301eb9b0021a4be200327cea53f5b7f034c6
cd ..
```

`mkdir` creates the source folder. Each `git clone` downloads one repository. `git checkout` selects the EVBOpenMM revision tested by the project guide.

Set the paths for this terminal. If you cloned the repositories somewhere else, change these two values to their actual locations:

```bash
export PROJECT_ROOT="$HOME/src/EVB_MHETase/WT_OpenMM_Start"
export EVBOPENMM_ROOT="$HOME/src/EVBOpenMM"
export EVBOPENMM_SRC="$EVBOPENMM_ROOT/src"
export PYTHONPATH="$EVBOPENMM_SRC:$PROJECT_ROOT/scripts${PYTHONPATH:+:$PYTHONPATH}"
mkdir -p "$PROJECT_ROOT/runs/configs" "$PROJECT_ROOT/runs/systems" "$PROJECT_ROOT/runs/relax" "$PROJECT_ROOT/runs/fep" "$PROJECT_ROOT/runs/fit" "$PROJECT_ROOT/runs/logs"
```

`PROJECT_ROOT` points to the MHETase project folder. `EVBOPENMM_SRC` points to the source code inside the separate EVBOpenMM checkout. `PYTHONPATH` lets Python find both sets of scripts. `runs/` is where generated systems and large calculation outputs belong; it is excluded from Git.

## Step 3 — Install and check the OpenMM runtime

Create the project's Linux environment from the included dependency file:

```bash
micromamba create -y -f "$PROJECT_ROOT/parameterization_toolchain/linux-mhetase-openmm-evb.environment.yml"
micromamba activate mhetase-openmm-evb
```

The environment supplies Python, OpenMM, RDKit, NumPy and SciPy. EVBOpenMM itself is imported from the separate checkout using `PYTHONPATH` above.

Confirm that Python imports OpenMM and the intended EVBOpenMM checkout:

```bash
python -c 'import openmm, evbopenmm; print("OpenMM", openmm.__version__); print("EVBOpenMM", evbopenmm.__file__)'
```

The printed EVBOpenMM path should be inside `$EVBOPENMM_ROOT/src`. If it points to another installation, correct `PYTHONPATH` before continuing.

### Dependency checklist

- **Linux command line:** Git, curl, bzip2 and CA certificates, installed in Step 1. These download the project and support secure package installation.
- **Environment manager:** Micromamba creates an isolated environment so package versions do not alter the rest of the machine.
- **Required OpenMM runtime:** the included environment file installs Python 3.12, OpenMM 8.6.1, NumPy, SciPy, RDKit and pip. The separate EVBOpenMM checkout is imported from its `src` folder through `PYTHONPATH`.
- **Smoke-test-only dependency:** pytest, installed in Step 4. It is not needed for the PTase calculation itself.
- **Optional ligand-parameterization dependencies:** EVBOpenMM's `openff` extra, installed in Step 5 only if using that ligand path. It does not produce approved MHETase parameters automatically.
- **External parameter source:** Schrödinger `ffld_server` requires a separate installation and license for per-ligand OPLS-AA/M assignments. It is not installed by Micromamba.
- **Reaction-reference calculations:** the optional QM environment supplies Psi4 and small-molecule tooling, not a validated enzyme QM/MM workflow. Select and install an appropriate QM/MM engine and method with the supervisor if enzyme-embedded reference data are required.
- **Hardware:** the CPU platform is sufficient for a short code smoke test. GPU support depends on the Linux machine and its compatible OpenMM platform/driver; benchmark hardware before estimating run time.


## Step 4 — Run a software-only EVB smoke trial

This check runs EVBOpenMM’s unit-test fixture: two water molecules with unchanged endpoint connectivity. It checks that the adiabatic EVB software path executes and writes its trace. It does **not** model proton transfer or bond breaking, and it does not test MHETase coordinates, protein parameters, or a physical water free-energy profile.

Install the test runner in the environment and run the specific smoke test:

```bash
micromamba install -y -n mhetase-openmm-evb -c conda-forge pytest
cd "$EVBOPENMM_ROOT"
python -m pytest -q tests/test_adiabatic_run_smoke.py
```

The test fixture has six atoms in two unchanged water molecules in both states. A passing result means only that the test code path executes. It provides no reactive parameters and no chemical profile. Do not use its fixture or output as MHETase parameters or as a water-reaction benchmark.

## Step 5 — Choose and build the OpenMM endpoint force fields

The calculation needs R and P OpenMM Systems with the same mapped particles, solvent/ion composition, periodic box and explicit atom map. Candidate Amber Systems are now supplied; because atom-index order differs in the changed Ser/TPA region, use the map rather than assuming identical particle indices.

### Current Amber candidate route and alternative OPLS route

The supplied lane uses Amber ff14SB protein parameters, TIP3P water and GAFF2/Psi4-RESP parameters for the modified Ser–TPA reactant and TPA product. See `amber_lane/README.md` for the full file inventory, Linux decompression and static-audit command. The existing Systems are compressed in the repository and should be expanded to `runs/systems/R_system.xml` and `P_system.xml`. Their high starting forces and net −10 e charge mean they are not ready for production dynamics. The OPLS route below is an alternative; do not mix its terms with the Amber lane.

1. Install Schrödinger Maestro/`ffld_server` with an active license if it is not already available on the Linux preparation machine. Use it only for the nonstandard reactive residue or ligand fragments, not as a claim that one ligand log parameterizes the 84,699-atom protein/solvent system.
2. Prepare state-specific, atom-ordered structures for the Ser225–TPA acyl fragment in R and the TPA monoanion plus regenerated Ser225 in P. Preserve the mapped atom names and confirm formal charges and bond graphs. The existing TPA SDFs are starting structures only; they do not contain approved charges or force-field terms.
3. Build the protein, disulfides, water and ions under EVBOpenMM's same OPLS-AA/M host. Parameterize each nonstandard residue under the intended EVBOpenMM ligand pathway. That pathway keeps ligand charges on its SDF/charge-assignment input while `ffld_server` replaces OPLS ligand bonded/LJ/1–4 terms; review this charge/term combination explicitly.
4. Complete the custom Ser225 peptide-boundary bonds, five disulfides, ion parameters, exclusions/1–4 pairs and the TPA carboxylate resonance/charge representation. Confirm there are no duplicate or missing bonded terms and that R and P have matching mapped particles.
5. Adapt and review the MHETase endpoint builder and parameter-record validator to accept this native OPLS-AA/M host plus state-specific ligand assignments. Until that code path has been implemented and audited, **do not run the PTase relaxation or FEP commands**. This is the principal software preparation task after the smoke check.
6. Serialize both resulting Systems to `runs/systems/R_system.xml` and `P_system.xml`, with matching audited PDBs and a machine-readable provenance report. Check total charge, atom order, masses, topology, force counts, nonbonded method/cutoff, constraints, exclusions and energy/force behavior before marking either endpoint ready.

### Alternative OPLS/FFLD route: what its converter does and does not do

`scripts/build_p3_system_from_ffld.py` parses a **complete** FFLD assignment whose atom order, element/name identity and bond graph exactly match the input PDB. It serializes that one assignment into an OpenMM XML; it does not make parameters or build a standard OPLS-AA/M protein. Do not feed it a ligand-only `.ffld.log` or label its output as validated OPLS-AA/M. Its report explicitly says FFLD-to-OPLS-AA/M equivalence is not established. It is usable only if a complete, source-verified full-system assignment is supplied and independently audited—which is not currently present.

### Which tools generate which inputs

- **EVBOpenMM/OpenMM OPLS-AA/M XML:** protein and solvent host force-field templates. These come with the separate EVBOpenMM checkout; no Amber protein XML should be mixed into this route.
- **Schrödinger `ffld_server`:** OPLS-AA/M atom types and small-fragment bonded/LJ terms for the exact ligand/residue structure. It requires the relevant installation/license and does not parameterize the whole solvated protein.
- **RDKit:** check molecular graph, formal charge, atom order and mapped SDF structures. It does not generate OPLS parameters.
- **OpenFF Toolkit/Recharge:** can provide small-molecule parameters/charges in an OpenFF workflow. This is a different ligand parameterization lane and must be deliberately integrated and validated; it is not a silent replacement for the project’s `ffld_server` OPLS terms.
- **Psi4:** generate QM energies and electrostatic data for a defined cluster. It does not create the protein force field or, by itself, a validated enzyme QM/MM pathway.
- **AmberTools/GAFF/RESP:** used in the separate candidate Amber lane now supplied. Keep the ff14SB/TIP3P/GAFF2/RESP family consistent across both endpoints; do not graft these terms onto an OPLS-AA/M system.
- **EVB reactive terms:** mapped QM or QM/MM reaction-path data are needed to fit the four reactive Morse terms and C/O/H soft-pair terms. The included α/H12 fitter cannot create these terms.

The optional QM environment is installed separately and is for explicitly chosen small-molecule reference/charge work; it does not complete the protein Systems or reaction scan:

```bash
micromamba create -y -f "$PROJECT_ROOT/parameterization_toolchain/linux-mhetase-qm-parameterization.environment.yml"
micromamba activate mhetase-qm-parameterization
```

If you use EVBOpenMM's OpenFF small-molecule parameterization path, install that optional extra in the active OpenMM environment. It is not needed for the smoke test:

```bash
micromamba activate mhetase-openmm-evb
cd "$EVBOPENMM_ROOT"
python -m pip install '.[openff]'
cd "$PROJECT_ROOT"
```

This adds the optional OpenFF Toolkit, OpenMM force-field generators and RDKit dependencies declared by EVBOpenMM. It does not supply a validated MHETase charge model or parameterize the enzyme automatically.

## Step 6 — Generate and fit the EVB reaction terms

Create a mapped set of QM or QM/MM reference structures and energies from reactant-like through transition-region to product-like geometries. It must track C1–water O, C1–Ser O1, water O–H2, His528 NE2–H2, Ser O1–H2 and C1–O2. The work must determine whether a two-state EVB model represents the proposed His528 relay and tetrahedral/oxyanion response. If not, revise the state model before fitting.

Four gas-phase first-pass Morse triplets are now supplied in `amber_lane/p3_evb_parameter_record_AMBER_candidate.json`; their r0 and curvature follow the endpoint force-field bond/constraint values, while De comes from isolated-fragment electronic calculations. They are not method-matched enzyme reaction-path fits. Obtain mapped QM/QM-MM scans, reassess the four Morse curves, and supply reviewed C/O/H soft-pair values and cutoffs. Record methods, units, charges, spin, atom mapping, embedding, energy zero, software and uncertainty. Do not infer these values from the 18.22 kcal/mol barrier, the SMD steering constant, the water toy model or another reaction.

The calibration script fits only the state offset α and coupling H12 after raw mapping-FEP sampling exists. It requires at least two replicas with identical source hashes and a resolved profile. A numerical match to the two literature targets is not sufficient evidence that the proton relay or mechanism is correct.

## Step 7 — Relax R and P after all gates pass

Copy the tracked templates to the ignored working-config folder. This keeps run settings and outputs out of Git while making the templates available from a fresh clone:

```bash
cp "$PROJECT_ROOT/templates/p3_endpoint_relaxation_short_pilot.template.json" "$RUN_ROOT/configs/p3_endpoint_relaxation_short_pilot.json"
cp "$PROJECT_ROOT/templates/p3_mapping_fep_short_pilot.template.json" "$RUN_ROOT/configs/p3_mapping_fep_short_pilot.json"
cp "$PROJECT_ROOT/templates/p3_alpha_h12_short_pilot.template.json" "$RUN_ROOT/configs/p3_alpha_h12_short_pilot.json"
cp "$PROJECT_ROOT/templates/p3_evb_parameter_fit_record.template.json" "$RUN_ROOT/configs/p3_evb_parameter_fit_record.json"
```

Edit the copied JSON files in a text editor. Fill every `null`, point them to the audited systems and parameter record, add the approved sampling schedule and at least two different seeds, and keep `status` blocked until review is complete. The supplied short plan uses a proposed 11-window schedule, 5 ps equilibration and 50 ps production per window, two replicas, 0.5 fs steps, and 0.5 ps sampling. These are pilot settings, not validated production values or an overnight-time guarantee.

When the R and P Systems and relaxation config have passed review, the following commands minimize/equilibrate each state separately:

```bash
python "$PROJECT_ROOT/scripts/p3_endpoint_relaxation_run.py" --config "$RUN_ROOT/configs/p3_endpoint_relaxation_short_pilot.json" --state R --run
python "$PROJECT_ROOT/scripts/p3_endpoint_relaxation_run.py" --config "$RUN_ROOT/configs/p3_endpoint_relaxation_short_pilot.json" --state P --run
```

`--state` selects which endpoint to process. `--run` explicitly permits the calculation. The script refuses to run unless the config says `reviewed_ready`, both PDB and System XML exist, the particle and water counts match, and the system is periodic. Inspect each relaxation summary, geometry, energy and force audit before FEP.

## Step 8 — Run the short PTase mapping-FEP pilot

Only after endpoint relaxation and the fixed reactive EVB terms are reviewed, configure the mapping-FEP JSON to use the relaxed endpoint PDBs and System XMLs. Confirm all settings, disk space, platform and output paths. Then run:

```bash
python "$PROJECT_ROOT/scripts/p3_mapping_fep_run.py" --config "$RUN_ROOT/configs/p3_mapping_fep_short_pilot.json" --run
```

The script samples each λ window for each seed and writes raw diabatic energies, geometry diagnostics, and trajectories beneath the configured output directory. For the proposed short schedule, the total nominal sampling is 2 replicas × 11 windows × (5 + 50) ps = 1.21 ns across windows. Actual wall time depends on hardware and performance; measure a short benchmark first. The profile may still have unsampled energy-gap regions, so this is exploratory rather than a converged barrier.

Review raw-file integrity, window overlap, gap-bin counts, replica agreement and all six mapped mechanism distances. Preserve missing bins; do not interpolate them into a transition-state maximum. If the transition region or product basin is unresolved, increase or redesign sampling before fitting.

## Step 9 — Fit α and H12, then validate

After the two raw replica files pass coverage and consistency checks, fit only α and H12:

```bash
python "$PROJECT_ROOT/scripts/fit_p3_alpha_h12_from_two_targets.py" \
  --config "$RUN_ROOT/configs/p3_alpha_h12_short_pilot.json" \
  --records "$RUN_ROOT/fep_short_pilot/replica_101/mapping_fep_raw_energy_records.json" \
            "$RUN_ROOT/fep_short_pilot/replica_202/mapping_fep_raw_energy_records.json" \
  --output-dir "$RUN_ROOT/fit_short_pilot"
```

Use the actual output directory and replica seeds from your reviewed FEP config. The fitter fails if either replica lacks a connected profile with both basins and a barrier. It produces a candidate fit, not automatic scientific approval. Check sensitivity to the fixed reactive terms, independent replicas, target provenance and the mechanism path.

For this implementation, mapping FEP is the sampling stage. A distinct later “production” stage means longer/new independent FEP sampling after the pilot identifies sampling needs; there is no separate production command that can replace FEP. Longer sampling and final profile analysis belong under `runs/` and must be reported with convergence evidence.

## What can be run now

You can run the software-only smoke test in Step 4 and the static Amber audit in `amber_lane/README.md`. Neither is a reaction calculation. Do not start endpoint MD, mapping-FEP or EVB sampling yet. First neutralize both matched endpoints consistently, resolve the LEaP warnings, inspect and reduce the large starting forces by reviewed minimization, and complete the reactive soft-pair/cutoff record. The existing pilot configs remain blocked. The tracked templates in `templates/` are the files to copy for a fresh Linux checkout.

The separate six-atom water project file represents two neutral waters in R and hydroxide plus hydronium in P (water autoionization), with illustrative unvalidated parameters. Its saved profile has unresolved sampling gaps and no transition-state maximum. Do not infer a near-zero reaction free energy for this autoionization model. A symmetric H3O+ + H2O proton exchange is a different, seven-atom benchmark. Neither water input supplies PTase parameters.


Aqueous proton-transfer context: Voth (2006, https://doi.org/10.1021/ar0402098) and Guthrie (1996, https://doi.org/10.1021/ja9618614). These studies are background, not parameter sources for the toy water inputs.

The project proposal is maintained at `project_docs/MHETase_project_proposal_updated.docx`; it describes the WT deacylation question, current Amber endpoint candidates, parameter-validation gates, and three-week plan.
