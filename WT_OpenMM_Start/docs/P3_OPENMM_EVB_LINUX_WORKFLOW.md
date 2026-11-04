# Linux workflow: build and evaluate the MHETase WT EVB model

This is the single operating guide for the project. It describes the route from the checked-in P3 structures to validated endpoint systems, an EVB model, sampling and analysis. Commands use Linux shell syntax and paths relative to this project; no Windows drive paths or Q/Qtools steps are required.

The study targets the overall water-driven deacylation event in wild-type MHETase. The R and P structures are the two endpoint states. The tetrahedral/oxyanion configuration and His528 proton relay are reaction-path features to validate; they are not assumed to be a stable third state.

## 1. Project contents and scientific scope

Set `PROJECT_ROOT` to the full path of the cloned `WT_OpenMM_Start` directory. The files used below are:

- `inputs/coordinates/`: P3 and paper-derived geometry references, maps and audits.
- `P3_outputs/solvation_candidate/`: the P3-native, shared-solvent R/P coordinate candidates and their atom map. Each structure has 84,699 particles.
- `P3_MHETase/` and `inputs/forcefield_sources/`: initial P3 structure and parameter-source material.
- `mhetase_openmm_inputs/`: reactive-region audit, candidate QM partition and disulfide-topology candidate.
- `scripts/`: OpenMM/EVBOpenMM builders, endpoint relaxer, mapping-FEP driver and fitting utility.
- `templates/`: blocked configuration templates and the EVB parameter-record template.
- `docs/` and `project_docs/`: atom ledger, mechanism and parameter handoffs, proposal and project documentation.

Use the P3-native 84,699-particle shared-solvent pair consistently. Do not mix it with the paper-derived 73,608-particle Amber system or transfer Amber/GAFF2 terms into the P3 OPLS route. The P3 residue labels include acylated Ser225 as SMT 183, His528 as HIS 486 and the attacking water as HOH 562.

The mapped endpoints encode four net reactive pairs:

1. Break SMT183 C1–O1, the acyl-enzyme ester.
2. Form SMT183 C1–HOH562 O, the TPA C–O bond.
3. Break HOH562 O–H2.
4. Form SMT183 O1–HOH562 H2, regenerating Ser O–H.

The proposed His528 relay and C1–O2 tetrahedral/oxyanion change must also be examined along the path. The current endpoint-derived two-state adapter does not add a fifth His–H reactive pair; path checks must determine whether that representation is adequate.

The primary comparison targets are an 18.22 kcal/mol activation barrier from the Pedro-group sMD/Jarzynski study and a +2.6 ± 0.07 kcal/mol reaction free energy from the Knott QM/MM umbrella study. They come from different studies and estimators. The Knott same-study barrier, 19.8 ± 0.10 kcal/mol, is a separate comparison. These are thermodynamic targets, not EVB parameter values: neither should be assigned directly as the off-diagonal coupling. The fitting workflow uses the selected barrier and reaction free energy to fit the state offset α and constant coupling H12 only after fixed reactive terms and endpoint systems are established.

## 2. Dependency checklist

The workflow has software dependencies and scientific-input dependencies. Installing the software does not create the missing force-field or reaction-reference data.

| Dependency | Required for | Where it comes from / current state |
|---|---|---|
| Linux shell, Git, curl, `tar` with bzip2 support, CA certificates | Downloading repositories and packages | Install with the operating-system package manager; Debian/Ubuntu commands follow below. |
| Micromamba (or Conda) | Creating and activating the isolated Python environment | Install separately; the project provides environment YAML files, not the package manager executable. |
| Python 3.12, OpenMM 8.6.1, NumPy, RDKit 2026.09.1, SciPy 1.18.1 | Reading structures, building OpenMM Systems, sampling and analysis | Installed from `parameterization_toolchain/linux-mhetase-openmm-evb.environment.yml`. |
| EVBOpenMM source | EVB force construction, mapping-FEP sampling and profile analysis | Separate Git checkout, pinned below; it is not bundled in this repository. |
| Compatible complete P3 OPLS/FFLD parameter assignments for R and P, including protein, substrate, Ser, disulfides, water and ions | Building the production endpoint Systems | Not included as complete, reviewed assignments. A compatible parameter-assignment program/source and any required license must be obtained separately. The provided converter parses assignments; it does not generate them. |
| Mapped reaction-path reference structures and energetics, plus reviewed reactive Morse/soft-pair parameters | Deciding whether the EVB model represents the pathway and calibrating it | Must be assembled/reviewed from method-matched reference calculations; the literature barrier and reaction free energy alone are insufficient. No runnable enzyme QM/MM reference-generation toolchain or complete path dataset is included. If new path calculations are needed, select and install an appropriate QM/MM engine and embedding workflow separately. |
| CUDA-capable GPU and compatible driver (optional) | Faster OpenMM sampling | Not required for setup or CPU runs. Use only if the selected OpenMM build exposes a compatible accelerator platform. |
| Adequate CPU time and disk space | Relaxation, multiple FEP windows, replicas, trajectories and raw energy records | Requirements depend on the reviewed sampling length and trajectory interval. Run a short reviewed pilot and check output growth before scaling up; no universal resource minimum has been established for this project. |
| Psi4, OpenFF Recharge, AmberTools, RDKit, SciPy (optional separate environment) | Approved small-molecule QM/charge-preparation tasks | Installed from `parameterization_toolchain/linux-mhetase-qm-parameterization.environment.yml`; these do not generate the missing P3 OPLS/FFLD assignments or reproduce the enzyme QM/MM path. |
| PDBFixer 1.12, Open Babel 3.2.1 and ParmEd 4.3.1 (optional) | Separate structure repair or file-conversion tasks | Use `mhetase-pdbfixer.environment.yml` or `mhetase-structure-tools.environment.yml`; these tools are not imported by the core workflow scripts. |

The broader `mhetase-evb-tools.environment.yml` is an optional combined environment (Python, Psi4, OpenMM, RDKit, SciPy and Pint). The workflow's recommended setup is the smaller Linux OpenMM environment plus the optional QM or structure environments only when needed; do not install every environment by default.

The repository also supplies the structural inputs needed to begin review: the P3 shared-solvent R/P coordinate candidates, R-to-P atom map, initial P3 structure, FFLD evidence, candidate QM partition, scripts, and templates. The R/P coordinates are not force-field Systems.

## 3. Install and set up a Linux working environment

### Install basic system tools

You need Git, curl, a bzip2-capable tar utility and a Bash shell. On Debian or Ubuntu:

```bash
sudo apt-get update
sudo apt-get install -y git curl bzip2 ca-certificates
```

On Fedora, Arch or another distribution, install the equivalent packages with that distribution's package manager. A glibc-based Linux distribution is required by the standard micromamba binary.

### Install Micromamba

Install Micromamba using the official installer, then initialize it for Bash and open a new terminal (or source the updated shell startup file):

```bash
"${SHELL}" <(curl -L micro.mamba.pm/install.sh)
micromamba shell init -s bash -r "$HOME/micromamba"
source "$HOME/.bashrc"
```

If you are using another shell, use Micromamba's matching shell initialization command from its installation guide. Micromamba is the environment manager; the project environment below installs Python and the scientific packages.

### Clone the project and EVBOpenMM

Clone the GitHub repository and the EVBOpenMM source checkout. Keep them separate:

```bash
mkdir -p "$HOME/src"
cd "$HOME/src"
git clone https://github.com/ND7996/EVB_MHETase.git
git clone https://github.com/Martin-Floor/EVBOpenMM.git
cd EVBOpenMM
git checkout dedf301eb9b0021a4be200327cea53f5b7f034c6
cd ..
```

Set paths for the current shell. Replace the example repository directory if you cloned it elsewhere. Run configs and outputs stay under the ignored project `runs/` directory, so paths remain relative and large simulation files are kept out of Git:

```bash
export PROJECT_ROOT="$HOME/src/EVB_MHETase/WT_OpenMM_Start"
export EVBOPENMM_SRC="$HOME/src/EVBOpenMM/src"
export PYTHONPATH="$EVBOPENMM_SRC:$PROJECT_ROOT/scripts${PYTHONPATH:+:$PYTHONPATH}"
export RUN_ROOT="$PROJECT_ROOT/runs"
mkdir -p "$RUN_ROOT"/{configs,systems,relax,fep,fit,logs}
```

Activate the project environment from the included Linux-compatible Conda environment definition:

```bash
micromamba create -y -f "$PROJECT_ROOT/parameterization_toolchain/linux-mhetase-openmm-evb.environment.yml"
micromamba activate mhetase-openmm-evb
```

If you already use Conda instead of Micromamba, the equivalent core-environment commands are:

```bash
conda env create --file "$PROJECT_ROOT/parameterization_toolchain/linux-mhetase-openmm-evb.environment.yml"
conda activate mhetase-openmm-evb
```

For an approved small-molecule QM/charge-preparation task, a separate optional environment is available:

```bash
micromamba create -y -f "$PROJECT_ROOT/parameterization_toolchain/linux-mhetase-qm-parameterization.environment.yml"
```

This optional environment does not supply the enzymatic reaction-path QM/MM reference data or solve the missing P3-compatible OPLS/FFLD source. Activate it with `micromamba activate mhetase-qm-parameterization` only when using those tools.

The environment file supplies Python, OpenMM, NumPy, RDKit, SciPy and the numerical stack. EVBOpenMM is imported from the pinned source checkout above. Set `EVBOPENMM_SRC` in every shell before running project scripts. See the official [Micromamba installation guide](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) and [OpenMM getting-started guide](https://docs.openmm.org/latest/userguide/application/01_getting_started.html) for platform-specific details.

Run OpenMM's installation check and confirm both package locations before proceeding:

```bash
python - <<'PY'
import evbopenmm, numpy, openmm, rdkit, scipy
print("OpenMM:", openmm.__version__)
print("NumPy:", numpy.__version__)
print("RDKit:", rdkit.__version__)
print("SciPy:", scipy.__version__)
print("EVBOpenMM:", evbopenmm.__file__)
PY
python -m openmm.testInstallation
```

The reported EVBOpenMM path must be inside the directory named by `EVBOPENMM_SRC`. The OpenMM installation check should report that the Reference and CPU platforms work; a GPU is optional. Configure CUDA or another accelerator only when its drivers and OpenMM platform are available. Record the repository commit hashes and the environment package list with the analysis outputs so another user can reconstruct the software setup.

The environment install covers the OpenMM runtime and analysis dependencies. It does **not** install or provide a validated source for the complete P3-compatible OPLS/FFLD parameter assignments, nor does it create the missing product-state parameters. Those are scientific prerequisites described in Step 5. A site must have a compatible parameter-assignment route and any required license before it can build the production endpoint Systems.

## 4. Inspect and validate the structural inputs

Read these project files first:

- `docs/reaction_state_atom_ledger.md`
- `docs/P3_ENDPOINT_SYSTEM_ASSEMBLY_MANIFEST.md`
- `docs/P3_TWO_STATE_MECHANISM_FEASIBILITY.md`
- `docs/current_status_and_next_steps.md`
- `docs/TPA_PRODUCT_PARAMETERIZATION_HANDOFF.md`

Check the R/P coordinate candidates and mapping under `P3_outputs/solvation_candidate/`. The product P structure is a coordinate/topology candidate, not a parameterized or relaxed state. The pair contains shared-solvent coordinate candidates; coordinates alone do not define an OpenMM force field or System.

The optional static geometry-preparation helper is `scripts/build_p3_product_endpoint_geometry.py`. It uses paper-derived geometry references in `inputs/coordinates/` and the P3 starting structure. The script writes candidate outputs under `inputs/coordinates/`; preserve a copy of the checked-in candidates before regenerating, then compare the map and reactive geometry and review the audit. Do not treat this static coordinate operation as force-field construction or simulation. The production candidate pair remains the shared-solvent set under `P3_outputs/solvation_candidate/`.

Before building Systems, confirm:

- all mapped protein, substrate, water and ion atoms are present once in each endpoint;
- R/P atom identity, ordering, elements, masses and periodic box are compatible;
- the four reactive pairs match the atom ledger;
- the water and protein protonation states match the intended endpoint microstates;
- the geometry near His486, SMT183, HOH562 and carbonyl O2 is chemically sensible.

Do not reinterpret the partially transformed snapshot as proof of a stable intermediate or a transition state.

## 5. Resolve parameters for both endpoint Systems

This is the first major scientific gate. The current folder contains parameter evidence and candidate structures, not complete production R/P System XMLs. Do not proceed by filling missing values with guesses.

Establish one traceable parameter lineage for the complete P3 system. For both R and P, document the source and version for protein, disulfides, substrate, regenerated Ser, solvent and ions. Reconcile total charge, atom order, particle masses, bond graph, exclusions, 1–4 terms, periodic box and all affected bonded/nonbonded interactions.

The following specific issues must be closed:

1. **Reactant force field:** verify that the chosen FFLD-derived OPLS-AA source covers the entire explicit-solvent R system. The checked-in parameter log alone must not be assumed to cover every protein, water and ion particle.
2. **Disulfides and SMT183 boundary:** derive and review a consistent treatment for all five disulfides and the peptide boundaries around the acylated Ser. The corrected MAE candidate changes connectivity but does not itself provide reviewed parameters.
3. **Product TPA and regenerated Ser:** supply complete, source-compatible product charges and bonded/nonbonded terms for TPA and Ser183, including changed exceptions and 1–4 interactions. `SMT2param.ffld11` is excluded as invalid. The RESP/GAFF2 handoff is an Amber-family route and must not be mixed into the P3 OPLS systems.
4. **Water and ions:** use the same explicit solvent and ion model, atom ordering and periodic box in both states.
5. **Provenance:** preserve parameter source files, software versions, charge derivation, atom mapping and reconciliation reports.

The included `scripts/build_p3_system_from_ffld.py` strictly converts a complete compatible FFLD assignment to an OpenMM System. It does not generate FFLD parameters. A compatible parameter-assignment source is therefore required before using it. Once complete reviewed R and P force-field files exist, the converter command shape is:

```bash
python "$PROJECT_ROOT/scripts/build_p3_system_from_ffld.py" \
  --pdb "$PROJECT_ROOT/P3_outputs/solvation_candidate/mhetase_P3_R_solvated_coordinates_candidate.pdb" \
  --ffld-log "$RUN_ROOT/systems/R_complete.ffld.log" \
  --system-xml "$RUN_ROOT/systems/R_system.xml" \
  --report "$RUN_ROOT/systems/R_build_audit.json"
```

Repeat for P with its own complete parameter source and outputs. Do not run this converter on a ligand-only log or an incomplete parameter assignment. Apply the same strict checks to both states and compare their audit reports before accepting either System.

**Exit gate:** complete, reviewed R and P OpenMM Systems; matching mapped inventories and periodic boxes; source-backed product/disulfide parameters; and passing topology, charge, mass and force-term comparisons.

## 6. Prepare a method-matched reaction reference set

The paper's 18.22 kcal/mol value is a barrier comparison, not an atomistic reference path and not a complete EVB parameter set. Assemble and archive mapped structures and energies or gradients spanning reactant-like, transition-region and product-like configurations. For each reference, record:

- QM/MM method, basis or semiempirical model, embedding and software versions;
- atom selection, total charge, multiplicity, link atoms and boundary treatment;
- mapped coordinates, restraints, energy zero and units;
- key distances for C1–water O, C1–Ser O1, water O–H2, His NE2–H2, Ser O1–H2 and C1–O2;
- uncertainty, convergence information and provenance.

Reconcile the literature's 39-atom QM-region description with the 38 atoms in the deposited mask and current candidate before using those data. The file `mhetase_openmm_inputs/qm_region_P3_candidate.json` defines an EVB force partition; it does not perform QM calculations.

Use the atom-mapped reference set to determine whether the four-pair two-state representation reproduces both the concerted heavy-atom changes and the proton relay/oxyanion path. If it does not, revise the reaction-state representation before calibration. Do not add an extra stable intermediate solely because a partially transformed geometry exists.

## 7. Complete the fixed reactive EVB parameters and build the scaffold

Copy the template to a working fit record outside the tracked project tree:

```bash
cp "$PROJECT_ROOT/templates/p3_evb_parameter_fit_record.template.json" \
   "$RUN_ROOT/configs/p3_evb_parameter_fit_record.json"
```

From reviewed reference data and a documented parameterization protocol, fill all four reactive Morse triplets (equilibrium distance, well depth and width), the C/O/H soft-pair terms, nonbonded cutoffs and provenance. These terms are fixed before α/H12 calibration. Do not estimate them from the barrier, from the pulling spring constant or from unrelated EVB examples.

The present template is intentionally unfilled. For a pre-calibration build, first complete the force-field provenance and all fixed reactive terms, then set the parameter record's top-level `status` to `reactive_parameters_ready`, keep `validation.status` at `not_reviewed` or `calibration_pending`, and retain `reaction_model_scope.mechanistic_claim_status: not_validated`. Include source IDs for every Morse term and all cited reactive parameters. Only then can the adapter serialize a **precalibration** scaffold while α/H12 remain unset:

```bash
python "$PROJECT_ROOT/scripts/build_p3_mhetase_evb.py" \
  --r-pdb "$PROJECT_ROOT/P3_outputs/solvation_candidate/mhetase_P3_R_solvated_coordinates_candidate.pdb" \
  --p-pdb "$PROJECT_ROOT/P3_outputs/solvation_candidate/mhetase_P3_P_solvated_coordinates_candidate.pdb" \
  --r-system "$RUN_ROOT/systems/R_system.xml" \
  --p-system "$RUN_ROOT/systems/P_system.xml" \
  --mapping "$PROJECT_ROOT/P3_outputs/solvation_candidate/mhetase_P3_R_to_P_solvated_coordinate_map.json.gz" \
  --qm-region "$PROJECT_ROOT/mhetase_openmm_inputs/qm_region_P3_candidate.json" \
  --parameters "$RUN_ROOT/configs/p3_evb_parameter_fit_record.json" \
  --output "$RUN_ROOT/systems/p3_evb_precalibration_scaffold.xml" \
  --precalibration
```

This is a static serialization step. It does not run sampling. Review the scaffold metadata and topology checks. The mapping-FEP runner also builds the pre-calibration scaffold from its run config when sampling starts.

## 8. Prepare and run independent R/P endpoint relaxation

Copy the run template to the run directory:

```bash
cp "$PROJECT_ROOT/templates/p3_endpoint_relaxation_run.template.json" \
   "$RUN_ROOT/configs/p3_endpoint_relaxation_run.json"
```

The template paths are relative to a config stored in `$RUN_ROOT/configs`; keep that layout when copying it. Set the R/P System XML paths to the reviewed files under `$RUN_ROOT/systems`, and set ensemble (NVT or NPT), platform/properties, and the duration of every stage. For NPT, specify and review the pressure and barostat. Confirm temperature, timestep, friction and restraint schedule are suitable for the actual Systems; template values are proposed controls, not validated results. Use independent random seeds for R and P.

Change `status` to `reviewed_ready` only after the Systems and protocol have been reviewed and every stage duration is set. Then run each endpoint separately:

```bash
python "$PROJECT_ROOT/scripts/p3_endpoint_relaxation_run.py" \
  --config "$RUN_ROOT/configs/p3_endpoint_relaxation_run.json" --state R --run
python "$PROJECT_ROOT/scripts/p3_endpoint_relaxation_run.py" \
  --config "$RUN_ROOT/configs/p3_endpoint_relaxation_run.json" --state P --run
```

The runner requires explicit `--run`, checks particle counts, periodicity and water count, and writes staged coordinates, states, final PDB/System XML and a summary. Review energies, forces, active-site geometry, solvent integrity and endpoint identity. Preserve logs and seeds. Do not relax candidate coordinates before their Systems pass the parameter and topology gate.

## 9. Configure and run mapping FEP

Copy the mapping template:

```bash
cp "$PROJECT_ROOT/templates/p3_mapping_fep_run.template.json" \
   "$RUN_ROOT/configs/p3_mapping_fep_run.json"
```

The template paths are relative to a config stored in `$RUN_ROOT/configs`; keep that layout when copying it. Update the fixed parameter-record path if you named it differently. Confirm that the mapping-FEP schedule starts at pure R and ends at pure P; the provided 11-window schedule is a pilot schedule, not a convergence guarantee.

Choose temperature, timestep, friction, equilibration and production lengths, sampling interval, gap bins, platform and at least two independent replica seeds based on stability and convergence assessment. Keep the reaction-geometry and coordinate-trajectory outputs enabled: these preserve the six mechanism distances and mapped configurations for later path review. The CSV geometry output is a diagnostic, not a two-dimensional reaction free-energy surface.

Set `status` to `reviewed_ready` only after all paths, Systems, settings and output names have been checked. Put at least two distinct reviewed integer seeds in `sampling.replica_seeds`. The runner writes a separate output directory for each seed from one reviewed config:

```bash
python "$PROJECT_ROOT/scripts/p3_mapping_fep_run.py" \
  --config "$RUN_ROOT/configs/p3_mapping_fep_run.json" --run
```

The runner checks endpoint particle counts and periodic boxes, required mapping files, sampling schedule and output settings. It writes per-window raw energy records, reaction-geometry samples and a coordinate trajectory. Review window overlap, sampling, stable estimates, independent-replica agreement and whether the structures show the expected water/His/Ser proton relay and C1–O2 valence evolution. The mapping λ is a Hamiltonian interpolation parameter, not the chemical reaction coordinate.

## 10. Fit α and H12, then validate the final model

Copy the calibration template and set a reviewed search grid:

```bash
cp "$PROJECT_ROOT/templates/p3_alpha_h12_calibration.template.json" \
   "$RUN_ROOT/configs/p3_alpha_h12_calibration.json"
```

The target values and their distinct source methods are recorded in the template. Supply finite, reviewed α and positive H12 grid values, ensure the grid size is within the configured maximum, and retain the mixed-source target note. Run the postprocessor on one raw record per independent replica:

```bash
python "$PROJECT_ROOT/scripts/fit_p3_alpha_h12_from_two_targets.py" \
  --config "$RUN_ROOT/configs/p3_alpha_h12_calibration.json" \
  --records \
    "$RUN_ROOT/fep/replica_101/mapping_fep_raw_energy_records.json" \
    "$RUN_ROOT/fep/replica_202/mapping_fep_raw_energy_records.json" \
  --output-dir "$RUN_ROOT/fit"
```

This step re-analyzes saved sampling data; it does not run MD. It checks distinct seeds and identical input hashes across replicas. Review candidate uniqueness, grid resolution, replica variation, residuals and uncertainty. A numerical match to the two scalar targets is not sufficient validation.

The fit command produces the calibrated candidate profiles by re-analyzing the sampled diabatic windows over the α/H12 grid. The mapping-FEP run in Step 9 is therefore the production sampling stage for this implementation; after fitting, add sampling with new independent seeds or longer reviewed windows and refit if the profiles have not converged. The scaffold XML is a static force-system artifact: the builder records α/H12 in metadata but does not embed those calibration numbers as an OpenMM force. The calibrated profile comes from the raw-energy analysis.

Copy the reviewed α/H12 values and provenance into the parameter record. Document independent checks, sensitivity to reactive parameters, barrier and reaction free energy, uncertainty, and explicit mechanism-fidelity findings for the His528 relay and C1–O2 tetrahedral/oxyanion feature. For a final scaffold, the builder requires both the record and `validation.status` to be `reviewed_validated`, plus `reaction_model_scope.mechanistic_claim_status: validated_after_path_review`. The path gate must be `reviewed_pass_two_state`, cite method-matched reference data and evidence files, verify all six observables, and document reviewer and acceptance criteria; the mechanism-fidelity and parameter-sensitivity records must each pass. Do not set these fields until the evidence supports them. Then serialize the reviewed final scaffold without `--precalibration` using the accepted relaxed endpoints:

```bash
python "$PROJECT_ROOT/scripts/build_p3_mhetase_evb.py" \
  --r-pdb "$RUN_ROOT/relax/R/final.pdb" \
  --p-pdb "$RUN_ROOT/relax/P/final.pdb" \
  --r-system "$RUN_ROOT/relax/R/final_system.xml" \
  --p-system "$RUN_ROOT/relax/P/final_system.xml" \
  --mapping "$PROJECT_ROOT/P3_outputs/solvation_candidate/mhetase_P3_R_to_P_solvated_coordinate_map.json.gz" \
  --qm-region "$PROJECT_ROOT/mhetase_openmm_inputs/qm_region_P3_candidate.json" \
  --parameters "$RUN_ROOT/configs/p3_evb_parameter_fit_record.json" \
  --output "$RUN_ROOT/systems/p3_evb_reviewed_scaffold.xml"
```

Archive the final scaffold and metadata hashes together with the calibrated profile, independent replica records and review decision. If additional production sampling changes the selected α/H12 region or the estimated profile, repeat calibration and validation.

## 11. Reproducibility, outputs and reporting

Keep generated files under the ignored `$RUN_ROOT` directory. Preserve:

- repository and EVBOpenMM commit hashes, environment export and runtime versions;
- original and edited JSON configs, reviewed parameter record and source hashes;
- R/P build reports, coordinate maps, relaxation outputs and seeds;
- raw FEP records, replica trajectories, geometry CSVs, fitting grid and analysis;
- final scaffold, validation decision, uncertainty and limitations.

Report the barrier and reaction free energy as separate quantities. State clearly that the primary fit target combines values from different studies/estimators, and show the Knott same-study barrier as a separate comparison. Explain the path-fidelity checks and any failure of the two-state model. Do not describe the method as reproducing the paper's mechanism unless mapped path evidence supports that conclusion.

The tracked project contains preparation inputs and templates. Building complete endpoint parameters, assembling method-matched reference data, calibration and converged sampling are the research tasks to complete; the template files are deliberately blocked until those scientific decisions are made.






