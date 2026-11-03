# MHETase P3 EVB in OpenMM: working runbook

**Purpose.** This is the project-specific procedure for constructing a two-state EVB model of the water-driven deacylation of MHETase and, after review, preparing endpoint relaxation and mapping-FEP calculations. The EVB implementation is the source checkout at `D:\EVBOpenMM\src`; this folder supplies the P3 atom map, adapter, audit scripts, templates, and input records. Do not treat a paper's steered-work barrier as an EVB parameter.

**Current handoff status (2 November 2026).** The P3 R/P coordinates and atom map are staged. There is an audit-only R OpenMM System, but it is unhydrated and combines unresolved parameter sources. There is no production P System, no source-consistent production R/P pair, no method-matched reaction reference set, and no reviewed/fitted EVB parameter record. Therefore the complete EVB model is not yet buildable. The relaxation and mapping-FEP configs are deliberately blocked; this guide does not claim those calculations have been run.

## 1. Use the intended EVBOpenMM checkout

In PowerShell, activate the prepared isolated environment:

```powershell
. 'D:\MHETase\parameterization_toolchain\use_mhetase_evb_tools.ps1'
$env:EVBOPENMM_SRC = 'D:\EVBOpenMM\src'
python -c "import openmm, evbopenmm; print(openmm.__version__); print(evbopenmm.__file__)"
```

This checks that OpenMM imports and `evbopenmm` resolves from the intended checkout. The P3 adapter imports the checkout directly; it does not install a second copy. The stock `evbopenmm-workflow prepare` is **not** the P3 system builder: the generic `prepare_manifest.template.json` in this project is a non-executable Amber-route illustration and must not be used to parameterize the P3 OPLS states.

## 2. Structural inputs and chemistry that the two states must represent

Use these P3-frame files and the full map:

- Reactant endpoint coordinates: `D:\MHETase\mhetase_P3_reactant_endpoint.pdb`
- Product endpoint coordinate candidate: `D:\MHETase\mhetase_P3_product_endpoint_candidate.pdb`
- Atom map: `D:\MHETase\mhetase_P3_R_to_P_mapping.json.gz`
- Source structures: `D:\MHETase\P3_MHETase\initial_structure.pdb` and `intermedia_structure.pdb`

In the P3 filtered numbering, Ser225 is `SMT 183`, His528 is `HIS 486` in the supplied PDB (HD1 is present and HE2 absent); do not relabel it HID without reconciling the force-field atom types/protonation, and the attacking water is `HOH 562` (source `HOH 616`). The proposed two-state net endpoint edits are: break `SMT183:C1–O1`; form `C1–water O`; transfer water `H2` to Ser `O1`; and break water `O–H2`. Water O becomes the TPA hydroxyl oxygen. The paper's proposed water→His→Ser proton relay and the tetrahedral/oxyanion change at `C1–O2` are not fully represented by those four endpoint bond edits. Validate that the selected two-state EVB Hamiltonian can reproduce the relay and reaction path against reference data; endpoint connectivity alone is not enough. `intermedia_structure.pdb` is a partially transformed snapshot, not a proven transition state or stable intermediate.

Existing structural checks and reports are under `D:\MHETase\mhetase_openmm_inputs\`: `p3_source_endpoint_alignment_audit.json`, `p3_relay_atom_map_audit.json`, `p3_path_geometry_audit.json`, `reaction_state_atom_ledger.md`, and `p_state_chemistry_validation.md`.

## 3. Build production pure-state OpenMM Systems (prerequisite; not yet complete)

The EVB diabats require two complete Systems with the same mapped atoms in the same order, matching particle masses, compatible box vectors, identical environment/protonation, and a traceable force-field source. Keep the P3 route internally consistent: the P3 log identifies Schrödinger FFLD 4.1.0 / OPLSAA, but its exact parameter-set equivalence to the OPLS-AA/M files in EVBOpenMM has not been established. The current 8,091-particle R XML is only an audit candidate: it has no bulk solvent and uses unresolved FFLD/CYX terms and charge. The product-state FFLD file is invalid; it cannot produce P parameters.

Before creating production XMLs:

1. Establish and record the exact OPLS parameter source/version and compatible water/ion model. Resolve the P3 disulfide (`CYX`) terms and full-system charge without mixing unreviewed parameter versions.
2. Generate valid product TPA-OH plus regenerated Ser parameters (atom types, charges, bonds, angles, proper/improper torsions, LJ and intramolecular 1–4 terms) using that same source. The P endpoint must have chemically verified protonation and bond orders. Never copy R bonded parameters across a bond-order/protonation change without an explicit validated method.
3. Add the same explicit solvent and ions to both states, with equal mapped particle inventory, identical box and atom order. The present P3 coordinate pair has no bulk water; the relaxation runner requires at least 100 water residues and periodic boundaries as a conservative configured gate.
4. Serialize `mhetase_P3_R_system.xml` and `mhetase_P3_P_system.xml`; validate each against its PDB for particle count/order, masses, total charge, bonded terms, nonbonded terms, exceptions, constraints and periodic box. Then compare R/P mapped atom identities and masses. Do not use `mhetase_paper_amber_R_system.xml` with a P3/OPLS product System: that would mix force-field routes.

Useful static aids (they do not supply missing parameters): `build_p3_system_from_ffld.py`, `audit_p3_ffld_log.py`, `audit_p3_cyx_patch.py`, `audit_p3_source_endpoint_alignment.py`, `audit_rp_particle_systems.py`, and the `p3_unhydrated_R_candidate` subfolder. The generic FFLD converter should stop on the known topology mismatch; do not bypass it. The TPA Gaussian/RESP/GAFF2 handoff is an alternative Amber-family route, not a way to fill the P3 FFLD/OPLS product gap.

## 4. Prepare reaction-reference data and fit EVB parameters

Create an atom-mapped set for reactant-like, transition-region, and product-like geometries in a consistent QM/MM or other justified reference protocol. It must resolve the His486 proton relay, the attacking-water O–C1 approach, Ser183 leaving bond, and C1–O2 tetrahedral/oxyanion change. Record method/basis or QM model, embedding, charge/multiplicity, link atoms, restraints, geometry IDs, energies, and uncertainty. The 18.22 kcal/mol Pedro QM/MM sMD/Jarzynski barrier is the user's selected activation-barrier target for joint α/H12 calibration, paired with Knott et al.'s +2.6 kcal/mol QM/MM umbrella reaction free energy. Their estimators differ, so preserve the mixed-source provenance; neither value is assigned directly to α or H12. The four Morse and soft-pair terms must be fixed independently from traceable sources. Raw mapping-FEP diabatic samples must first be generated; once sufficient reviewed samples exist, the two-parameter post-fit can run without additional dynamics.

Copy `p3_evb_parameter_fit_record.template.json` to `p3_evb_parameter_fit_record.json` only after reference data exist. Fit and document, with units and data IDs:

- each mapped reactive-pair Morse term (`r0_nm`, `de_kj_mol`, `alpha_per_nm`);
- element-specific soft-pair parameters (`C` and `a`, in the schema's units);
- MM/QM cutoff distances;
- state energy offset and off-diagonal coupling;
- fitting procedure, uncertainty, sensitivity and independent mechanism-fidelity review.

Do not fill blanks with guessed values. Mark the record `reviewed_validated` only after the fit and review gates pass, including `validation.mechanism_path_validation` with method-matched path/energy files, all six observables (water O–H2, His NE2–H2, Ser O–H2, C1–attacking O, C1–leaving O1, C1–O2), review metadata, and an explicit two-state-supported decision. The current R/I/P structure-only checkpoint does not pass this gate. `qm_region_P3_candidate.json` is a partition candidate, not a QM calculation; the 38-versus-39 atom/link-cap convention is unresolved.

## 5. Build the EVB force scaffold with the P3 adapter (no dynamics)

Once both production endpoint XMLs and the reviewed fit record exist, the project-specific adapter uses the EVBOpenMM API from `D:\EVBOpenMM\src`:

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\build_p3_mhetase_evb.py' `
  --r-system 'D:\MHETase\mhetase_P3_R_system.xml' `
  --p-system 'D:\MHETase\mhetase_P3_P_system.xml' `
  --parameters 'D:\MHETase\mhetase_openmm_inputs\p3_evb_parameter_fit_record.json' `
  --output 'D:\MHETase\mhetase_P3_evb_scaffold.xml'
```

This invokes EVBOpenMM's `EVBSystem`, its OPLS geometric-LJ handling and reactive-force construction, validates the R/P map and reactive pairs, then serializes the force scaffold and metadata. It is a build-only command: no Context, minimization, MD or FEP. It is designed to reject the present audit-only candidate and blank fit template. Do not weaken those gates to force an XML output.

**Reactive X–H constraint handling:** the P3 adapter maps the four reaction pairs to particle indices in each endpoint PDB and calls EVBOpenMM's `promote_reactive_constraints_to_bonds` on both prebuilt state Systems before creating `EVBSystem`. This is required because EVBOpenMM detects changing bonds from harmonic bond-force terms; if a product Ser O–H or reactant water O–H were left only as an HBonds constraint, that changing bond could be missed. Promoted reactive X–H bonds become flexible EVB Morse bonds, so later integration must use a timestep compatible with explicit hydrogen motion (the supplied relaxation template proposes 0.5 fs). The present audit-only P3 R XML has zero constraints, but the production R/P builders must retain this safeguard because their constraint policy is not yet fixed.

## 6. Configure pure-state relaxation (`genrelax` intent)

The OpenMM equivalent of the GPX `genrelax` intent is **independent relaxation of pure R and pure P**, each using its own validated endpoint System. The project does not use Q/Qtools files or commands. Edit a copy of `p3_endpoint_relaxation_run.template.json`: fill ensemble, temperature, timestep, friction, pressure/barostat if NPT, explicit durations for every restraint stage, seeds, output paths and platform; verify periodic solvent, the water count and System/PDB identity. The current JSON is `blocked_pending_production_systems_and_protocol_review`, and several stage durations are null.

When the production inputs and protocol have been reviewed, run each state separately (these commands **do execute minimization/MD**, so do not run until explicitly authorized):

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\p3_endpoint_relaxation_run.py' --config 'D:\MHETase\mhetase_openmm_inputs\p3_endpoint_relaxation_run.json' --state R --run
& $python 'D:\MHETase\mhetase_openmm_inputs\p3_endpoint_relaxation_run.py' --config 'D:\MHETase\mhetase_openmm_inputs\p3_endpoint_relaxation_run.json' --state P --run
```

The driver is a custom OpenMM script, not a stock EVBOpenMM `relax` command. It applies staged positional restraints, writes per-stage coordinates/state files, then final PDB/System and a summary. Review energies, geometry, drift, atom identity and reproducibility before FEP. The present template will refuse to run because systems and protocol are not ready.

## 7. Configure mapping FEP (`genfep` intent), then analyze

After the R/P endpoint relaxations pass, edit the blocked working input `p3_mapping_fep_run.json` (the matching `.template.json` remains the pristine schema copy): point to the relaxed R/P PDBs and System XMLs, the reviewed fit record and map; choose temperature, timestep, friction, equilibration and production lengths, sample interval, gap bins, independent seeds, platform and output directory. Keep the R/P lambda weights complementary and include both pure endpoints. Confirm identical atom mapping, periodic boundaries and box vectors. The current 11-point lambda grid is only an initial design, not a validated sampling schedule.

When the systems, fit, protocol and mechanism checks pass and execution is authorized, the custom runner command is:

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\p3_mapping_fep_run.py' --config 'D:\MHETase\mhetase_openmm_inputs\p3_mapping_fep_run.json' --run
```

This calls EVBOpenMM’s `run_mapping_fep_evb_profile(...)` on the two-state scaffold. The P3 wrapper also writes `reaction_geometry_samples.csv` per replica, with lambda/window/phase labels and six mapped distances: C1–water O, C1–Ser O1, water O–H2, His NE2–H2, Ser O1–H2 and C1–O2. It records at the same interval as FEP energy samples; the runner requires equilibration and production lengths to be multiples of that interval. Exclude tagged equilibration rows when assessing production. Mapping lambda is Hamiltonian interpolation, not the chemical reaction coordinate, and the EVB profile is energy-gap-binned rather than a 2D PMF in the paper’s two distances. Use the geometry CSV to check whether sampled configurations follow the two heavy-atom coordinates, proton relay and tetrahedral/oxyanion path, then inspect neighboring-window overlap, per-window stability and block convergence. Report barrier, reaction free energy, uncertainty and parameter sensitivity. The distance trace is mechanism evidence only if sampled sufficiently and independently; do not interpret a lambda curve alone as proof of the mechanism.

## 8. Mutant comparison and five-week order

The paper's Ser131Gly corresponds to P3 `Ser89Gly` (verify chain/residue mapping before mutation). First complete and validate wild type; then make the same mapped mutation in both endpoints, rebuild matching mutant R/P Systems, repeat their pure-state audits and use the same reference/fit protocol or explicitly refit with justification. Compare the chemistry-conditioned EVB barrier separately from the population of near-attack water geometries, since a mutation can affect chemical energetics and substrate/water positioning differently.

| Week | Main work | Exit gate |
|---|---|---|
| 1 | Confirm reaction mapping/protonation; resolve force-field source, disulfides, water model and QM region; secure parameterization/reference-data route. | Written, reviewed R/P chemistry and parameter provenance. |
| 2 | Parameterize product and produce matching solvated R/P OpenMM Systems; run only static audits/build serialization. | Both endpoint Systems pass particle, charge, force, map, box and exception audits. |
| 3 | Generate/curate mapped reaction reference data; fit reactive terms and Hamiltonian calibration. | Reproducible fit record, uncertainty/sensitivity and relay/path validation. |
| 4 | Build EVB scaffold; review relaxation/FEP protocol; after authorization perform WT pilot and convergence checks. | Stable, reproducible WT profile with adequate window overlap and mechanism evidence. |
| 5 | If WT gates pass, build Ser89Gly endpoints and compare with WT. | Matched mutant analysis separating positioning from intrinsic chemistry. |

This is a dependency-based five-week plan, not a guarantee: product OPLS parameterization and reaction-reference calculations are currently external prerequisites. If they are not obtained early, use the stay to resolve and document those blockers rather than report an unvalidated EVB barrier.

## Input files to start from

- P3 build/status: `D:\MHETase\MHETase_EVB_MODEL_BUILD_STATUS.md`
- This runbook: `D:\MHETase\mhetase_openmm_inputs\MHETASE_P3_OPENMM_EVB_RUNBOOK.md`
- Atom chemistry/map: `reaction_state_atom_ledger.md`, `reaction_map.json`, `p3_relay_atom_map_audit.json`
- Builder: `build_p3_mhetase_evb.py`
- Fit schema: `p3_evb_parameter_fit_record.template.json`
- Relax driver/config template: `p3_endpoint_relaxation_run.py`, `p3_endpoint_relaxation_run.template.json`
- Mapping-FEP driver/inputs: `p3_mapping_fep_run.py`, blocked `p3_mapping_fep_run.json`, `p3_mapping_fep_run.template.json`, and `p3_reaction_geometry_reporter.py`
- Detailed force-field/reference audits: `forcefield_parameter_provenance_reconciliation.md`, `qm_reference_data_audit.md`, `evb_topology_fidelity_audit.md`, `preflight_checklist.md`

