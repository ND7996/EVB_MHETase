# P3 MHETase EVB/OpenMM: build inputs and step-by-step handoff

Updated 2 November 2026. This handoff uses the checked-out implementation at `D:\EVBOpenMM\src` and the P3 project at `D:\MHETase\P3_MHETase`.

## What is built now

- The P3 R and P endpoint coordinate files and their atom map are present. The map contains 8,091 mapped atoms, and the P candidate is a structural endpoint, not a parameterized state.- A reproducible **audit-only** P3 OPLS reactant System candidate is now packaged at `mhetase_openmm_inputs\p3_unhydrated_R_candidate\`. It was rebuilt from `D:\EVBOpenMM\src` using the P3 FFLD log plus a separately sourced CYS2/disulfide patch, then statically audited: 8,091 particles; 8,204 bonds; 14,741 angles; 25,620 torsions; 44,076 exclusions/exceptions; total charge −10.0028 e; 21,131 OPLS 1–4 LJ exceptions. EVBOpenMM's `flatten_opls_lj_to_nonbonded` preserves those LJ and exception records. It is not a final R diabat: no bulk solvent, source-version mismatch in CYS2 bonded/backbone parameters, and unverified +10 e charge change remain. The audit report intentionally says `NOT_VALIDATED_FOR_EVB`.
- The P3 direct-API builder `mhetase_openmm_inputs\build_p3_mhetase_evb.py` is written against EVBOpenMM. It loads two serialized OpenMM Systems, restores the OPLS geometric-LJ terms expected by this EVB implementation, sets the P3 atom map and 38-atom force partition, checks the four endpoint bond changes, and serializes an EVB force scaffold only after a reviewed fit record is supplied.
- The static FFLD-to-OpenMM serializer `build_p3_system_from_ffld.py`, the mapping, P3 force-field audits, fit-record template, endpoint-relaxation plan, mapping-FEP plan and detailed step-by-step guide are present in `mhetase_openmm_inputs`.
- Runtime availability was confirmed without running a simulation: OpenMM 8.5.1 imports together with `D:\EVBOpenMM\src\evbopenmm`.
- No molecular dynamics, minimization, FEP, or reaction sampling has been run.

## Why there is no completed EVB Hamiltonian yet

The R input `P3_MHETase\SMT_param.log` parses through EVBOpenMM as 8,199 bond terms. The supplied `initial.mae` has the same graph, and the active `mhetase_P3_reactant_endpoint.pdb` contains all FFLD edges plus five disulfide links (8,204 total). The original `initial_structure.pdb` parser graph has 8,178 bonds because it misses the 25 internal SMT183 links and the Cys182–SMT183 boundary; these are already restored in the active endpoint. The five disulfide SG entries are typed/commented as thiolate (`S in RS−`, −0.9 e each) in FFLD, without S–S terms. The generic strict converter must not silently add or delete the five disulfides or carry those sulfur charges into a covalent disulfide model. The packaged audit candidate explicitly adds the five source-paired disulfides and records the charge shift, but remains provisional until CYS2 bonded/nonbonded terms are reconciled with the FFLD and EVBOpenMM OPLS source versions.

There is no validated P-state OPLS parameter table or OpenMM System. `SMT2param.ffld11` is not parseable as a force-field table; the separate valid 40-atom `SMTparam.ffld11` is an R-like capped acyl fragment, not a P-state model. Consequently the four reactive Morse terms, O/H/C soft-pair parameters, diabatic offset and coupling also cannot be fitted or reviewed from the available parameter artifacts alone. The reported 18.22 kcal/mol steered-work barrier is a comparison value, not an EVB parameter set.

Thus the endpoint structures and assembly code are prepared, but the full chemically parameterized EVB model is not. Marking a guessed scaffold as finished would produce an unvalidated model.

## Step-by-step: exact work order

### 1. Open the correct environment and source checkout

In PowerShell:

```powershell
$python = 'C:\Users\Nayanika\miniconda3\envs\quimica-echem\python.exe'
$env:EVBOPENMM_SRC = 'D:\EVBOpenMM\src'
$env:PYTHONPATH = "$env:EVBOPENMM_SRC;$env:PYTHONPATH"
& $python -c "import openmm, evbopenmm; print(openmm.__version__); print(evbopenmm.__file__)"
```

Expected source location: `D:\EVBOpenMM\src\evbopenmm`. Keep this checkout on `PYTHONPATH`; do not substitute a different EVB package version without rechecking the adapter.

### 2. Confirm state identities before parameterization

Use `mhetase_P3_reactant_endpoint.pdb`, `mhetase_P3_product_endpoint_candidate.pdb`, `mhetase_P3_R_to_P_mapping.json.gz`, `qm_region_P3_candidate.json`, and `reaction_state_atom_ledger.md`. P3-local identities are Ser225 = `SMT 183`, His528 = `HID 486`, and the attacking water = `HOH 562` in the filtered R endpoint.

The current net endpoint hypothesis is four bond changes:

1. Break R `SMT183:C1–O1` (acyl C–Ser O).
2. Form R `SMT183:C1–HOH562:O` (acyl C–water O).
3. Break R `HOH562:O–H2`.
4. Form R `SMT183:O1–HOH562:H2` (Ser O–transferred proton).

The intermediate His528–H transfer and the C1–O2 carbonyl-to-tetrahedral/oxyanion valence change are path chemistry, not additional stable endpoint bonds in the current map. The two-state endpoint EVB must be checked against atom-mapped path references for these features before describing it as representing the paper's proton relay. The source paper's steered heavy-atom coordinates alone do not prove the microscopic proton-transfer timing.

### 3. Resolve and regenerate the R endpoint force field

Read `p3_ffld_alignment_audit.json`, `p3_mae_ffld_topology_comparison.md`, and `p3_cyx_patch_audit.json`. The new topology comparison confirms that the supplied `initial.mae` and FFLD have identical atom order and the same 8,199-edge graph. The active filtered R endpoint PDB contains every FFLD edge plus five disulfide edges (8,204 total). The 25 within-SMT bonds and the CYS182–SMT183 peptide boundary are source-supported and already present in the active R endpoint. The five disulfides remain a parameter gap because they are absent from MAE and FFLD; do not drop them. Correction: the previous disulfide-support audit missed `opls-aam-patches.xml` and the original OPLS `DISU` source. The checkout includes a `CYX` template and source bond/angle/torsion parameters. `build_p3_cyx_reference.py` generated a static 100-atom reference System for the five P3 disulfide pairs (95 bonds). Its charges shift the whole-system FFLD charge by +10 e. The side-chain LJ values agree, but the source and FFLD differ in backbone N–H LJ treatment and in 60 of 120 common CYS torsion terms; 60 additional source torsion terms appear in the CYX System. These differences must be resolved explicitly before merging; the reference System alone is not the full R System. Do not use the older `p3_opls_disulfide_support_audit.json` claim that no patch exists.

Only after the atom/charge/term reconciliation passes, convert with EVBOpenMM's FFLD parser and a P3-specific static serializer. The included generic strict serializer rejects the active R endpoint PDB/FFLD graph difference because the PDB contains five disulfide edges absent from FFLD; the 26 modified-ligand/peptide edges are already present in that endpoint. Do not bypass the check by weakening it. A corrected topology and force-field build must retain the five disulfides with a reviewed, compatible parameter source.

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\build_p3_system_from_ffld.py' `
  --pdb 'D:\MHETase\mhetase_P3_reactant_endpoint.pdb' `
  --ffld-log 'D:\MHETase\P3_MHETase\SMT_param.log' `
  --system-xml 'D:\MHETase\mhetase_P3_R_system.xml' `
  --report 'D:\MHETase\mhetase_openmm_inputs\p3_R_system_build_report.json'
```

The generic command above is expected to stop on the five disulfide bonds present in the active R endpoint PDB but absent from the FFLD log. The audit candidate merges a sourced CYS2 charge correction and five disulfide bond/angle/torsion patches while retaining the 26 MAE/FFLD-supported SMT/peptide links. Its graph and exception bookkeeping pass internal checks, but CYS2 intramolecular terms/backbone N–H values and net charge still require independent reconciliation before any R XML can be approved for EVB. A successful serializer writes a static OpenMM `System`; it does not create a Context or run dynamics.

### 4. Parameterize and audit the P endpoint with the same OPLS route

Generate a parameter table for the P topology that explicitly represents released TPA and regenerated Ser225, with method and charge provenance. Use the same OPLS-AA/M version, water/ion model, nonbonded convention, environment, particle masses and atom-map convention as R. Audit all atoms, total charge, changed bonds/angles/torsions, 1–4 exceptions and exclusions. Serialize as `mhetase_P3_P_system.xml` with the audited product PDB order.

Do not use `SMT2param.ffld11` as product parameters. Its existing audit shows no valid FFLD atom-type table. Do not fill missing product charges/terms by copying across the bond or protonation changes.

### 5. Assemble method-matched reaction references and fit EVB terms

Prepare atom-mapped QM/MM reference geometries and energies spanning R-like, the barrier region, and P-like configurations in the same environment and endpoint protonation. The data must track water O–C1 formation, Ser O1–C1 cleavage, the water→His528→Ser225 proton relay, and C1–O2 tetrahedral/oxyanion character. Record the QM region, link atoms, total charge, multiplicity, electronic method/basis or QM/MM model, embedding, constraints, structures, energy zero, and uncertainty. Resolve the paper's reported 39-atom QM region against the currently mapped 38 explicit references and link-cap convention.

Fit the P3 fit record from those data: one Morse parameter set for each of the four mapped reactive pairs; element-specific C/O/H soft-pair values; both nonbonded cutoffs; state-energy offset; and EVB coupling. Record reference IDs, fitting method, sensitivity and independent review. The template is `p3_evb_parameter_fit_record.template.json`; create the filled file as `p3_evb_parameter_fit_record.json` only after the data and fit exist. Do not copy the paper's steering spring constant, published barrier, or GPX6 settings into these fields.

### 6. Build the EVB force scaffold (build-only)

When both audited state Systems and the reviewed fit record exist:

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\build_p3_mhetase_evb.py' `
  --r-system 'D:\MHETase\mhetase_P3_R_system.xml' `
  --p-system 'D:\MHETase\mhetase_P3_P_system.xml' `
  --parameters 'D:\MHETase\mhetase_openmm_inputs\p3_evb_parameter_fit_record.json' `
  --output 'D:\MHETase\mhetase_P3_evb_scaffold.xml'
```

The adapter uses the checked-out `EVBSystem`, `MorseBondParameter`, and OPLS geometric-LJ conversion from `D:\EVBOpenMM\src`. It validates the full 8,091-pair atom map, R/P topology, four reactive pairs and reviewed fit record. Output is a force scaffold plus metadata. The calibrated state offset/coupling are recorded for downstream EVB profile analysis; this builder does not run a simulation or itself demonstrate convergence.

### 7. Make endpoint-relaxation inputs executable only after Systems exist

Use `p3_endpoint_relaxation_plan.template.json` as the project-specific input specification. It is deliberately **not** an EVBOpenMM stock manifest because the endpoints must be equilibrated separately using their own audited OPLS Systems, and the stock `prepare` path reconstructs force fields from PDB input. First decide whether to add bulk water/ions and periodic boundaries; the current P3 coordinate endpoints contain one catalytic water and no bulk solvent. Then set an explicit system, ensemble, restraints, timestep, thermostat/barostat, seeds, duration, output cadence and acceptance gates in a custom endpoint driver. Do not request NPT without a periodic solvated system and barostat.

Required sequence per endpoint: (a) restrained energy minimization; (b) relax added hydrogens and solvent while holding the protein/reaction center; (c) staged restraint release; (d) unrestrained endpoint equilibration only after geometry, force, charge and stability gates pass. Preserve separate R/P logs and independent seeds. The supplied plan leaves settings unfilled where the correct solvent and physical setup have not been selected; those are scientific/model decisions, not defaults to invent.

### 8. Make the mapping-FEP input executable only after EVB build and relaxation

Use `p3_mapping_fep_plan.template.json` as a run specification for a custom runner that loads the audited prebuilt R/P Systems and assembled EVBSystem directly. Do not run stock `prepare` as a shortcut, since it rebuilds state force fields. Once the source EVB system and relaxed structures are validated, fill a lambda schedule, temperature, timestep, friction, per-window equilibration/production length, sample interval, platform, independent replicas and seeds based on pilot convergence and compute resources.

Mapping lambda is a Hamiltonian mixing weight, not the chemical reaction coordinate. Analyze per-window energy-gap distributions, neighboring-window overlap, replica/block stability and uncertainty first. Only then combine the mapping-FEP results with the calibrated offset/coupling and QM/MM references to report the adiabatic profile and barrier. Do not select `evb_profile` analysis with placeholder zero offset/coupling.

### 9. Three-week WT decision gates

| Week | Work and deliverable | Exit gate |
|---|---|---|
| 1 | Finalize WT R/P atom and hydrogen mapping, protonation, reactive-site parameter source, solvent/environment, and compatible OpenMM Systems. | R/P pass topology, charge, force-field completeness and geometry audits. |
| 2 | Prepare mapped reaction-path reference data and fit the one overall deacylation EVB surface; build the scaffold and check the proton relay and carbonyl valence change. | Fit record and scaffold pass endpoint, path-chemistry and parameter-sensitivity review. |
| 3 | Run controlled WT validation and mapping-FEP/profile sampling; analyze convergence, uncertainty, barrier and reaction free energy; package reproducible inputs and results. | A supported WT deacylation profile, or a precise report of any gate that could not be completed and the verified inputs produced. |

The three-week stay is scoped to one overall deacylation event in WT only. No mutant preparation or mutant simulation is planned. The 18.22 kcal/mol barrier estimate and the separate +2.6 ± 0.07 kcal/mol reaction free energy are literature targets, not ready-made EVB parameters. This is an ambitious gated schedule: begin each stage as soon as its input gates pass, and preserve a defensible WT result or exact blocker at the end of the stay.

## Files to open first

- `mhetase_openmm_inputs\P3_OPENMM_EVB_STEP_BY_STEP.md` — expanded technical guide.
- `mhetase_openmm_inputs\p3_ffld_alignment_audit.json` and `p3_opls_disulfide_support_audit.json` — R-state topology/typing gate.
- `mhetase_openmm_inputs\p3_small_fragment_parameter_audit.json` — why the small files do not parameterize P.
- `mhetase_openmm_inputs\p3_evb_parameter_fit_record.template.json` — EVB parameter data contract.
- `mhetase_openmm_inputs\p3_endpoint_relaxation_plan.template.json` and `p3_mapping_fep_plan.template.json` — project-specific prep/FEP specifications, not stock manifests.
- `mhetase_openmm_inputs\build_p3_system_from_ffld.py` and `build_p3_mhetase_evb.py` — static System conversion and direct EVBOpenMM scaffold builder.

## Important interpretation

The 2023 Platero-Rochart paper reports an overall two-half-reaction catalytic cycle and studies deacylation by steering water O–C attack and Ser O–C cleavage together. It reports an 18.22 kcal/mol steered-work barrier. That is useful context for reference comparison, but it does not provide the product force field or EVB Morse/coupling values. The present two-state EVB is a computational model to calibrate and test against reference-path chemistry, not a model already supplied by the paper.
