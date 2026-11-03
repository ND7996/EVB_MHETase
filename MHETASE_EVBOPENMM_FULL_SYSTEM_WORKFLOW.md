# Alternate MHETase deacylation EVB route — deposited paper Amber system

> **Scope:** this document describes the separate 73,608-particle paper-derived Amber route. The requested Erasmus target is the P3-native 84,699-particle route documented in `P3_OPENMM_BUILD_AND_RUN_GUIDE.md`, `P3_OPENMM_EVB_STEP_BY_STEP.md`, and `MHETASE_P3_OPENMM_EVB_RUNBOOK.md`. Do not mix the paper Amber System with P3 FFLD/OPLS force terms or 84,699-particle P3 solvent coordinates.

## Which files are the model inputs?

This alternate paper-reproduction model uses the **full solvated 73,608-atom pair** and the checked-out implementation at `D:\EVBOpenMM\src`:

- R coordinates: `D:\MHETase\mhetase_paper_amber_R.pdb`
- P coordinates: `D:\MHETase\mhetase_product_geometry_candidate.pdb`
- R OpenMM System: `D:\MHETase\mhetase_paper_amber_R_system.xml`
- Complete R/P atom map: `D:\MHETase\mhetase_full_atom_mapping.json.gz`
- Full-system build adapter: `mhetase_openmm_inputs\build_mhetase_evb.py` and `build_mhetase_evb_cli.py`

The separate 8,091-atom files `mhetase_P3_reactant_endpoint.pdb` and `mhetase_P3_product_endpoint_candidate.pdb`, plus `P3_MHETase\intermedia_structure.pdb`, are **P3-native structural/pathway references**. They help check atom identity and geometry, including the water→His→Ser relay. Their shared-solvent 84,699-atom endpoint candidates are the target coordinates in the P3 route; neither those nor P3 FFLD/OPLS forces may be substituted into this 73,608-particle Amber workflow. The active P3-native assembly status is in `mhetase_openmm_inputs\P3_ENDPOINT_SYSTEM_ASSEMBLY_MANIFEST.md`.

## Current build state

Static checks report the complete 73,608-particle R/P coordinate map is bijective and preserves mapped element identity. The paper-derived R OpenMM System exists. The P geometry is only a coordinate candidate; **the full P OpenMM System is missing**. Product TPA parameters, exact R/P parameter-source reconciliation, and a reviewed EVB fit record are also missing. Accordingly the full EVB scaffold has not been built. The relaxation and mapping-FEP input files below are gated drafts; no minimization, Context creation, MD, or FEP was run.

This file is authoritative only for the alternate paper Amber route. The P3-native route is the requested model and is documented separately in the P3 guides named above.

## 1. Use the OpenMM repository in place

```powershell
$python = 'C:\Users\Nayanika\miniconda3\envs\quimica-echem\python.exe'
$env:EVBOPENMM_SRC = 'D:\EVBOpenMM\src'
$env:PYTHONPATH = "$env:EVBOPENMM_SRC;$env:PYTHONPATH"
& $python -c "import openmm, evbopenmm; print(openmm.__version__); print(evbopenmm.__file__)"
```

The package should resolve to `D:\EVBOpenMM\src\evbopenmm`. The project adapter imports this checkout. The generic stock `prepare` workflow is not the correct P3/Amber endpoint builder: it rebuilds force fields from PDB input and does not consume the audited prebuilt R/P Systems required here.

## 2. Chemistry represented by the R and P endpoints

The paper's deacylation path brings the attacking water oxygen toward acyl carbon C1 while the Ser225 O1–C1 acyl bond breaks. His528 (P3-local residue 486) is proposed to relay a proton from water to Ser225. The full-system map encodes four net endpoint bond changes:

| R-state pair | Product-state identity | Change |
|---|---|---|
| `R:1:183:C1`–`R:1:183:O1` | TPA C1 / Ser183 OG | Break acyl-enzyme ester |
| `R:1:20616:O`–`R:1:20616:H2` | TPA OH / Ser183 HG | Break attacking-water O–H2 |
| `R:1:183:C1`–`R:1:20616:O` | TPA C1–OH | Form water-O–C1 |
| `R:1:183:O1`–`R:1:20616:H2` | Ser OG–HG | Form Ser O–H2 |

Water H1 stays on the water oxygen, which becomes the TPA hydroxyl oxygen. The four endpoint pairs do not encode a stable His–H bond: the His relay and transient C1–O2 tetrahedral/oxyanion change are path features that must be checked against reference/path data. P3 `intermedia_structure.pdb` is a partly transformed snapshot, not evidence by itself for a metastable intermediate or transition state. A two-state endpoint model is a hypothesis to validate against the reported concerted overall deacylation path.

The Pedro paper reports 18.22 kcal/mol from steered QM/MM work; the complementary MHETase QM/MM literature reports a single overall barrier and no metastable basin on its minimum-free-energy path. Those are useful comparison targets, not EVB Morse/coupling values. Older project notes mention a local GFN2-xTB path, but the referenced files are absent from the current D:\MHETase tree; it is not available as qualitative evidence, a matched free-energy surface, or the Pedro DFTB3 dataset.

## 3. Build the missing P-state System

The available P PDB does not parameterize itself. Construct a full P OpenMM System with particle order matching the P PDB and 73,608 mapped atoms, using the full R map for cross-state identity. The TPA product/Ser183 chemistry needs new terms; the unchanged environment must stay compatible with the deposited R System.

1. Review product chemistry and atom order in `tpa_product_parameterization_input.json`. The product TPA candidate is a 17-atom monoanion (formal charge −1); the former water O/H1 are TPA OH/HH, and former Ser O1/water H2 become Ser OG/HG.
2. The no-run Psi4/VeloxChem workflow is now staged in `mhetase_openmm_inputs/TPA_parameterization_P3_geometry/QM_RESP_NO_RUN_WORKFLOW.md`. Its first input optimizes the mapped O3-form TPA monoanion at B3LYP/6-31+G(d); the second fits RHF/6-31G** Merz-Kollman RESP charges with equal-charge constraint on O3/O4. This adapts the paper's substrate-parameterization approach to released TPA; it is not the paper's QM/MM reaction-path calculation. Neither input has been executed. Review the microstate/method first, then use the recorded AmberTools version to derive GAFF2 terms; document all assigned terms and conventions. An ESP calculation alone is not a RESP fit.
3. Use standard ff19SB Ser terms for regenerated Ser183, including OG–HG, and reconstruct/check peptide-boundary and CMAP terms around Cys182–Ser183–Glu184.
4. Reuse only terms for mapped unchanged atoms. Explicitly rebuild terms, charges, exclusions, and 1–4 interactions affected by TPA, water, Ser, and the changed bonds. Audit total charge, atom counts, masses, coordinates, force inventory, periodic box, and every affected local term against the R System. The exact deposited R parameter provenance is incomplete; installed ff19SB XML is not automatically interchangeable.
5. Serialize the reviewed P system to `mhetase_product_geometry_candidate_system.xml`. See `TPA_PRODUCT_PARAMETERIZATION_HANDOFF.md`, `product_state_parameterization_plan.md`, `forcefield_parameter_provenance_reconciliation.md`, and `full_atom_map_text_audit.md` for the detailed input/output contract.

Gaussian and a complete standalone AmberTools installation are not present. Chimera bundles selected AmberTools 17.3 utilities (`antechamber`, `parmchk2`, `respgen`, `sqm`, `sleap`), but this is not a complete standalone LEaP/RESP workflow. Therefore the staged decks have not yet produced reviewed RESP/GAFF2 product parameters or a P System. Do not fill gaps with guessed charges or copied R terms.

## 4. Create and review EVB fitting data

Use method-consistent, atom-mapped reference structures/energies spanning R-like, transition-region, and P-like configurations. Track the two paper heavy-atom coordinates plus water O–H2, His NE2–H2, Ser O1–H2, and C1–O2 valence/charge. Record QM/MM method, basis/model, embedding, charge/multiplicity, link atoms, restraints, energy zero, coordinates, energies or gradients, and uncertainty. The 38-atom deposited mask versus 39 reported QM atoms remains unresolved; `qm_region_candidate.json` is only an EVB force partition and does not launch QM.

Fill the blocked working record `evb_parameter_fit_record.json` only from reviewed reference data; the `.template.json` file remains the clean reference. Required values are four per-pair Morse triplets (`r0_nm`, `de_kj_mol`, `alpha_per_nm`), C/O/H soft-pair constants in the declared units, MM/QM cutoffs, R/P energy offset, off-diagonal coupling, fit provenance, uncertainty, held-out checks, sensitivity, and path-fidelity evidence. Do not derive them from the paper's 18.22-kcal/mol barrier, steering force constant, or unrelated EVB tutorial defaults. Mark `reviewed_validated` only after independent review.

## 5. Serialize the EVB force scaffold (build-only)

After the full P System passes audits and the fit record is reviewed, use the direct adapter backed by `D:\EVBOpenMM\src`:

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\build_mhetase_evb_cli.py' `
  --r-pdb 'D:\MHETase\mhetase_paper_amber_R.pdb' `
  --p-pdb 'D:\MHETase\mhetase_product_geometry_candidate.pdb' `
  --r-system 'D:\MHETase\mhetase_paper_amber_R_system.xml' `
  --p-system 'D:\MHETase\mhetase_product_geometry_candidate_system.xml' `
  --parameters 'D:\MHETase\mhetase_openmm_inputs\evb_parameter_fit_record.json' `
  --mapping 'D:\MHETase\mhetase_full_atom_mapping.json.gz' `
  --qm-region 'D:\MHETase\mhetase_openmm_inputs\qm_region_candidate.json' `
  --output-system 'D:\MHETase\mhetase_evb_scaffold.xml'
```

The builder loads both prebuilt Systems, checks the complete map and diabat topology, applies the reviewed 38-reference EVB partition, verifies the four reactive pairs and writes the scaffold. It does not create a Context or evaluate energy. With the current missing P XML and blank fit record it is expected to stop; do not remove those gates.

Before constructing the EVB object, the adapter maps the four reaction pairs to the particle indices in each state PDB and calls EVBOpenMM's `promote_reactive_constraints_to_bonds` on both endpoint Systems. This protects reactive O–H bonds from being hidden as rigid constraints during bond-change detection. Any promoted reactive X–H bond becomes flexible and therefore requires explicit hydrogen integration; the relaxation template's proposed 0.5 fs timestep is consistent with that requirement. The same safeguard is present in the P3 adapter.

## 6. Prepare independent endpoint relaxation (`genrelax` intent)

Use `mhetase_endpoint_relaxation_run.json` (a blocked working copy of `mhetase_endpoint_relaxation_run.template.json`) and `mhetase_endpoint_relaxation_run.py`. This is an OpenMM direct-API driver, not a Q/Qtools file and not the stock EVBOpenMM `prepare` command. It relaxes pure R and pure P separately using their own already-parameterized Systems. The working configuration is deliberately blocked because the P System is absent and ensemble, stage durations, pressure/barostat if NPT, output locations, platform, timestep, temperature and friction still need protocol review.

Once systems/protocol are reviewed and running calculations are authorized:

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\mhetase_endpoint_relaxation_run.py' --config 'D:\MHETase\mhetase_openmm_inputs\mhetase_endpoint_relaxation_run.json' --state R --run
& $python 'D:\MHETase\mhetase_openmm_inputs\mhetase_endpoint_relaxation_run.py' --config 'D:\MHETase\mhetase_openmm_inputs\mhetase_endpoint_relaxation_run.json' --state P --run
```

The script requires `status: reviewed_ready` and `--run`; it outputs staged coordinates, final PDB/System XML and a summary. Check active-site geometry, total energy/forces, solvent/box, atom identity, and independent reproducibility before FEP.

## 7. Configure mapping FEP (`genfep` intent) and analyze

`mhetase_mapping_fep_run.json` is now staged as a blocked working copy of `mhetase_mapping_fep_run.template.json`. Edit it only after accepted endpoint relaxations, a complete P System and a reviewed fit record exist. Keep full-system PDB/System inputs, map, QM-partition file and fitted parameter record together. Temperature, timestep, friction, equilibration/production steps per window, sample interval, seeds and platform remain unset. The complementary 11-point lambda grid is only a pilot proposal; refine it using neighboring-window energy-gap overlap and convergence. Confirm the R/P periodic boxes and mapped particle inventories agree.

Mapping lambda interpolates the endpoint Hamiltonians; it is not a chemical distance. The runner invokes `run_mapping_fep_evb_profile` through the full-system adapter, reads the calibrated offset/coupling from the parameter record, and requires `reviewed_ready` plus `--run`:

```powershell
& $python 'D:\MHETase\mhetase_openmm_inputs\mhetase_mapping_fep_run.py' --config 'D:\MHETase\mhetase_openmm_inputs\mhetase_mapping_fep_run.json' --run
```

Use independent replicas. Inspect window counts, adjacent-window overlap, forward/reverse consistency, block stability and uncertainty. Report the EVB barrier/reaction free energy only after calibration and convergence; separately inspect whether the model follows the water/His/Ser relay and tetrahedral valence change.

## 8. Five-week order

| Week | Tasks | Exit condition |
|---|---|---|
| 1 | Reconcile product chemistry, R force-field provenance, parameterization tools, and QM/MM reference plan. | Reviewed R/P atom/charge/provenance plan. |
| 2 | Generate product TPA RESP/GAFF2 and local Ser/boundary terms; build P System and audit against R. | Matched full systems pass mass, charge, topology, box, exclusion and force provenance checks. |
| 3 | Assemble matched reaction reference data and fit EVB terms/calibration. | Reviewed fit record, held-out path checks and uncertainty/sensitivity. |
| 4 | Serialize EVB scaffold; finalize relaxation/FEP settings; run authorized WT pilot only if gates pass. | Stable endpoints and adequate FEP window overlap. |
| 5 | Validate WT path; build matched Ser131Gly (P3-local Ser89Gly) only if WT model is defensible. | Mechanism-aware WT/mutant comparison. |

The external QM/parameterization dependencies may prevent simulations within five weeks. A scientifically sound outcome is to report completed audited inputs plus the remaining dependency, rather than a guessed barrier.

## Files to open first

- `mhetase_openmm_inputs\full_atom_map_text_audit.md`
- `mhetase_openmm_inputs\p3_relay_atom_map_audit.json`
- `mhetase_openmm_inputs\TPA_PRODUCT_PARAMETERIZATION_HANDOFF.md`
- `mhetase_openmm_inputs\product_state_parameterization_plan.md`
- `mhetase_openmm_inputs\build_mhetase_evb.py` / `build_mhetase_evb_cli.py`
- `mhetase_openmm_inputs\evb_parameter_fit_record.template.json` and blocked working copy `evb_parameter_fit_record.json`
- `mhetase_openmm_inputs\mhetase_endpoint_relaxation_run.py` and its template
- `mhetase_openmm_inputs\mhetase_mapping_fep_run.py` and its template
- `mhetase_openmm_inputs\qm_reference_data_audit.md`

**Summary:** the full-system EVBOpenMM build path is wired, with a complete mapped coordinate pair and R System. The product System and validated EVB fit record are not present. Thus the full EVB model remains unbuilt; all run inputs are gated and no simulations were run.

**Pedro SMD input audit:** the author archive and checksummed restart are now present in `mhetase_openmm_inputs\external_reference`. Its two simultaneous steering coordinates and starting geometry have been mapped to the full-system endpoint; see `PLATERO_ROCHART_SMD_INPUT_AUDIT.md`. These inputs support reproducing the setup and validating geometry, but still do not supply an EVB fit set or calibrated values.

## 9. How this project uses the checked-out EVBOpenMM code

The code source for this workflow is the local checkout at `D:\EVBOpenMM`; its Python package is `D:\EVBOpenMM\src\evbopenmm`. The MHETase adapter prepends that source directory to Python's import path, so the project's builder and runners use the actual local checkout rather than a similarly named package installed elsewhere. Set `EVBOPENMM_SRC` and `PYTHONPATH` as in Step 1, then verify the printed `evbopenmm.__file__` resolves inside that checkout before any work.

This is the division of work between the repository and the MHETase inputs:

| Stage | Project input/action | EVBOpenMM role |
|---|---|---|
| Prepare endpoint force fields | Produce and audit the full R and P OpenMM `System` XMLs and coordinate PDBs. | EVBOpenMM does not infer the product chemistry from a PDB. Its prepared-bundle workflow is not a replacement for generating the missing MHETase product parameters. |
| Map endpoints | `mhetase_full_atom_mapping.json.gz` and the full-system adapter. | `evbopenmm.system.EVBSystem` accepts prebuilt state Systems and a cross-state atom map; adapter-level checks enforce particle identity and reactive-pair topology. |
| Define reaction forces | The reviewed fit JSON supplies the four Morse triplets, soft-pair values, state offset and coupling. | EVBOpenMM's reactive-force builders replace the state-local harmonic reactive bonds with Morse terms and add reactive-pair soft-core treatment. Its EVB Hamiltonian combines the two state potentials with an off-diagonal coupling. |
| Set nonbonded partition | `qm_region_candidate.json` gives the reviewed/candidate atom references and cutoffs. | `EVBSystem.set_qm_atoms` and its nonbonded builders partition the mixed treatment. The current 38-atom candidate remains subject to reconciling the paper's 39-atom description. |
| Serialize scaffold | `build_mhetase_evb_cli.py` writes `mhetase_evb_scaffold.xml` after the endpoint and fit gates pass. | The scaffold is a build artifact, not evidence of calibrated chemistry or a free-energy profile. |
| Relax pure endpoints | `mhetase_endpoint_relaxation_run.py` with a reviewed JSON config. | OpenMM's `Simulation` and integrator perform the endpoint minimization/equilibration; EVBOpenMM is not asked to parameterize those systems. |
| Sample mapping FEP | `mhetase_mapping_fep_run.py` and a reviewed schedule/config. | `run_mapping_fep_evb_profile` samples the R/P-interpolated Hamiltonian at each lambda and records energy-gap data for profile estimation. |
| Analyze | Preserve replica outputs and run convergence/overlap analyses. | EVBOpenMM analysis modules provide mapping-FEP, energetic, gap-trace and convergence tools; interpretation still requires adequate sampling and chemical-path validation. |

The `lambda` schedule in mapping FEP is a coupling between endpoint Hamiltonians for sampling. It is not the reaction coordinate and it does not replace the four reactive Morse descriptions. For the concerted mechanism hypothesis, inspect the EVB gap/profile together with the paper's C1–water-O and C1–Ser-O coordinates, the water-to-His and His-to-Ser proton relay, and C1–O2 tetrahedral/oxyanion geometry. The endpoint pair alone cannot prove concertedness.

### Exact readiness boundary

These staged files are usable preparation inputs: the mapped full R/P coordinates, R System XML, full atom map, product TPA structure/QM input decks, builder CLI, endpoint-relaxation template, mapping-FEP template, QM partition candidate, and blank fit-record template. The following are not yet valid generated inputs and must not be fabricated: product System XML, final validated fit record, and final runnable relaxation/FEP configs. Their source dependencies and required fields are listed above and in the parameterization handoff. Thus the repository integration and step-by-step run path are prepared, but the scientifically complete EVB model cannot be serialized until the P-state force field and EVB reference-data fit have been supplied and reviewed.

## 10. Current read-only OpenMM structural audit (3 November 2026)

`mhetase_openmm_inputs/audit_openmm_full_endpoint_mapping.py` was run with OpenMM 8.6.1. OpenMM parsed 73,608 atoms in each full coordinate file; all 73,608 map entries resolved by full state/chain/residue/name AtomReference to unique atoms with matching elements; the six reactive-center correspondences match; the R XML deserializes to 73,608 particles; and the R/P periodic boxes are identical. Independent XML checks confirm the R particle masses and four expected R reactive bond/exception states. The matching P System XML is still absent. These were read-only structure/XML checks: no Context, energy, minimization, QM, MD, FEP, or EVB was created or run. See `mhetase_openmm_inputs/openmm_full_endpoint_mapping_audit.md`.

## Verified full-system source reproduction (3 November 2026)

The deposited Amber `wtstep2.top` and SMD restart `wtstep2_8764.rst` rebuild the saved R OpenMM System exactly across bonds, angles, torsions, CMAP maps/torsions, nonbonded particle and exception records, settings, and periodic box. The audit found zero parameter deltas. The SMD restart coordinates reproduce the R PDB coordinates with 0.00050 Å RMS displacement and 0.00085 Å maximum displacement. See `mhetase_openmm_inputs/paper_R_system_source_reproduction_audit.json` and `pedro_paper_MD_inputs/README_provenance.md`.

The old CRYST1 headers described an earlier MD box. They were corrected to the audited SMD/R-System box; byte-hash reconstruction confirms that only each PDB's CRYST1 record changed. PDB CRYST1 rounds lengths and angles, so its reconstructed box differs from exact XML vectors by about 0.00037 nm, within the 0.0005 nm precision tolerance. The full atom-map audit passes for all 73,608 atoms and all six reaction-center correspondences. The product OpenMM System is still absent; this does not complete the EVB model.

## Full P-site parameter coverage audit (3 November 2026)

`mhetase_openmm_inputs/audit_full_P_local_parameter_coverage.py` and its JSON/Markdown reports resolve the complete 28-atom changed product site through the full R/P map: 17 TPA atoms plus 11 regenerated Ser183 atoms. The audit confirms 73,580 mapped environment atoms lie outside this local site and records all four reactive-pair correspondences. It also stores the R-side mass/charge/LJ values strictly as provenance, not P assignments. P-state TPA RESP/GAFF2 terms, regenerated-Ser/boundary/CMAP terms, and local exception changes are still missing; no P System or EVB scaffold exists.


## Staged full-system run configurations (3 November 2026)

Blocked working JSON copies now exist at the paths consumed by the full-system drivers: `mhetase_endpoint_relaxation_run.json` and `mhetase_mapping_fep_run.json`. The expected `evb_parameter_fit_record.json` path is also staged from its template. Their statuses remain blocked/not-fitted; null settings and the absent P System prevent execution. The original `.template.json` files remain unchanged. No OpenMM Context or run was started.
