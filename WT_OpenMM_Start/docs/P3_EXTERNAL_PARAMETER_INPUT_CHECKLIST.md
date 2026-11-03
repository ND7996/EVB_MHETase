# P3 EVB: external inputs still needed

Updated: 3 November 2026  
Scope: prep-only handoff for obtaining source-consistent parameters. No force-field assignment or molecular calculation was run to create this checklist.

## What is already built

- P3 reactant and product coordinate candidates, including shared solvent coordinates and a bijective 84,699-particle map.
- R/I/P reactive atom map and geometry audit for water H2 → His486 HE2 → Ser183 HG.
- Four endpoint bond changes and their R/P atom references.
- Candidate Ser183 and unchanged TPA substructure parameter inventories from the R FFLD log.
- A product TPA SDF handoff, two resonance-localization options, a product-parameter output auditor, and builders that package valid future FFLD results.
- EVBOpenMM P3 adapter, run templates, raw-FEP postprocessor, and validation gates.

These are audited structures, candidate terms, and workflow inputs. **No production R/P OpenMM Systems or fitted EVB model exist yet.**

## External parameter outputs needed

### 1. Corrected full P3 reactant FFLD assignment

Generate a complete assignment from `mhetase_openmm_inputs/initial_mae_p3_disulfide_topology_candidate.mae`, retaining all 8,091 atom rows and the 8,204-bond graph. Keep the raw full FFLD log, generator/version information, and source MAE together.

Before use, verify atom names/order/elements, all five SG–SG links, all ten linked cysteine assignments, complete bonded and nonbonded records, exclusions/1–4 terms, and charge/protonation accounting. This output must replace the current mixed-source disulfide patch; do not edit `SMT_param.log` by hand or combine FFLD and unmatched CYX parameters.

### 2. Product TPA FFLD assignment

Generate a complete assignment for the mapped 17-atom TPA monoanion from one of:

- `mhetase_openmm_inputs/p3_TPA_product_O3_negative_geometry.sdf`
- `mhetase_openmm_inputs/p3_TPA_product_O4_negative_geometry.sdf`

Retain the raw assignment log and generator/version. Run `audit_future_p3_tpa_ffld_output.py` against that log and its corresponding SDF. The candidate must map every atom and bonded record, close to −1 e, and contain the expected full term inventory. Compare the O3/O4 alternatives and document the selected resonance representation. A passing fragment audit is not approval of a full P System.

The same-source 11-atom standard-Ser183 and peptide-boundary terms are already inventoried as candidates. They still need reconciliation with the mapped P graph and the full endpoint's exclusions/1–4 pairs.

The charge-transfer ledger maps every P atom to its R source atom and records the R FFLD charge. That is an identity/provenance ledger, not a product charge assignment: several unchanged-region FFLD atom types have multiple partial charges in the source log, and the product charge distribution must be reviewed as a complete 17-atom TPA vector summing to −1 e. Keep all P TPA partial charges unassigned until the complete product vector is supplied and checked; the O3/O4 formal-charge SDF variants are not partial-charge sets.

## EVB reference data still needed

The paper targets do not determine the four reactive Morse triplets or the soft-pair terms. For those, obtain method- and environment-documented reference data for all four mapped pairs: C1–Ser O1, water O–H2, C1–water O, and Ser O1–H2. The current records require each Morse `r0`, `De`, and `alpha`, plus reviewed C/O/H soft-pair values and cutoffs. Preserve method, geometry, charge, multiplicity, embedding, atom map, and raw energies/forces with the data.

The 18.22 kcal/mol Pedro-group SMD/Jarzynski barrier and +2.6 kcal/mol Knott reaction free energy are the selected two scalar targets for later α/H12 calibration. They come from different studies and estimators; they are not reactive-pair parameters. Raw mapping-FEP replicas must be generated only after matched production R/P Systems and reviewed reactive terms exist. The supplied path snapshot is geometric evidence only; mechanism fidelity still needs path-level evidence for the His relay and C1–O2 valence region.

## Build order after those files arrive

1. Audit the corrected R FFLD assignment; build and statically inspect the source-consistent R System.
2. Audit the TPA output and Ser boundary candidates; reconcile product charges, terms and exceptions; build and statically inspect the matched P System.
3. Add the same audited solvent/ion model and box treatment to both Systems; verify mapped particles, masses, forces, charges, exclusions and total charge.
4. Review reactive-pair reference data and fixed Morse/soft-pair values; then build the pre-calibration EVB scaffold.
5. Only after the user's prep-only restriction changes, run endpoint preparation and replicated mapping-FEP. Use those raw samples to fit α/H12 to the selected targets; test mechanism fidelity and parameter sensitivity before calling the model validated.

## Existing handoff and audit files

- `mhetase_openmm_inputs/P3_DISULFIDE_TOPOLOGY_CANDIDATE_HANDOFF.md`
- `mhetase_openmm_inputs/P3_TPA_FFLD_OUTPUT_VALIDATION_HANDOFF.md`
- `mhetase_openmm_inputs/P3_ENDPOINT_SYSTEM_ASSEMBLY_MANIFEST.md`
- `mhetase_openmm_inputs/P3_TWO_STATE_MECHANISM_FEASIBILITY.md`
- `mhetase_openmm_inputs/current_status_and_next_steps.md`

