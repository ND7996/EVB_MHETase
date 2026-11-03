# EVB topology and mechanism fidelity audit

**Scope:** static comparison of the MHETase endpoint reaction map with the current EVBOpenMM implementation. No OpenMM system was built and no simulation was run.

## What the two endpoint chemical maps encode

The audited R/P PDB graph comparison reports 51,876 bonds in each state and exactly four connectivity changes:

| Bond | R | P | Role |
|---|---|---|---|
| C1–Ser225 O1/OG (serials 2597–2599) | present | absent | Cleavage of the acyl-enzyme ester |
| water O–H2 (68233–68235) | present | absent | Water deprotonation |
| C1–water O (2597–68233) | absent | present | TPA hydroxyl formation |
| Ser O1/OG–H2 (2599–68235) | absent | present | Ser hydroxyl regeneration |

These are the four correct **chemical net endpoint** changes. They are not yet the complete difference between the current R OpenMM harmonic-bond inventory and a future P System. `EVBSystem.get_forming_breaking_bond_pairs()` compares per-state System bond presence (by mapped particle pairs by default, then bonded-term differences as fallback); see the water-geometry exception below before predicting its output.

### Important implementation-level exception in the current R OpenMM System

The serialized R System contains an additional `HarmonicBondForce` term between water H1 and H2 (PDB serials 68234–68235; System particles 68233–68234): `d = 0.15136 nm`, `k = 462750.4 kJ mol⁻¹ nm⁻²`. The same R water has the two O–H harmonic terms at `0.09572 nm` and the same `k`. The source Amber topology also contains this H1–H2 entry in `BONDS_INC_HYDROGEN` (parameter index 77), confirming it is part of the supplied water-model representation, not an XML serialization artifact. It encodes water geometry; it is not a covalent chemical bond in the deacylation reaction map. The R System has no constraints.

This distinction matters because EVBOpenMM's `get_forming_breaking_bond_pairs()` and reactive-force builder use the per-state `HarmonicBondForce` bond inventory. If the current R XML is supplied unchanged and the P System has no H1–H2 harmonic entry (as expected for product OH-HH and Ser OG-HG), automatic detection will see a **fifth implementation-level R-only pair**, H1–H2, in addition to the four chemical endpoint pairs above. `replace_reactive_bonds_with_morse()` requires Morse parameters for every detected pair and zeroes the corresponding harmonic entry. Blindly assigning an ordinary reactive Morse parameter to H1–H2 would turn an angular water-geometry term into a dissociating chemical bond and could bias the EVB profile. It also changes the 1–2/1–3/exclusion graph.

The preferred implementation hypothesis is to preserve the H1–H2 term in the R System as an R-only, lambda-weighted harmonic contribution while excluding it from the chemical Morse and soft-pair pair lists. Keep the full, unfiltered R/P bond inventories for state-dependent 1–2/1–3 exclusion bookkeeping. This separates the water model's geometry term from chemical reaction coordinates without deleting its energy or its exclusion role. It requires an explicit reactive-pair override/extension: the stock `replace_reactive_bonds_with_morse()` calls automatic detection and has no `reactive_pairs` override, while `add_reactive_softpair_vdw_forces()` does accept explicit pairs. Validate the extension by confirming that H1–H2 remains in the R diagonal harmonic force, is absent from P, does not receive a Morse/soft-pair term, and that the full state-specific exclusion audit still includes its true R/P topology effect. Do not silently delete it, leave it unscaled, or fit it as a fifth chemical Morse bond. Until the extension and checks exist, “four reactive pairs” describes the chemical endpoint map, not the pairs the current EVBOpenMM source infers from unmodified R/P Systems.

## What the Pedro et al. 2023 paper establishes for the path

The JCIM paper describes the **accepted overall MHETase mechanism** and selects deacylation as its target, but its steered coordinates are specifically (1) shortening water-O···C1 and (2) lengthening Ser225-O1–C1. The authors state that the second coordinate ensures completion of the reaction. The reported 18.22 kcal/mol is obtained from maximum pulling-work values with the Jarzynski equality. It is therefore a barrier estimate for that steered protocol, not an EVB parameter set and not by itself a resolved free-energy profile over the His proton-transfer coordinate.

The scheme/canonical mechanism includes proton transfer from water to His528, water attack and tetrahedral chemistry, followed by proton donation from His528 to Ser225 and product release. The two steered heavy-atom coordinates do not independently establish whether those proton-transfer events are concerted with attack/cleavage, whether the tetrahedral structure is a metastable intermediate, or whether the full reaction has one or multiple free-energy maxima. Preserve the paper's accepted mechanism as the mechanistic hypothesis; use method-matched path/surface data that includes the proton relay to test whether the proposed two-state EVB represents it.

There is an earlier, direct MHETase QM/MM reference: Knott et al. used SCC-DFTB QM/MM 2D umbrella sampling along the forming water-O–C bond and breaking acyl C–O bond. They reported a deacylation barrier of 19.8 ± 0.10 kcal/mol, reaction free energy +2.6 ± 0.07 kcal/mol, and no metastable configurations along their MFEP. Their mechanism assigns the water proton relay to His528 and then Ser225. This supports a single overall barrier without a stable tetrahedral basin as the two-state model's working hypothesis; it does not establish that the present EVB topology reproduces the relay, since His–H is absent from both endpoint bond graphs and proton transfer was not one of the two sampled coordinates. The 2021 PETase/LCC QM/MM paper is a different enzyme/substrate model and its stepwise landscape must not be transferred to MHETase as if it were direct evidence.

Older versions of this audit described an 11-point local xTB scan and quoted distances from its XYZ files. Those files are not present in the current D:\MHETase tree, so the scan cannot be verified or used as evidence. The available `p3_R_I_P_reactive_geometry_audit.json` instead provides a static structural checkpoint: the P3 intermediate maps the proton to His486 HE2, while C1–O2 remains 1.225 Å. This does not establish electronic bond order, transition-state character, or a tetrahedral/oxyanion state; path-level reference data are still required.

## Chemistry that is not an endpoint bond-presence change

1. **His proton relay.** The mechanism assigns water H2 to His528 NE2 transiently, followed by donation to Ser O1. NE2–H2 is absent in both R and P, so endpoint graph comparison will not discover it or create a Morse term for it. Adding a fifth pair only in a custom implementation is not automatically supported by endpoint pair discovery: it must be mapped, parameterized and included with correct state-specific valence/charges/exclusions. The intermediate structure can inform geometry, but it is not an independently parameterized EVB state.

   **Confirmed against the current API implementation (static source review, 2026-11-02):** `get_forming_breaking_bond_pairs()` derives its list from state-specific bond presence (or bonded-term differences); `replace_reactive_bonds_with_morse()` resolves parameters only for that detected list, then installs a state-specific Morse term only in states whose bond inventory contains the pair. `build_reactive_forces()` invokes those methods using the detected list. Although `add_reactive_softpair_vdw_forces()` has a manual `reactive_pairs` argument, that controls its soft-pair force only; it does not create the missing NE2–H2 Morse term or provide a complete relay-capable Hamiltonian. Thus adding NE2–H2 to a JSON list, or supplying only a soft-pair override, is insufficient. A validated relay treatment requires a deliberate custom force/model extension (or a chemically parameterized additional state with custom sampling/analysis), and the corresponding H-transfer and C1–O2 valence path must be checked against suitable QM/MM reference data before claiming the same mechanism.
2. **C1–O2 valence change.** C1–O2 (serials 2597–2598) is bonded in both endpoints. The tetrahedral/oxyanion region therefore cannot be represented as a forming/breaking pair inferred from graph difference. It must arise from different state-specific bonded terms and charges plus EVB state mixing, and that description must be validated against a method-matched QM/MM path. The P3 snapshot has C1–O2 = 1.225 Å, which remains carbonyl-like; it does not establish a tetrahedral minimum.
3. **Concertedness.** A two-state R/P EVB Hamiltonian can, in principle, yield a single adiabatic path even though the diabatic endpoint graphs differ in four bonds. It does not guarantee that the path contains the paper's His relay or tetrahedral valence region. The paper's simultaneous steering coordinates and Scheme 1 are insufficient to validate this particular endpoint Hamiltonian or determine whether a distinct intermediate basin exists.

## Consequence for the current build inputs

- Keep the requested R/P two-state model as the working hypothesis.
- Treat the four chemical endpoint Morse entries in `evb_build_inputs.template.json` as required but currently **unfitted**. Also resolve the R-only H1–H2 harmonic water-geometry term described above before reactive-pair detection; do not fit it as a fifth chemical Morse pair.
- Do not write NE2–H2 into the ordinary endpoint reactive-pair list as if the stock detection will handle it. Retain it as a path-only chemical requirement. If the two-state implementation cannot reproduce the relay against reference data, revise the state model or extend the force construction explicitly and validate that extension.
- The `C1–O2` bonded parameters/charges must be state-appropriate. Audit bond, angle, torsion/improper, charge, LJ, and 1–2/1–3/1–4 terms; simple bond-presence equality is not enough.
- Fit the energy offset, coupling and reactive terms to appropriate reference data. The paper's 18.22 kcal/mol Jarzynski pulling-work barrier, the 600 steering constant, and GPX6 tutorial Morse/soft-pair settings are not fitting data for these terms.
- Do not call the P3 intermediate a transition state or a stable intermediate without an energy-surface/path analysis.

## API/build implications from the local EVBOpenMM source

For endpoint-derived reactive terms, use the direct API with audited prebuilt R/P systems, complete explicit atom mapping, `auto_build_forces=False`, and state-dependent reactive force construction. Promote any constrained reactive X–H pairs before bond-difference detection. Build the reactive Morse and soft-pair forces and state-dependent exclusion patches, then run static topology/force checks before creating a dynamics Context. The stock `prepare/run` manifest path does not currently consume this custom contract.

This sequence still does not model the path-only His relay by itself. `set_qm_atoms` selects an EVB force/nonbonded partition; it is not a quantum calculation and does not supply missing relay valence terms.

### N-state extension capability (source audit)

`EVBSystem` accepts two or more named states (constructor validation in `src/evbopenmm/system.py`). `collect_mapping_fep_samples(...)` and the general profile analyzer handle N-state lambda vectors/energy records. The convenience method `run_mapping_fep_evb_profile(...)` explicitly requires exactly two states and directs N-state users to the mapping-FEP primitives plus `analyze_evb_profile(...)`. The analyzer accepts N×N coupling matrices with constant or Gaussian coupling; the exponential distance-dependent `H12(r)` coupling is restricted to two states.

Therefore a separate His-protonated/relay diabat is technically possible in the engine, but it would require a custom N-state sampling/analysis path and a new, chemically consistent state system/force map. It is **not** a reason to silently replace the requested R/P two-state baseline. Keep the baseline and test its path against relay-resolving QM/MM references; consider an explicit relay state only if the two-state surface cannot reproduce the reference mechanism.

## Evidence reviewed

- Current root `mhetase_product_geometry_candidate_audit.json`: 73,608 atoms preserved; exactly four net R/P bond changes; all other bond-presence entries identical.
- `mhetase_evb_reaction_spec.json` and `mhetase_openmm_inputs/reaction_map.json`: atom identities and endpoint map.
- P3 `intermedia_structure.pdb` and the local P3 setup audit: HIP486/HE2 and partially transformed geometry.
- `D:\EVBOpenMM\src\evbopenmm\system.py`: `get_forming_breaking_bond_pairs()` and `build_reactive_forces()` implementation.
- `D:\EVBOpenMM\src\evbopenmm\system.py`: `_forming_breaking_bond_pairs_by_index()` and `replace_reactive_bonds_with_morse()` use per-state harmonic-bond entries as the reactive-pair source and zero the harmonic term for every detected pair.
- `D:\EVBOpenMM\src\evbopenmm\system.py`: `add_bond_forces()` retains state-unique harmonic terms under their state's lambda; `add_state_dependent_onethree_exclusion_patches()` derives exclusions from the full state-system bond inventory; `add_reactive_softpair_vdw_forces()` accepts explicit `reactive_pairs`, but the stock Morse replacement/build wrapper has no corresponding override.
- Current root `mhetase_paper_amber_R_system.xml`: water H1–H2 harmonic geometry term at particles 68233–68234 (`r0=0.15136 nm`, `k=462750.4 kJ mol⁻¹ nm⁻²`); corresponding PDB serials 68234–68235.
- `pedro_paper_MD_inputs/MD/wtstep2.top`: Amber `BONDS_INC_HYDROGEN` includes the water H1–H2 term (parameter index 77) for this mapped water residue.
- `D:\EVBOpenMM\src\evbopenmm\system.py`: constructor's N≥2 state validation; `collect_mapping_fep_samples(...)`; the two-state guard in `run_mapping_fep_evb_profile(...)`; N-state `analyze_evb_profile(...)` coupling-matrix path.
- `D:\EVBOpenMM\docs\covalent_reactive_states.md`: requirements for cross-residue reactive bonds, constraint promotion, custom state terms and validation.
- Platero-Rochart et al., *J. Chem. Inf. Model.* 2023, 63, 4623–4632, DOI: [10.1021/acs.jcim.3c00772](https://pubs.acs.org/doi/abs/10.1021/acs.jcim.3c00772), especially the reaction-coordinate definition and Jarzynski pulling-work description.
- Knott et al., *Proc. Natl. Acad. Sci. U.S.A.* 2020, 117, 25476–25485, DOI: [10.1073/pnas.2006753117](https://doi.org/10.1073/pnas.2006753117), direct MHETase QM/MM 2D umbrella-sampling reference.

### Scope note: the H1–H2 auxiliary term is route-specific

The fifth R-only H1–H2 harmonic pair described above was confirmed in `mhetase_paper_amber_R_system.xml` and its source Amber topology. It is **not** present as a stretch in the P3 `SMT_param.log`: P3 FFLD lists O8089–H8090 and O8089–H8091 stretches and an H8090–O8089–H8091 angle, but no H8090–H8091 stretch. Thus do not transfer the Amber water-model exception to the separate P3 OPLS route. The P3 adapter’s four-pair expectation is consistent with its current FFLD stretch inventory, subject to the eventual full R/P System topology audit.
