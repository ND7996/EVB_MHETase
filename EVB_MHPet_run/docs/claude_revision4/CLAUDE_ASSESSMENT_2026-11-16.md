# Two-step MHETase EVB: assessment, what was prepared, what is still missing

Date 2026-11-16. Scope exactly as in `ASK_CLAUDE.md`: AEI(RS1) -> TS3 -> TI2(PS1=RS2) -> TS4 -> Ser + TPA(PS2); no calcium; EVBOpenMM at the pinned revision `dedf301`.

## 0. Bottom line

**Two-step EVB/FEP cannot be run from this bundle, and I did not make it look runnable.** The classical R and P endpoints are prepared and were relaxed here; everything that makes a reactive simulation
(a validated I state, reactive parameters, per-leg reference energies, alpha/H12) needs lab data or new QM/MM calculations. I added tools that *refuse to proceed* until those exist and then check them for consistency.

| Executed here (1 CPU, no GPU) | Result |
|---|---|
| `--mode audit` | runs; `fep` gate still refuses (as designed) |
| `unittest` (4 original + 6 new) | 10/10 pass |
| `--mode prepare --run` | classical R and P built: 84,829 particles each, net charge ~0, 10 Na+, PME 1.0 nm, flexible TIP3P, complete R/P map |
| **Provisional I built** (`scripts/build_provisional_I.py`, section 10) | classical intermediate, option A (STM + HIP486), same solvent/ions as R; three-state consistency check: 0 problems |
| `--mode relax --state both --run` (default bounded protocol) | R: E -678,096 -> -1,334,561 kJ/mol, max force 152,856 -> 1,073 kJ/mol/nm in 200 minimizer iterations; P: -678,081 -> -1,329,238, 152,856 -> 2,621; 0.05 ps stable and finite. **Not converged, not equilibrated** (summaries in `docs/classical_run_summaries/`) |

## 1. File-by-file audit

Legend: PRESENT = usable for what it is; CANDIDATE = geometry/bookkeeping only; MISSING. "Constructible?" says whether the gap can be closed from files already here.

| Item | Status | Constructible from this bundle? |
|---|---|---|
| R (AEI) dry PDB, STP lib/frcmod | PRESENT (candidate geometry) | yes - done (`prepare`) |
| P (Ser + TPA) dry PDB, TPA lib/frcmod | PRESENT (candidate geometry) | yes - done |
| `relay_path_candidate.pdb` + identity map | CANDIDATE | measured below: **not TI2** (section 2) |
| Full I (TI2) structure / System | **PROVISIONAL classical build now exists (section 10); validated TI2 still MISSING** | **No.** Needs a method-matched QM/MM (or lab-supplied) optimization of the full enzyme TI2 and a force-field model for it |
| STM lib/frcmod (27 atoms, -2) | PRESENT (fragment) | only as a building block; the full-enzyme I System still has to be assembled (peptide interfaces, charges, exclusions) |
| TS3, TS4 Cartesian structures | **MISSING** (Pinto SI Fig S26 is a picture) | **No.** Request from Pinto group or recompute with QM/MM; they are validation references, not extra topologies |
| Numerical PMF grids / per-leg reaction free energies | **MISSING** (only the 19.35 +/- 0.15 kcal/mol formation barrier and an approximate ~2 kcal/mol collapse barrier, from author abstract/SI) | **No.** Author data or recalculation |
| Pinto `MHET.gro/top`, `EAI_INT.gro/top` | PRESENT | 25-atom acyl-residue inputs only; not the tetrahedral enzyme |
| Gaussian fragment logs/XYZ (37/39/17 atoms) | PRESENT | fragment charges/geometry only; no enzyme TS/path; RESP-fit provenance not shown |
| Old 18-atom xTB TPA XYZ | PRESENT, **excluded** | do not use (17-atom Gaussian mismatch) |
| Reactive Morse / soft-pair / exclusions / constraints per leg | **MISSING** | procedure in section 4; numbers need calculations |
| alpha, H12 per leg | **MISSING** | need per-leg targets + sampling (section 5) |
| Calcium / pH / RESP review | open decisions | lab decision |
| Reaction-free-energy reference for each leg | **MISSING** | same as PMF row |

## 2. R / I / P specification

**Nuclei.** All three states share the 8,091 dry-atom inventory plus the same solvent/ions (shared-solvent construction already does this for R/P). In the dry files, STP residue 183 is `SMT` (25 atoms), the reactive water is `HOH 562` (O, H1, H2) in R; in P the water has become part of `TPA` (chain Z). Relevant nuclei: acyl carbon **C1**, carbonyl **O2**, Ser ester oxygen **O1**, water **Ow, Hw1, Hw2**, His486 **NE2/ND1/HD1**, Asp450 **OD1/OD2**.

**Charge accounting that any I model must satisfy** (STP -1, STM -2, TPA -1; R and P are neutral with 10 Na+):

| State | Ligand unit | His486 | Asp450 | Net of active group |
|---|---|---|---|---|
| R | STP (-1) | neutral, HD1 on ND1 (HID) | ASP (-1 counted in protein) | unchanged |
| I, option A | STM (-2): oxyanion + far carboxylate; **Hw2 on His NE2** | HIP (+1) | ASP | -2 + 1 = -1, equals R |
| I, option B | STM (-2) | neutral, NE2 protonated by Hw2 **and** HD1 given to Asp (nuclei: HD1 moves ND1 -> OD2) | ASH (neutral) | -2 + 1 = -1, equals R |
| P | TPA (-1): far carboxylate; new COOH carries Hw1; **Hw2 on Ser O1 (HG)** | neutral | ASP | -1, equals R |

A and B are charge-balanced *alternatives*; choosing one is a method-matched QM/MM decision (Pinto SI S31), not something these files settle. Adding a counterion is **not** an acceptable substitute for either.

**Path candidate vs a TI2-like geometry** (`scripts/diagnose_path_candidate.py`, `docs/path_candidate_metrics.json`, Angstrom):

| distance | R | path | P | Pinto TI2 |
|---|---|---|---|---|
| C1-Ow | 3.307 | **1.874** | 1.346 | ~1.47 |
| C1-O1 (Ser ester) | 1.365 | 1.749 | 2.586 | - |
| C1=O2 | 1.225 | 1.225 | 1.217 | - |
| Hw2-NE2 | 2.048 | **1.010** | 2.415 | - |
| Hw2-O1 | 3.402 | 2.038 | 0.976 | - |

The proton is already on His, but the carbon is still planar-carbonyl-like and the incoming O is 0.4 A too far. It is a mid-path snapshot; **replace it, do not relabel it** (optimize the full TI2 with the chosen proton microstate and verify by frequency/IRC or a justified PMF region).

**Force-field corrections needed for I:** a full-enzyme STM attachment (backbone interface terms like those already done for STP/TPA), oxyanion/gem-diol charges consistent with the chosen microstate, carbonyl-to-single-bond terms, and state-dependent 1-3 exclusions. EVBOpenMM has `add_state_dependent_onethree_exclusion_patches` for the latter.

## 3. Reactive bonds per leg (from measured R/path/P geometry; no numbers supplied)

| Leg | Formed | Broken | Bond-order change | Relay pair possible |
|---|---|---|---|---|
| 1 R -> I | C1-Ow ; Hw2-NE2 | Ow-Hw2 | C1=O2 -> C1-O2(-) | HD1 ND1->OD2 only in option B |
| 2 I -> P | O1-Hw2 | C1-O1 ; Hw2-NE2 | C1-O2(-) -> C1=O2 ; Ow-H retained (COOH) | same |

The net R->P of the other project's four pairs (C1-O1, C1-Ow, Ow-Hw2, O1-Hw2) is the *sum* of these two legs; **that net four-pair adapter and its Morse values were built for the net R->P and do not directly apply** to either leg (it has no His NE2-Hw2 pair and no oxyanion response).

## 4. Genuinely missing reactive parameters and how to get each

> **Updated in section 11:** Morse and soft-pair values are now filled from literature (provisional), so QM scans are not required to build or run. alpha and H12 are still missing.

| Parameter | Needed for | Provenance procedure (nothing invented) |
|---|---|---|
| Morse r0/De/alpha for each formed/broken bond (3 per leg, see table 3) | both legs | relaxed 1-D QM scans of each bond in a cluster/QM-region model at the same level as the reference PMF; fit De, alpha; the old gas-phase BDE values are only first guesses |
| Soft-pair C, a per element (EVBOpenMM Q6 form A exp(-B r), A=C_i C_j, B=a_i a_j; library defaults C=90, a=2.5 exist but are unfitted) | both | fit against QM scans with Morse fixed; defaults may be used **only** to build a provisional scaffold, labelled unfitted |
| State-dependent 1-3 exclusions | both | derived from the topology change |
| Constraints | both | this project's Systems have **no** constraints (flexible water, 0.25 fs), so nothing needs promoting; if constraints are added for equilibration, keep every reactive bond flexible |
| Nonbonded cutoffs mm/qm | both | in periodic/PME runs the library's own tools use mm = qm = 1.0 nm (equal to the System PME cutoff); treat as a documented choice |
| alpha, H12 per leg | both | section 5 |

## 5. Why two barriers do not fix four parameters

Each leg is a 2x2 EVB Hamiltonian with two free numbers: the state shift alpha (sets the reaction free energy) and the coupling H12 (lowers the diabatic crossing; sets the barrier given the environment's reorganization). For one leg the two observables are its **reaction free energy and its barrier**. Two legs therefore need **four independent numbers** (two reaction free energies, two barriers) measured with the **same method, temperature, embedding, protonation and atom map**. Providing only the 19.35 and ~2 kcal/mol barriers leaves a two-dimensional family of (alpha, H12) pairs per leg. Because the EVB barrier comes from a *sampled* gap profile, calibration is iterative (adjust, sample, repeat), not algebraic. Pedro's 18.22 kcal/mol (overall, DFTB3/MM) and Knott's ~19.8 are different methods/paths and must not be mixed in. A shared I zero is required: leg 2's V_I and leg 1's V_I + alpha1 must be the same physical state energy; `scripts/two_leg_energy_algebra.py` encodes the bookkeeping (AEI = 0, TS3 at dG1-barrier, TS4 at dG1 + dG2-barrier; the overall height is **not** 19.35 + 2).

## 6. EVBOpenMM at `dedf301`: what I checked

* `run_mapping_fep_evb_profile` raises unless the system has exactly **two** states -> two separate two-state legs is the workable route.
* LJ mixing: the library offers `lj_combining='lorentz-berthelot'` (Amber). Your R/P Systems are ff14SB/TIP3P, so use it. (The OPLS adapter in other projects hard-codes geometric mixing.)
* Periodic/PME: the library enters periodic mode only inside its own solvation routine. For prebuilt solvated Systems it stays "nonperiodic" unless set, and it leaves a **2.0 nm default box** in the scaffold. A two-leg builder must set periodic/per-state-PME attributes and restore the real 9.613 nm box (I found and fixed both in the one-step Amber builder `build_amber_evb_scaffold.py` from the earlier work; it is the template, not reused blindly here).
* I did **not** implement the R/I and I/P adapters: their required inputs are not justified (section 1). Implementing against an unvalidated I would be the "force a barrier" shortcut the request prohibits.

## 7. Diagnostics worth knowing about the classical R/P

* **Starting forces:** 152,856 kJ/mol/nm in both states, from solvent. 976 contacts < 0.16 nm (973 water-water); 54% lie within 0.3 nm of a periodic cell face (18% expected if uniform), the rest at interior tile seams. This is the tiled-water-box seam signature of `Modeller.addSolvent` with a large box (`scripts/diagnose_solvent_overlaps.py`, `docs/solvent_overlap_diagnosis.json`). The 200-iteration bounded minimization removes most of it but is not converged.
* **Timestep/cost:** water is flexible with no constraints (0.25 fs). 200 steps took ~90 s on 1 CPU, so 1 ns would take weeks on CPU: equilibration needs a GPU (and, if you add rigid-water/H-bond constraints for equilibration, do not apply them to reactive O-H bonds).
* **Net-charge/protonation:** R/P are neutral with 10 Na+. In the earlier one-step project a propka screen predicted a very low pKa (3.4) for a doubly protonated His and flagged four acids with pKa 6.7-8.2; this project has different structures, so run propka on **its** states before fixing the I microstate.

## 8. Commands

Working now (from `EVB_MHPet`; needs `environment.yml`, plus `networkx biopython`):
```bash
python scripts/two_step_protocol.py --mode audit
python -m unittest discover -s tests -v
python scripts/two_step_protocol.py --mode prepare --run                      # classical R/P
python scripts/two_step_protocol.py --mode relax --state both --run           # bounded 200-iteration/0.05 ps check
python scripts/diagnose_path_candidate.py
python scripts/diagnose_solvent_overlaps.py runs/classical/solvated/R/start.pdb
python scripts/two_leg_inputs_check.py                                        # template -> lists everything missing (exit 2)
```
After the lab data arrive: copy `configs/two_leg_inputs.template.json` to `configs/two_leg_inputs.json`, fill every field with provenance, run `python scripts/two_leg_inputs_check.py configs/two_leg_inputs.json`
(bijective maps, equal particle counts, charge conservation, equal masses, declared reactive atoms = atoms whose nonbonded parameters differ). Only then build the two leg adapters, minimize/heat/equilibrate on a GPU, and run diagnostic mapping windows with independent replicas.

## 9. What you must obtain from the lab / what still needs calculations

1. **Full-enzyme TI2 geometry** (with chosen His/Asp proton microstate and justification), validated stationary point or PMF region. *(QM/MM or lab file)*
2. **TS3 and TS4 Cartesian coordinates** (or numerical PMF/path data). *(Pinto group or QM/MM)*
3. **Per-leg reaction free energies and barriers with uncertainty**, one method, temperature, embedding; the exact second (collapse) barrier is unverified (~2 kcal/mol only). *(author SI numerical data or recalculation)*
4. **QM scans** for Morse and soft-pair fits of each leg's reactive pairs. **The lab has none**, so they must be computed from scratch (the provisional I and the R/P states supply starting geometries and a QM-region definition), or the Morse/soft-pair terms must be sourced differently and labelled as such. *(new calculations)*
5. Decisions: pH/protonation policy and charge-fit (RESP) provenance for STM/STP/TPA. (Calcium is out of scope by your decision and is not an open item.)
6. Compute: GPU for equilibration and mapping-FEP windows with >= 3 independent replicas per leg.

Nothing in this folder claims a physical barrier, a validated I, or calibrated H12/alpha. The readiness gate (`--mode fep`) was left untouched and still refuses.

## 10. Provisional classical intermediate I (built this session)

`python scripts/build_provisional_I.py` (after `prepare`) produces a third classical state so that R / I / P exist as three consistent Systems. It is **not a validated TI2**.

How it was made and what was found:
* Microstate = option A: STM library unit (27 atoms, -2) + HIP486 (+1). Dry charge -10 e, equal to R and P; with R's identical 10 Na+ and solvent the solvated System is neutral (1e-6 e).
* `relay_path_candidate.pdb` has **no intra-residue bonds** for residue 183 and one missing peptide bond (CYS182-SMT183). Bonds were taken from R's residue by atom name plus the two defining C1-OH and OH-HH bonds, and the missing C-N bond was added by distance (all recorded in `docs/classical_run_summaries/assembly_audit.json`).
* The STM library names the Ser side chain C5/H10/H11, not CB/HB2/HB3; an explicit role mapping was added so the backbone-interface terms (including torsions across the peptide bond) use Amber classes instead of silently missing.
* **The path file is in a different coordinate frame from R** (centroid ~4.7 A away, 30.8 A RMS; 1.35 A RMS after a rigid fit): R's solvent could not be placed around it (first attempt blew up, E ~ 1e16). I therefore expressed I in R's frame: fitted the path's active-site shell (279 atoms, 0.955 A RMS) onto R, took the **path** coordinates only for the reacting residues (ligand unit incl. former water, His486, Asp450) and R's coordinates elsewhere (`scripts/make_I_in_R_frame.py`).
* Maps: R->I and I->P are bijections over all 84,829 particles (composed from the candidate identity map; masses aligned to R for 3 rounding differences). Consistency check (`docs/provisional_I_consistency.json`): 0 problems; net charges R/I/P 1e-6 / 1e-6 / -2e-6 e. In each leg **45 atoms** differ in nonbonded parameters (ligand unit, His486 charges HID<->HIP, and the reactive water in leg 1) — this is the reactive/charge-redistribution region a leg adapter must declare.
* Bounded relaxation (same protocol as R/P): E -676,924 -> -1,344,519 kJ/mol, max force 152,856 -> 1,669 kJ/mol/nm (same solvent-seam starting force as R/P, same 976 contacts), 0.05 ps finite. Not converged, not equilibrated.
* Geometry after classical relaxation (`docs/provisional_I_geometry.json`, A): C(acyl)-O(former water) 1.39 (was 1.87 in the snapshot; Pinto TI2 ~1.47), ester C-O 1.44, oxyanion C-O 1.35, O-H 1.00, His NE2-HE2 1.04. So the lab STM terms pull the snapshot to a tetrahedral-like geometry, 0.08 A short of Pinto's incoming C-O. This is a force-field geometry, not a QM-validated one.

### Can EVB be run now?

**No.** Having R, I and P as classical Systems is necessary but not sufficient. A mapping/FEP run additionally needs, per leg: reactive Morse terms (needs bond-dissociation energies/scans: none available), soft-pair parameters (defaults only), state-dependent exclusions, a QM/reactive region definition, and alpha/H12 fitted to a per-leg reaction free energy and barrier (not available). Running with placeholders would execute but any barrier it produced would be an artefact of the placeholders. What *can* be done next, clearly labelled provisional: build the two per-leg scaffolds with library-default soft-pair values and explicitly marked placeholder Morse terms to **test the pipeline and sampling code**, not to predict anything.

## 11. Literature Morse / soft-pair values and the two per-leg EVB scaffolds

> **Superseded in part by section 13:** the 3-pair scaffolds described here were built for the doubly protonated (HIP486) intermediate, which is not Pinto's TI2 microstate. They are archived in `docs/two_leg_scaffolds_optionA_HIP486/`. The current scaffolds have 5 pairs per leg and use the Pinto-matched intermediate.

**Are QM scans needed? No, not to build or run EVB.** The standard EVB protocol (Warshel; Kamerlin group) transfers the Morse and soft-pair terms of the reacting atoms from published sets, then calibrates only alpha and H12 on a reference reaction. EVBOpenMM's own tutorial derives Morse terms from a QM relaxed scan, but that is one route, not a requirement. QM *would* still improve confidence in the leg-2 terms below (analogues) and is the route to check the transferred values.

**Source** (opened and read, not recalled): Bauer, Janfalk Carlsson, Amrein, Dobritzsch, Widersten, Kamerlin, *Org. Biomol. Chem.* 2016, ESI `c6ob00060f1.pdf`, Tables S4, S5, S8 (DOI derived from the ESI id: 10.1039/C6OB00060F). It is a Q-style OPLS-AA EVB of exactly our leg-1 event: His-assisted attack of water on an **ester** intermediate forming the tetrahedral state (forming C-O(water), breaking O-H(water), forming N(His)-H). Full record with unit conversions: `configs/reactive_parameters_literature_v1.json` (validated by three unit tests).

| Leg | Pair | Morse (De kcal/mol, alpha 1/A, r0 A) | Soft pair A = Ci*Cj (kcal/mol), B = ai*aj (1/A) | Match |
|---|---|---|---|---|
| 1 R->I | C1-Ow (forming) | 80.0, 2.0, 1.38 (type 26) | 25,000, 4.76 (CO4 x OT3) | direct |
| 1 | Ow-Hw2 (breaking) | 245.8, 1.5, 0.9572 (type 28) | 3,000, 7.84 (OT3 x H) | direct |
| 1 | Hw2-NE2 (forming) | 284.7, 1.2, 1.01 (type 27) | 5,400, 7.00 (H x NA) | direct |
| 2 I->P | C1-O1 (breaking) | 80.0, 2.0, 1.41 (type 25) | 22,500, 3.40 (CO4 x OS) | **analogue only** (generic C-O Morse; the paper's ester C-O is harmonic) |
| 2 | O1-Hw2 (forming) | 245.8, 1.5, 0.9572 | 2,700, 5.60 (OS x H) | **analogue only** (water O-H used for Ser O-H) |
| 2 | Hw2-NE2 (breaking) | 284.7, 1.2, 1.01 | 5,400, 7.00 | direct (reverse of leg 1) |

Caveats: different enzyme and force field (transfer by atom-type analogy); the table header prints alpha in A^-2 but the Morse formula needs A^-1 (used as A^-1). **Not transferred:** their alpha_i (300-343 kcal/mol) and H_ij (44-50 kcal/mol) — tied to their OPLS charges and states.

**Built and checked** (`scripts/build_two_leg_scaffolds.py`, results in `docs/two_leg_scaffolds/`): one EVBOpenMM scaffold per leg (84,829 particles, 30 forces, Amber Lorentz-Berthelot, periodic per-state PME 1.0 nm, real 9.613 nm box, QM region 38 atoms).
* EVBOpenMM detected exactly **3 reactive pairs per leg from the bond graphs alone**, equal to the three I derived chemically from the geometry.
* Topology audits (`validate_diabat_topology`): **0 dropped bonds/angles, 0 missing 1-2/1-3 exclusions** in R, I and P (14,740-14,746 angles checked per state) — so the lab's extra force objects are seen.
* **Parity** (scaffold at a pure state vs the original state System at the same geometry): energies agree up to a constant of +5,470 kJ/mol that I traced to the System's long-range dispersion correction (-5,455.8 kJ/mol; removing it leaves +18.9 kJ/mol at R); forces agree to < 10 kJ/mol/nm except on the 3-4 reactive atoms where the Morse/soft-pair replacement is intended. The constant is state-independent, so it cancels in energy gaps (it matters only for pressure in NPT).
* **Gap sign probe** (no sampling): leg 1 gap V_I - V_R = +279 kcal/mol at the R geometry and -378 at the I geometry; leg 2 gap V_P - V_I = +471 at I and -210 at P. The correct diabat is lower at each end for both legs. The gaps are hundreds of kcal/mol because alpha is not included — i.e. alpha must be calibrated.

**Problems found and fixed on the way** (all would have broken a run): EVBOpenMM atom references must be unique, but the solvated PDB wraps residue numbers at 9999 (1,692 duplicate references) — the CIF files are used instead; EVBOpenMM forbids a shared residue name for chemically different species (His486 is HID in R/P, HIP in I), so renamed copies of the topology files are used (Systems untouched); in periodic PME mode a state's electrostatics is scaled by g = sqrt(lambda), which must be set with the mapping parameter; scaffold particle order follows the first state, so second-state coordinates must be permuted through the map.

### Can EVB be run now?

**The force fields are ready; the calibrated Hamiltonian and the samples are not.** Still required before any result can be used:
1. **alpha and H12 per leg.** Standard route: calibrate on a *reference reaction in water* and apply unchanged to the enzyme. For leg 1 the cited authors give an aqueous reference of dG-barrier 19.0 and dG-reaction +10.0 kcal/mol (derived from experimental ester-hydrolysis data); that needs a small solution model system with the same diabats (not built here). **No equivalent reference exists for leg 2.** Pinto's 19.35 (B3LYP/MM) is a comparison for the enzyme result, not a fitting target if the aqueous calibration is used.
2. **GPU equilibration** of R, I and P (here: only a 0.05 ps bounded check; EVB needs a 1 fs step; do not constrain reactive bonds). I is still the unvalidated provisional intermediate.
3. **Mapping windows per leg** (EVBOpenMM `run_mapping_fep_evb_profile`, 2-state), >= 3 independent replicas, overlap/convergence checks, then the shared-I energy alignment (`scripts/two_leg_energy_algebra.py`). I have **not** run any window.
4. Leg-2 analogue terms flagged above should be checked (QM scan or literature) before trusting leg 2.

Reproduce: `prepare` -> `build_provisional_I.py` -> `EVBOPENMM_SRC=<EVBOpenMM>/src python scripts/build_two_leg_scaffolds.py --leg 1` and `--leg 2` -> `check_scaffold_parity.py`, `scaffold_gap_probe.py`.

## 12. Targets verified from the article and SI (uploaded PDFs, read directly)

Record with page references and a status for every number: `reference/pinto2021_targets.json`. B3LYP/MM umbrella sampling, 303.15 K; each profile uses its own coordinate (xi3, xi4) and the authors level them on the tetrahedral intermediate.

| Quantity | Value | Status |
|---|---|---|
| Leg 1 barrier AEI -> TS3 | **19.35 +/- 0.15** kcal/mol | text (rate-limiting) |
| Leg 1 reaction free energy AEI -> TI2 | **~ +11.4** (range 11.2-11.6) | **read from Fig. 8** (not tabulated); reading uncertainty ~ +/-0.4 |
| Leg 2 barrier TI2 -> TS4 | **1.86 +/- 0.08** kcal/mol | text (replaces "approximately 2") |
| Leg 2 reaction free energy TI2 -> P | **~ -21.8** | derived: -10.46 minus leg 1 |
| Overall AEI -> P | **-10.46 +/- 0.04** | text |
| Implied levels vs AEI | TS3 19.35, TI2 ~11.4, TS4 ~13.2, P -10.46 | derived |
| Experimental estimate for this step | 15.71 | text (TST from the turnover number) |

How the figure was read: `scripts/digitise_pinto_fig8.py` calibrates the energy axis on the nine axis labels (residual 0.011 kcal/mol) and extracts the 65 data points. It reproduces the text where they overlap — TS3 - AEI 19.36 (text 19.35), P - AEI -10.23 (text -10.46), TS4 - TI2 1.69 (text 1.86), TS4 - P 23.1 (the handoff's "23-24 relative to final products") — so the ~+11.4 for TI2 is trustworthy to a few tenths of a kcal/mol, but it is still my reading of a plot, not the authors' number. My earlier inferred bound (10-17 kcal/mol) contained it. The TS4 apex lies 7 kcal/mol below TS3, so leg 1 is rate-limiting and **the barriers are not added** (the algebra test encodes this).

**What this changes**
1. **Both legs now have a barrier and a reaction free energy** from one method, with the shared I zero fixed by the authors' leveling — the missing per-leg targets of section 9 are available (leg 1: 19.35 / +11.4; leg 2: 1.86 / -21.8). Two calibration routes now exist: fit alpha/H12 to these enzyme profiles (then the same numbers are not an independent prediction), or the aqueous-reference route (leg 1 only). Leg 2's tiny barrier means its TI2 minimum is only ~1.9 kcal/mol deep: calibration there is delicate, and the authors themselves say both tetrahedral intermediates lie within B3LYP error.
2. **The intermediate microstate I built is not Pinto's.** Their TI2 has His528 neutral (water proton on N-epsilon) and **Asp492 protonated** (SI S31; SI Table S3: Asp492 Hirshfeld charge -0.80 -> -0.23, His528 +0.13 -> +0.23; main text pp. 10423 and 10425). My provisional I is "option A" (HIP486 + deprotonated Asp450). The Pinto-matched state is **option B (HIE486 + ASH450)**: HD1 moves from His ND1 to Asp OD2. Charge is conserved either way (active group -2 in all states), but option B adds relay pairs: **5 reactive pairs per leg** (leg 1 adds ND1-HD1 breaking and HD1-OD2 forming; leg 2 the reverse). At TS3 itself the ONIOM structure still has protonated His and un-protonated Asp, so the relay completes after the transition state. The two leg scaffolds I built (3 pairs, option A) are therefore valid for option A only. Literature Morse/soft-pair values for the Asp relay pairs would again be analogues.
3. **Provisional I geometry vs Pinto's TI2** (A): new C-O(hydroxyl) 1.39 (mine, classical relaxed) vs 1.47 +/- 0.04 (umbrella) / 1.47 (ONIOM); C-O(Ser ester) 1.44 vs 1.54 +/- 0.07 / 1.48; former C=O 1.35 vs 1.31 +/- 0.03 / 1.33. The classical STM terms give a tetrahedral geometry slightly tighter at the two C-O bonds that matter (0.08-0.10 A) — one more reason I stays provisional.
4. Other facts for the record: the authors used PDB 6QGA (not 6QZ4), AMBER99SB-ILDN/GAFF with RESP charges, calcium in the structure (excluded here by your decision), protonation by PROPKA at pH 7.0; Knott et al. (SCC-DFTB) give +2.6 +/- 0.07 for the deacylation reaction free energy, a different method that should not be mixed in.

**Recommended next step:** rebuild I as option B, regenerate the maps (the R His HD1 nucleus maps to the Asp ASH proton), rebuild the two scaffolds with 5 pairs each, re-run parity/gap checks, then calibrate alpha/H12 per leg against the targets above.

## 13. Pinto-matched intermediate (option B), five-pair scaffolds, and the calibration status

### What was built
* **Intermediate I = neutral HIE486 + protonated ASH450** (`scripts/make_I_optionB.py`, `scripts/build_provisional_I.py --microstate B`, now the default and tested end to end from scratch: the regenerated R->I and I->P maps are identical to those the scaffolds were built on). The His486 N-delta proton (R's HD1) moves to Asp450 OD2 (its hydrogen-bond partner, 1.62 A in the path snapshot vs 2.48 A for OD1). The moved proton is tracked as one nucleus: R His486 HD1 -> I Asp450 HD2 -> P His486 HD1 (`docs/provisional_I_consistency.json`).
* Dry charge -10 e in R, I and P; solvated I neutral (1e-6 e) with R's identical solvent and ions; 0 consistency problems; **53 atoms change nonbonded parameters per leg** (ligand unit, His486, Asp450, and the reactive water in leg 1).
* Bounded relaxation (same protocol as R and P): energy -676,743 -> -1,339,181 kJ/mol, max force 153,001 -> 1,919 kJ/mol/nm, 0.05 ps finite, **not equilibrated**. Relaxed geometry (A) vs Pinto's TI2 (`docs/provisional_I_geometry.json`):

| bond | this model | Pinto umbrella sampling | Pinto ONIOM |
|---|---|---|---|
| new C-O (hydroxyl) | 1.40 | 1.47 +/- 0.04 | 1.47 |
| C-O (Ser ester) | 1.44 | 1.54 +/- 0.07 | 1.48 |
| former C=O | 1.35 | 1.31 +/- 0.03 | 1.33 |
| Asp O-H / OD2...ND1 | 0.97 / 2.67 | (relay proton on Asp) | - |

### Scaffolds (`scripts/build_two_leg_scaffolds.py`, via the shared `scripts/evb_leg_common.py`; results in `docs/two_leg_scaffolds/`)
* EVBOpenMM detected **exactly five reactive pairs per leg** from the bond graphs alone, equal to the expected set: leg 1 C1-Ow, Ow-Hw2, Hw2-NE2, ND1-HD1, HD1-OD2; leg 2 C1-O1, O1-Hw2, Hw2-NE2, ND1-HD1, HD1-OD2.
* Topology audits: 0 dropped bonds/angles and 0 missing 1-2/1-3 exclusions in R, I and P.
* Parity with the original state Systems: constant offset +5,474.3 (R) / +5,469.7 (I) kJ/mol in leg 1 and +5,472.0 (I) / +5,472.2 (P) in leg 2 (the Systems' dispersion correction, state independent, cancels in gaps; matters only in NPT); forces differ only on 5-7 reactive atoms.
* Gap sign probe (no sampling, alpha/H12 not included): leg 1 +415 / -407 kcal/mol, leg 2 +550 / -353 kcal/mol at the starting/ending geometries; the correct diabat is lower at each end.
* Parameters: Morse and soft-pair values are still the literature set (relay pairs: the N-H Morse is the published imidazole N-H term; the carboxylic O-H is an **analogue**; both flagged in the record). The 5 pairs include 3 flagged analogues in leg 2 and 1 in leg 1.

### Calibration of alpha and H12 — NOT done, and why
Fitting needs sampled mapping windows. Measured cost here: **2.04 s per 1 fs MD step on one CPU thread** (1 ps = 34 min); a minimum protocol (21 windows x 20 ps) is ~9 CPU-days per leg per replica, and >= 3 replicas per leg are required. No value of alpha or H12 is reported because none has been computed; static estimates from the endpoint energies are meaningless (the snapshots differ by hundreds of kcal/mol in solvent arrangement alone).

Everything needed to do it on a GPU is in place:
1. **Equilibrate** R and I (leg 2 starts from I; P only for validation), >= 3 independent replicas each, with `scripts/equilibrate_state.py` (restrained minimisation, NVT heating 50 -> 303.15 K, 500 ps NPT; smoke-tested on CPU only). Keep reactive bonds flexible; EVB needs a 1 fs step.
2. **Sample** each leg and replica: `EVBOPENMM_SRC=<EVBOpenMM>/src python scripts/run_leg_mapping_fep.py --leg 1 --replica 1 --seed 101 --platform CUDA --start-geometry <equilibrated state-1 PDB> --equilibrated-start` (leg 2 starts from the equilibrated **I**). Defaults: 51 windows (spacing 0.02), 10 ps equilibration + 20 ps production per window, 303.15 K. The script refuses production runs from the bounded-relaxation structure, with < 41 windows, or with < 10 ps per window (see section 14 for why 21 windows is too few).
3. **Fit** with EVBOpenMM's own fitter, one fit per replica: `python scripts/fit_leg_alpha_h12.py --leg 1 runs/classical/leg1_R_I_fep/replica1 .../replica2 .../replica3`. Targets are read from `reference/pinto2021_targets.json` (leg 1: 19.35 / ~+11.4; leg 2: 1.86 / ~-21.8). It refuses < 3 replicas, < 41 windows and smoke records, and uses alpha bounds +/-500 kcal/mol (the library default +/-50 cannot contain the ~+/-400 kcal/mol gaps) and H12 in [0, 150].
4. **Check** that the per-replica fits agree (alpha and H12 within ~2 kcal/mol) before accepting them, then rebuild the scaffolds with the fitted values as metadata and run the validation windows.

Plumbing tested on the real systems (`docs/two_leg_scaffolds/smoke_leg*_run_summary.json`): both legs ran 2 windows x 8 steps in ~62 s with finite diabatic energies, and EVBOpenMM's `fit_evb_parameters` accepted the call (returning no barrier from 3 samples, as it should). **Not tested:** the fit script run through its own command line on real data (only the library call was tested), and any real sampling. Treat the first GPU run as a diagnostic.

### Caveats that carry forward
* The calibration target for leg 1's reaction free energy (~+11.4) is read from a figure (+/-0.4); leg 2's (~-21.8) is derived from it. Leg 2's 1.86 kcal/mol barrier over a ~2 kcal/mol deep minimum may make its fit poorly conditioned. The authors themselves say the tetrahedral intermediates are within B3LYP error.
* Fitting to the enzyme profile means those numbers are no longer an independent prediction. The alternative is the aqueous reference reaction (leg 1 only, 19.0 / +10.0 kcal/mol from the cited EVB source), which requires a separate solution model system that is not built.
* Rough GPU cost (an estimate, not measured): about 1.5 million steps per leg-replica (51 windows x 30 ps); at 0.02-0.2 s/step that is roughly 8-85 hours each, 6 leg-replicas for a first diagnostic.
* The intermediate is a classical, unvalidated state (bounded relaxation only); its geometry is 0.07-0.10 A short at the two C-O bonds that matter.

## 14. Readiness for a short diagnostic run and for long production runs

**Short diagnostic run (e.g. 51 windows x 10-30 ps per leg, 3 replicas): ready to attempt on a GPU, not yet a validated run.**
In place: the three classical Systems; both five-pair scaffolds with clean audits and parity; `equilibrate_state.py`; `run_leg_mapping_fep.py` (gated; it adopts an NPT-equilibrated box); `fit_leg_alpha_h12.py`; 21 tests.
Evidence gathered this session (all on 1 CPU thread, all tiny): both legs propagate finite dynamics at their end windows; a **stress test on leg 1 through lambda = 1.0, 0.9, 0.7, 0.5** (12 steps per window, consecutive windows as the library runs them) stayed finite, with the mean gap V_I - V_R falling +427, +345, +190, +18 kcal/mol (`docs/two_leg_scaffolds/stress_leg1_gaps.json`) — the gap closes near lambda = 0.5 with alpha = 0. Alpha and H12 are **not needed to sample** (a constant offset on one diabat does not change the configurations sampled at fixed lambda); they only enter the analysis and the fit, so sampling can precede calibration.

Not yet shown (each could end a run):
* **No equilibration has been run** (only an 8-step CPU smoke test of the script). All available structures are 0.05 ps relaxations.
* **The GPU path has never been run** (CUDA/OpenCL with the custom per-state PME and soft-pair forces); everything here ran on the CPU platform.
* **Stability over picoseconds** at intermediate lambda is unknown (12 steps is not evidence); leg 2 has no stress test; the Morse terms and 1 fs step are untested beyond that.
* **Window overlap.** The mean gap moves ~40 kcal/mol per 0.05 step in lambda, which probably exceeds what adjacent windows can bridge, so the driver now defaults to 51 windows and refuses fewer than 41. This is a heuristic: check overlap in the analysis and add windows where it fails.
* The fit script has not been run through its own command line on real data; the leg 2 fit may be poorly conditioned.

**Long production runs: not ready, and should not be started yet.** They should wait for: (1) the short diagnostic to show stable trajectories, window overlap and replica-consistent alpha/H12; (2) calibrated alpha and H12 per leg; (3) a decision on the calibration route (fit to the enzyme profile vs the aqueous reference); (4) checks that the equilibrated intermediate is a sensible minimum (geometry against the Pinto TI2 values; the classical I is 0.07-0.10 A short at the two key C-O bonds); (5) ideally a QM check of the intermediate and the leg 2 analogue parameters. "Long" in terms of cost is not the issue; validity is.

Suggested order on a GPU: `equilibrate_state.py` (R and I, 3 seeds each) -> `run_leg_mapping_fep.py` per leg and replica -> look at overlap/gap histograms -> `fit_leg_alpha_h12.py` -> only then consider longer sampling.

## 15. Validation work on the seven open items (2026-11-17)

Everything here was run on CPU; nothing needed or used a GPU. "Done" means done to the stated level, not that the model is validated.

### 1. Intermediate (`scripts/validate_intermediate_topology.py`, `relax_region_unrestrained.py`; `docs/intermediate_*.json`)
* Every residue has an integer net charge in R, I and P; only Asp450 (-1 -> 0 -> -1) and the ligand unit (-1 -> -2 -> -1) change, His486 stays 0 (HID/HIE/HID).
* Torsion coverage around the reacting region: the 4 unit-to-neighbour torsions without a force-field term are the same in R (acyl-Ser unit), I (STM) and P (a standard Ser), i.e. the repaired STM interface has an ordinary serine's coverage. Genuinely intermediate-specific gaps: 6 torsions around the new sp3-carbon/aryl bond (GAFF assigns no barrier), plus the usual ff14SB template differences between protonation variants.
* Geometry against the lab's DFT fragment (capped STM, charge -2, gas phase, B3LYP/6-31G(d,p), stationary point confirmed in `classical/02_STM.log.gz`) and Pinto's TI2 (A):

| | DFT fragment | Pinto umbrella / ONIOM | this model, bounded relaxation | this model, free region minimised |
|---|---|---|---|---|
| new C-OH | 1.459 | 1.47 +/- 0.04 / 1.47 | 1.393 | 1.400 |
| C-O (Ser ester) | 1.474 | 1.54 +/- 0.07 / 1.48 | 1.438 | 1.429 |
| C-O(-) | 1.329 | 1.31 +/- 0.03 / 1.33 | 1.344 | 1.310 |
| O(ester)-C-O(-) angle | 112.6 deg | 112 +/- 3 / 112 deg | 120.6 | 115.6 |

  The free minimisation (everything beyond 0.8 nm held; max force on free atoms 48 kJ/mol/nm) gives the same shortness as the restrained one, so the two single C-O bonds being 0.045-0.06 A short is intrinsic to the classical unit, not a restraint artefact.
* **Not done:** the HIE486/ASH450 choice is not tested by any calculation here (it rests on Pinto's text and charge table); no QM engine was available; propka was not rerun on this project's states; TS3/TS4 structures are absent.

### 2. Reactive parameters (`scripts/verify_literature_record.py`, `check_reactive_parameter_compatibility.py`; `docs/two_leg_scaffolds/*.compat.json`)
* A second, independent transcription of ESI Tables S5 and S8 agrees with the record on every value. In the source, Morse stiffness 2*De*alpha^2 equals its own OPLS harmonic k (ratios 1.000, 1.000, 1.000, 0.945): alpha was derived from the force field.
* Against our Amber/lab terms (read from the state Systems; stiffness ratio Morse/native, r0 Morse vs native in A): water O-H 1.00, 0.957/0.957; His N-H 0.94, 1.010/1.010; Asp O-H 1.00, 0.957/0.960; **forming C-O 1.01, 1.380 vs 1.423 (0.54 kcal/mol at the native length); ester C-O 1.04, 1.410 vs 1.432 (0.15 kcal/mol)**. The transferred terms are compatible in stiffness; the only material mismatch is the C-O equilibrium length (0.02-0.04 A). (My earlier expectation that they would be about twice as stiff was wrong.)
* Soft-pair conversions were checked from the built scaffolds: every stored (A, B) equals the literature value. ESI header misprints: alpha is printed in A^-2 and Ci in kcal/mol; the formulas require A^-1 and sqrt(kcal/mol) (so Ci*Cj is kcal/mol).
* **Flag:** the C1-O1 soft pair costs 4.6 kcal/mol at 2.5 A (3.4 at the product's 2.59 A), large against leg 2's 1.86 kcal/mol barrier: run a sensitivity test (scale A, or use the native r0) once sampling exists.
* **Not established:** that the three analogue terms (C1-O1, O1-Hw2, HD1-OD2) suit MHETase; they are compatible with the force field, not validated against QM or experiment.

### 3. Calibration targets (`scripts/verify_pinto_numbers.py`, `extract_pinto_si_curves.py`; `docs/pinto2021_verification.json`, `pinto2021_si_curves.json`)
* 25 of 25 text-stated numbers are found verbatim in the article/SI PDF text. The SI profile plots are vector graphics, read exactly: with the main-text settings (tolerance 0.0001, 4-10 ps) they reproduce the paper's **19.35 and -10.46 exactly** and give **leg 1 reaction +11.58, leg 2 reaction -22.04, leg 2 barrier 1.75** (text: 1.86 +/- 0.08). These replace the earlier +11.4 / -21.8 (an earlier extraction used too few axis labels and shifted xi4 by 0.4 kcal/mol).
* Sensitivity across the SI data blocks (4-10 ... 9-10 ps): leg 1 reaction 9.9-11.6 (std 0.67), TS3 18.6-19.4, leg 2 barrier 1.74-2.10, leg 2 reaction -22.0 to -21.5. Treat the targets as known to about +/-0.7 kcal/mol, not +/-0.15. A request for the authors' numerical profiles is drafted in `docs/author_data_request_draft.md` (not sent).

### 4. Stability and equilibration (partly done; the real work needs a GPU)
* Stress tests through lambda = 1.0, 0.9, 0.7, 0.5 (12 steps per window, unequilibrated, CPU) stayed finite for **both** legs. Mean gap V2 - V1 (kcal/mol): leg 1 +427, +345, +190, +18; leg 2 +564, +508, +306, -14. This shows the windows start without blowing up; it says nothing about stability over picoseconds.
* The 0.05 ps relaxation structures still carry raw forces of order 10^3 kJ/mol/nm (they are hot, short MD snapshots). The unrestrained local minimisation converges cleanly (48 kJ/mol/nm), so the force field is not the obstacle. **Equilibration (heating, NPT, >= 3 seeds) is still to be run on a GPU.**

### 5. Sampling diagnostics (`scripts/analyze_mapping_sampling.py`; `tests/test_sampling_analysis.py`)
Full MBAR on all windows (the mapping potentials are linear in the two stored diabatic energies): per-window effective samples, adjacent-window overlap, forward/backward/BAR free energies, replica spread, with flags (overlap < 0.03, effective samples < 50, |forward - backward| > 1 kcal/mol, replica spread > 1 kcal/mol; rules of thumb, not validated criteria). Tested on a model with an exact answer: it recovers the free energy, passes a fine schedule, flags a coarse one, and responds to autocorrelation. The tests caught and fixed a sign error in my forward estimator. **No real sampling exists yet.**

### 6. Calibration route (`docs/CALIBRATION_ROUTE_DECISION.md`, `reference/pinto2021_deletion_tests.json`)
Decision still yours. Recommendation: Route A (fit the enzyme profile) with independent tests on Pinto's residue-deletion effects (Arg229 +3.6, Glu230 -2.3, His488 -2.4, Ala493 -3.3, Ser491 +2.2; sign and rank only). The residue numbering (ours = Pinto - 42) was verified for 14 residues.

### 7. Combined analysis (`scripts/shared_intermediate_check.py`, `dispersion_correction_by_state.py`, `assemble_two_leg_profile.py`)
* **Shared intermediate:** the same structure gets slightly different energies in the two legs because each treats different bonds as reactive: V_I(leg 1) - V_I(leg 2) = -0.64 kcal/mol (bounded-relaxed I) and -0.36 (freely relaxed I): geometry dependent, about 20-30 % of leg 2's barrier. It must be evaluated over equilibrated I snapshots and carried into the combined profile (`--shared-offset-kcal`).
* **Dispersion:** the long-range correction differs between states by 0.027 (R-I) and -0.005 (I-P) kcal/mol: negligible for gaps; only absolute energies and constant-pressure runs are affected.
* `assemble_two_leg_profile.py` levels leg 2 on leg 1 at I, propagates replica spread in quadrature, reports the apparent barrier (barriers are not added) and refuses failed fits; tested on synthetic fits. Its output reproduces the targets by construction when the fits succeed.

### What remains, by who can do it
* **GPU needed:** equilibration; real mapping sampling with >= 3 replicas per leg; overlap/effective-sampling/forward-reverse checks; the alpha/H12 fits; the soft-pair and Morse sensitivity tests; the residue-deletion tests.
* **You decide:** the calibration route; whether to send the author request; whether to accept the classical unit's ~0.05 A short C-O bonds or refit those two lab r0 values to the DFT lengths (1.459, 1.474).
* **Needs a QM engine or the authors' data:** a calculation-based check of the HIE486/ASH450 microstate in the enzyme; validation of the three analogue Morse terms; the authors' numerical profiles.
* **Open and small:** propka on this project's states; the original `--mode fep` gate still refuses by design; `MANIFEST.json` not regenerated.

## 16. The two legs now share one intermediate Hamiltonian (to 0.17 +/- 0.09 kcal/mol); paper-verification provenance (2026-11-17)

### Intermediate Hamiltonian mismatch: cause, fix, result
* **Cause.** The intermediate I is a diabat in both legs, but each leg treats different bonds as reactive. Leg 1 puts a Morse term on C1-Ow and leaves C1-O1 native; leg 2 does the opposite. The as-published Morse equilibrium lengths (1.380 and 1.410 A) differ from the lab force field's (1.423 and 1.432 A), so the same structure got different energies. A hand estimate at the bounded-relaxed geometry (about -0.45 kcal/mol) accounted for most of the measured -0.64.
* **Fix (a method-faithful transfer, not a re-fit).** Keep the literature De; take r0 and the curvature (alpha = sqrt(k_native / 2De)) from the Amber/lab force field for the same bond. This is the recipe the source itself used to derive its alpha from its own force field (checked in `scripts/verify_literature_record.py`). Record: `configs/reactive_parameters_native_consistent_v1.json` (now the **default**; the as-published set stays selectable with `--params configs/reactive_parameters_literature_v1.json`). Only the C-O terms move materially (r0 1.380 -> 1.423 and 1.410 -> 1.432 A; alpha 2.00 -> 1.99 and 2.00 -> 1.96); O-H/N-H move by 0.003 A or ~3 % in alpha. Soft-pair values are unchanged.
* **Result** (both legs rebuilt; 5 pairs each; `docs/two_leg_scaffolds/*_native.*`):

| V_I(leg 1) - V_I(leg 2), kcal/mol | as published | native-consistent |
|---|---|---|
| bounded-relaxed I | -0.641 | -0.161 |
| freely relaxed reacting region | -0.364 | -0.188 |
| thermal-scale ensemble (16 structures, atoms within 0.6 nm displaced by 0.002 nm per coordinate, bond spread ~0.03 A) | mean -0.66, sd 0.74, max 1.76 | **mean -0.17, sd 0.09, max 0.30** |

  An earlier ensemble with 0.01 nm displacements distorted bonds by ~0.14 A (about 4.5 x thermal) and is not used. Other effects of the change: the largest force difference from the native force field at the intermediate fell from 1,117 to 109 kJ/mol/nm (leg 1) and from 513 to 40 (leg 2); all five Morse terms per leg now equal the native terms (equal r0, stiffness ratio 1.00, zero energy at the native length); soft-pair units still verify; gap-sign checks pass (leg 1 +418/-418, leg 2 +559/-356 kcal/mol).
* **What is not removed.** A residual of -0.17 +/- 0.09 kcal/mol remains. I did not decompose it; the likely source is soft-pair versus native LJ/Coulomb on pairs that are reactive in only one leg. It is 9 % of leg 2's barrier and well below the +/-0.7 kcal/mol uncertainty of the targets, but it is carried rather than ignored: `assemble_two_leg_profile.py --shared-offset-kcal d` with d = <V_I(leg 1) - V_I(leg 2)>. Perturbation theory gives G1(I) - G2(I) = d, so measured from the leg-1 intermediate every leg-2 level shifts by **-d** (a sign error in my first version of the assembly script, which I fixed with a test that now pins the sign). The value above is a static estimate over a local displacement ensemble: recompute it on the equilibrated I structures (`shared_intermediate_check.py equilibrated.pdb ...`) and, ideally, by free-energy perturbation over the sampled I-window configurations (needs saved frames).
* **Consequences for what was reported earlier.** Sections 11-15 and `docs/two_leg_scaffolds/*_scaffold.*` describe the as-published (literature) scaffolds; `*_native.*` are the current default. Parity offsets, gaps and stress tests quoted earlier were measured on the as-published set; the native-consistent set passes the same checks, but the 12-step stress tests were not repeated for it.

### Paper-verification provenance
* The reports (`docs/pinto2021_verification.json`, `pinto2021_si_curves.json`, `pinto2021_fig8_digitised.json`) now embed the SHA-256, size and page count of the PDF they were computed from, and whether it equals the file recorded in `reference/source_pdf_hashes.json`. The publisher PDFs cannot be redistributed in this bundle (the main PDF also carries a per-download watermark, so another download has different bytes: a mismatch does not invalidate a check, a match proves the identical file).
* To re-verify independently: `python scripts/run_paper_verification.py --main <article.pdf> --si <si.pdf> [--esi <c6ob00060f1.pdf>]` re-runs the 25 text-claim checks, the exact SI curve extraction (must reproduce 19.35 and -10.46), the Fig. 8 digitisation and the literature-record check, and writes `docs/paper_verification_summary.json`. Against the article and SI files supplied in this session it passes all steps (`PINTO_MAIN_PDF`/`PINTO_SI_PDF` enable the same test in the suite).
* **Still unconfirmed against a file: the Bauer et al. ESI (Morse and soft-pair tables).** I do not have the ESI PDF in my sandbox. Its tables were read from fetched text twice (two fetches agree) and the check now has a `--esi` mode that parses the tables from the PDF; that parser is tested on a synthetic PDF with the same layout (it accepts a matching copy and rejects one altered value). That shows the parser works, not that the real ESI matches. **Please supply `c6ob00060f1.pdf` (free from https://www.rsc.org/suppdata/c6/ob/c6ob00060f/c6ob00060f1.pdf) and run the command above.**

### Still pending (unchanged)
GPU equilibration of R and I (>= 3 seeds), independent mapping sampling (>= 3 replicas per leg, adequate overlap, forward/reverse consistency), alpha/H12 calibration and the calibration-route decision, the independent residue-deletion tests, a QM check of the HIE486/ASH450 microstate and of the analogue Morse terms, and verification of the ESI tables against the PDF.
