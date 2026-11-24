# Two Step EVB Model of MHETase Deacylation

MHETase completes one stage of PET breakdown by hydrolysing MHET to terephthalic acid (TPA) and ethylene glycol. This project will use OpenMM and EVBOpenMM to model the two elementary events proposed for MHETase deacylation: water attack to form the tetrahedral intermediate, followed by collapse of that intermediate and release of TPA. The three-week work will focus on wild-type enzyme.

The reactant, intermediate and product systems, two EVB scaffolds, atom maps and analysis tools have been prepared. The TI2 structure, transferred reactive parameters, shared-intermediate energy convention, GPU stability and sampling still need validation before a physical profile can be reported.

Updated 24 November 2026 against GitHub main at a8d6dc0, with the running state and results reported from the local sessions of 23 and 24 November. The present deliverable is a reproducible wild-type MHETase diagnostic workflow. Preliminary single-replica enzyme-target scans are available; no validated activation barrier or converged two-step free-energy profile has been obtained. Step 1 replica 3, the first run with a denser window schedule, finished on 24 November and still fails the sampling check, so no valid step 1 profile exists yet (see Step 1 sampling problem).

## Project overview: what has been done and where it stands

### The question

Can a two-step empirical valence bond (EVB) model, run in OpenMM with EVBOpenMM, reproduce the QM/MM free-energy profile that Pinto et al. (2021) report for MHETase deacylation of the wild-type enzyme? Step 1 is water attack on the acyl-enzyme (AEI) to form the tetrahedral intermediate TI2. Step 2 is collapse of TI2 to the products. The comparison targets are a barrier of 19.35 and a reaction free energy of +11.58 kcal/mol for step 1, and 1.86 and −22.04 kcal/mol for step 2.

### What has been built

- Three solvated systems for the reactant (AEI), the intermediate (TI2, still provisional) and the product, each with 84,829 particles and ten Na+ ions, joined by bijective atom maps.
- Two EVB scaffolds, one per step, each with five reactive pairs and 38 atoms in the reactive region. 45 software tests pass; they check bookkeeping, not chemistry.
- Sampling and analysis tools: a mapping-potential free-energy sampler (41 λ windows from 1 to 0, 10 ps per window, 303.15 K, GPU), a window-quality check, an α/H12 fitter that only accepts continuous profiles, and a plotting convention that sets the reactant minimum to zero.

### What the runs have shown

- Step 2 works. Replica 1 gives a continuous profile with α = −77.5 and H12 = 102 kcal/mol, barrier 1.99 and reaction free energy −21.88 kcal/mol. These match the targets, but α and H12 were fitted to those targets, so this is a calibration and not a prediction. It comes from a single replica.
- Step 1 does not work yet. The sampled energy gap has a hole between about +105 and +326 kcal/mol, so no continuous profile and no barrier can be read. The trajectory of replica 3 shows why: the reacting water is 16 to 21 Å from the substrate carbon at λ ≥ 0.72 and enters the active site at the flip. The reactant ensemble does not contain the water in position for attack. Replica 1 shows the same jump.
- The two steps use different α and H12 values, fitted per step on wild type only. Mutants will later reuse the wild-type values unchanged.

### What blocks a result

- Step 1 reactant ensemble, described in detail below: the reacting water drifts away from the active site in the reactant state, so the early windows sample the wrong ensemble. More windows or longer windows do not repair this.
- Model questions not yet closed: the TI2 geometry and protonation, the transferred reactive terms, the shared-intermediate energy convention, and a dispersion difference of about 3.3 kcal/mol at the step 2 endpoints.
- Replicas: step 1 has two completed replicas (1 and 3) and step 2 has one, and none passes the full set of checks. The target is three accepted replicas per step.

### What happens next

1. Keep the reacting water in the reactive pocket in the reactant state (flat-bottom distance restraint on C1–Ow, identical in both states), re-equilibrate the reactant, and rerun step 1.
2. Check on the new replicas that C1–Ow stays near 3 to 4 Å at λ = 1 and that the window check passes, then refit α and H12 on wild type.
3. Replicate step 2 with further replicas, then fit α and H12 on wild type from accepted replicas only.

## Progress at a glance

| Work package | Current status | Evidence or next requirement |
|---|---|---|
| R/I/P systems and atom maps | Built; TI2 provisional | 84,829 particles/state, ten Na+; charges and mapped masses checked; TI2 geometry and protonation need review |
| Two EVB steps and reactive terms | Scaffolds rebuild | Five reactive pairs per step; transferred terms and shared-I energy convention remain provisional |
| Source verification | Supplied Pinto and Pedro main articles checked | Mechanism figures, Pinto main-text energies and Pedro methods checked directly; SI/parameter-table and file-level validation remain separate |
| Experimental Morse variant | Opt-in scaffold construction only | Native bond lengths and curvature; not validated as a common TI2 potential or as a sampling model |
| Software checks | Passed for tested paths | 45 tests passed, one real-PDF test skipped; CPU mapping smoke checks and synthetic analysis tests; none establishes a physical barrier |
| CUDA execution and endpoint equilibration | New run logs available | Both steps report a completed first CUDA mapping replica; R and I equilibration logs write replica-1 and replica-2 outputs. Full trajectories, density/temperature series and geometry stability still need review |
| Independent FEP sampling | First replica completed for each step; step 1 replica 3 completed on 24 November | 41 windows, 10 ps production/window. Step 1 replica 3 (dense windows) fails the window check; the trajectory shows the reacting water 16 to 21 Å from the substrate at the high-gap windows. At least three acceptable independent replicas per step remain required |
| Reference and parameter fitting | Step 2 continuous; step 1 has no valid profile | Step 1 is disconnected on replica 1 and fails the window check on replica 3, so the fitter is expected to report no valid α/H12 pair; step 2 is continuous. Multi-replica fitting and parameter validation remain incomplete |
| Combined two-step profile | Not validated | Resolve common TI2 Hamiltonian; validate profile assembly and uncertainty |

## Mechanism and parameter sources used in this project

The reaction mechanism follows Pinto et al. (2021): AEI → TS3 → TI2 → TS4 → products. The present calculations cover the two deacylation events, starting from the acyl-enzyme; they do not resimulate the preceding acylation or release of ethylene glycol. Pinto supplies the mechanistic reference and the two event-specific QM/MM comparison targets.

The starting charges and classical parameterization are the inputs supplied by Pedro/the laboratory. Their stored files include classical/STP.lib, STM.lib and TPA.lib, the corresponding .frcmod files, and the Gaussian geometry/charge calculation inputs and compressed logs. Amber libraries contain atom types, partial charges and connectivity; .frcmod files supply supplementary force-field terms. The copy/checksum trail is in docs/input_provenance.json. This attribution follows the supplied laboratory provenance; it does not assert that every stored value is tabulated in Pedro's published article or has been independently rederived here.

The two-step EVB model is therefore built using Pinto's reaction pathway and Pedro's supplied classical charges/parameterization. Additional TI2 construction, reactive Morse/soft-pair terms and α/H12 calibration are separate modeling work. The transferred reactive terms currently cite Bauer et al. (2016) and remain provisional for MHETase; they must not be attributed to Pedro's charge calculations. Pedro/Platero-Rochart's distinct overall DFTB3/MM barrier is a contextual comparison, not the pair of Pinto deacylation targets.

## Latest execution progress and evidence

The latest repository contains execution logs in EVB_MHPet_run/. This update reports what those committed logs show; the calculations were not rerun during this document update. The ignored runs/ directory and its raw records/trajectories are not available through GitHub, so completion statements below are log evidence rather than an independent audit of the underlying data.

- s1.log records staged minimization, heating and NPT stages for R replicas 1 and 2, then writes runs/classical/eq/R_rep1 and R_rep2. The final reported densities are 1.0382 and 1.0346 g/cm³. s2.log similarly records I equilibration and writes I_rep1 and I_rep2. These stage summaries do not establish equilibration or geometry stability by themselves.
- sample_rep1.log reports step 1, replica 1 complete, with CUDA, seed 101 and equilibration seed 11. sample2_rep1.log reports step 2, replica 1 complete, also using CUDA. Both report 41 windows, 5,000 equilibration and 40,000 production steps per window at 0.25 fs, 303.15 K and sampling every 10 steps: 1.25 ps equilibration and 10 ps production per window, or 410 ps production per step for the completed replica. Each summary contains 41 window records; this is not a count of individual saved frames.
- The reported sampling wall times are 206,869.1 s for step 1 and 206,086.4 s for step 2 (about 57.5 and 57.2 hours). These are elapsed times for the logged jobs, not a general throughput prediction; hardware contention and other conditions were not established.
- sample_rep2.log and sample2_rep2.log currently contain initialization messages without a completion summary. Their absence does not prove that the jobs stopped; it means their completion cannot be confirmed from the committed logs. No third completed replica, accepted overlap/decorrelation analysis or validated combined profile is demonstrated by these logs. The separately committed single-replica α/H12 scans are reported in the initial-results section.
- Running state on 23 November 2026, reported by the operator and not visible in committed logs: step 1 replica 2 and step 2 replica 2 were paused, not stopped, so that the GPU could serve a new step 1 replica 3 alone. Replica 3 uses 41 windows with nine extra windows between λ = 0.725 and 0.70 (0.7225 to 0.7025 in steps of 0.0025), 2,000 equilibration and 40,000 production steps per window (1,722,000 steps in total), seed 301, starting from the equilibrated R replica 1 structure. At 23:47 on 23 November it had completed 1,509,000 of 1,722,000 steps (87.6%), at about 40 steps/s since 19:42, so it is expected to finish at about 01:15 on 24 November. The committed sample_rep3.log contains only the initialization lines. Replica 3 then finished, and the window check on its records reported WARN (see Step 1 sampling problem). Replica 2 of step 1 uses the old uniform schedule and is not to be resumed.
- Measured throughput on the one GPU: 50 steps/s for a single replica alone, 25 steps/s each with two jobs sharing it (about 50 in total) and about 9 steps/s each with four jobs (about 36 in total). Concurrent replicas therefore add no throughput, which is consistent with the long logged wall times of the first replicas.

The README and run guides now document installation, bundled EVBOpenMM, CUDA checks, both reaction steps, longer-run arguments, DCD/energy output locations and the remaining scientific gates. Matplotlib has been added to environment.yml for plotting. The actual logged 41-window runs are shorter than the documented default of 51 windows with 2.5/20 ps equilibration/production per window; neither schedule guarantees convergence.

## Project location and reproducibility

The active project is EVB_MHPet_run/ in ND7996/EVB_MHETase. The proposal source is EVB_MHPet_run/proposal/PROPOSAL.md and the Word document is EVB_MHPet_run/proposal/MHETase_project_proposal_two_step_deacylation.docx. On Windows these are under D:\MHETase\EVB_MHPet_run\proposal\; on the laptop they are under /home/hp/nayanika/github/EVB_MHETase/EVB_MHPet_run/proposal/. The old/ directory is an archive.

Run commands from EVB_MHPet_run/, not from runs/. Scripts use runs/classical/ for local calculations; top-level solvated/ and evb_inputs/ uploads are not their default runtime paths. Restore checksummed inputs from structures/ into the expected layout for a fresh calculation. Keep existing calculation folders and back up runs/ separately, because Git ignores it. The run instructions are in README.md and RUN_ON_GPU.md.

## The two chemical changes

![Editable pathway: acyl-enzyme and water, tetrahedral intermediate, and released TPA](../docs/two_step_project_flowchart.png)

Figure 1. Water attacks the MHET-derived group attached to serine, forming a tetrahedral intermediate. Its collapse releases TPA and restores the catalytic serine. The intermediate is a provisional model state, not a validated transition state.


## Background and previous studies

PETase can release MHET from PET, and MHETase hydrolyses MHET to TPA and ethylene glycol. During deacylation, water must approach the acyl-enzyme, the Ser–acyl bond must break, and the catalytic serine must be restored. The proposed relay involves His and Asp, so the transferred hydrogens and their timing matter as much as the heavy-atom bond changes.

Pinto et al. used B3LYP/MM umbrella sampling to describe two events within deacylation: water attack forms the tetrahedral intermediate TI2, then TI2 collapses and releases TPA. Knott et al. did not find a metastable tetrahedral basin on their QM/MM minimum-free-energy path. Platero-Rochart et al. studied deacylation with steered DFTB3/MM dynamics. Their 39-atom QM region included the Ser225–TPA acyl group, the His528 and Asp492 side chains, and the nearest water. They steered the water oxygen toward the acyl carbon while increasing the distance between that carbon and the Ser225 oxygen, then used Jarzynski averaging of the pulling work to estimate one overall barrier of 18.22 kcal/mol. They did not report separate activation barriers for water attack and TI2 collapse, and did not identify a tetrahedral intermediate along their global path. The heavy-atom pulling coordinates do not by themselves determine the timing of proton transfer or establish whether a pathway is concerted or stepwise. This project follows Pinto et al. for the two event-specific references and treats Platero-Rochart et al.'s value as an overall comparison only; 18.22 kcal/mol is not assigned to either event and is not used as an EVB parameter.

In the Platero-Rochart structure analysis, His528 is proposed to activate water, with Asp492 supporting the histidine. The study also discusses oxyanion-region contacts near Gly132 and Glu226, a possible water contact from Ser131, TPA positioning by Arg411 and Ser416, and aromatic packing near Trp397 and Phe495. These are structural interpretations from that study, not proof of each residue’s catalytic contribution. The catalytic residues map to Ser183, His486 and Asp450 in the current local numbering; check the structure-specific numbering before selecting any surrounding residues.

Wild type is the starting point for this three-week project. S131G, E226T and F495I are useful mechanistic follow-ups from Knott et al.; reported BHET-pocket variants and DuraMHETase address substrate scope or stability instead. None is included in the present EVB calculations. Steady-state activity changes also cannot be translated directly into barrier shifts.

## Objective and reaction mechanism

We follow Pinto et al., “Reaction Mechanism of MHETase, a PET Degrading Enzyme,” ACS Catalysis 2021, DOI https://doi.org/10.1021/acscatal.1c02444. Supporting information: https://ndownloader.figshare.com/files/29066110. Published inputs: https://ndownloader.figshare.com/files/29066113. The separate Pedro/Platero-Rochart study is https://doi.org/10.1021/acs.jcim.3c00772; its overall DFTB3/MM result is not a second elementary-step target from Pinto.

The modeled sequence is AEI (R) → TS3 → TI2 (I) → TS4 → products (P), entirely within deacylation. Local Ser183/His486/Asp450 correspond to paper Ser225/His528/Asp492. In step 1, the attacking water oxygen forms a bond to the acyl carbon. One water proton (Hw2 in the current map) moves to His NE2, while the His ND1 proton (HD1) moves to Asp OD2. The provisional TI2 microstate is HIE486/ASH450. In step 2, the acyl–Ser O1 bond breaks; Hw2 moves from His NE2 to Ser O1, and HD1 returns from Asp OD2 to His ND1. TI2 is a provisional model state that needs structural and energetic validation; the literature does not establish that it is a long-lived basin in every proposed pathway.

## Mechanisms in the supplied original articles

![Pinto et al. Figure 3: proposed MHETase catalytic mechanism](../docs/paper_mechanisms/pinto2021_figure3.png)

Published mechanism: Pinto et al., ACS Catalysis 2021, Figure 3, p. 10418, DOI https://doi.org/10.1021/acscatal.1c02444. Rendered from the supplied article; the figure includes the full catalytic cycle. This EVB project selects the deacylation branch starting at AEI, through TI2, to P. The preceding acylation/TI1 branch is shown for chemical context and is outside the current calculations.

![Platero-Rochart et al. Scheme 1: MHETase deacylation](../docs/paper_mechanisms/platero2023_scheme1.png)

Published comparison mechanism: Platero-Rochart et al., Journal of Chemical Information and Modeling 2023, Scheme 1, p. 4625, DOI https://doi.org/10.1021/acs.jcim.3c00772. Rendered from the supplied article. Its depiction of deacylation does not supply separate Pinto TS3/TI2/TS4 free-energy targets. The current two-step EVB model follows Pinto's resolved pathway.

The supplied Pinto main text directly confirms the 19.35 ± 0.15 kcal/mol deacylation barrier (p. 10422), TI2 depth of 1.86 ± 0.08 kcal/mol relative to TS4 (p. 10422), and overall −10.46 ± 0.04 kcal/mol deacylation free energy (p. 10423). It also states that His528 Nδ is deprotonated by Asp492 in TI2. These main-text checks support the stated relay, but do not independently validate the constructed intermediate coordinates or every SI assignment. The approximately +11.36 kcal/mol TI2 level remains a figure-derived value with reading uncertainty.

Pedro/Platero-Rochart's methods (p. 4624) specify ff19SB for protein residues, GAFF/AMBER types for Ser225(TPA), and RESP charges at RHF/6-31G** using Gaussian/Antechamber. These published settings document the source approach; identity of every supplied laboratory charge/parameter value still requires the file-level provenance and audit. Their 39-atom, net −2 QM region and DFTB3/MM steered dynamics differ from this EVB model. RC1 shortens Ow–C1 and RC2 lengthens the Ser O–C1 bond. They generated 1,500 pulling trajectories and reported 18.22 kcal/mol using Jarzynski-based analysis (p. 4627); this is a distinct reference calculation, not a measured output or calibration of the current EVB simulations.

## Step 1: water activation and attack, AEI → TS3 → TI2

At the start, the MHET-derived acyl carbon C1 is covalently attached to catalytic Ser183 Oγ (O1; Ser225 in Pinto). The attacking water supplies oxygen Ow and the tracked proton Hw2. His486 and Asp450 correspond to Pinto's His528 and Asp492.

Along the modeled first event, Ow approaches C1 and forms the C1–Ow bond. The carbonyl region becomes tetrahedral, with an oxyanion-like response at O2. Hw2 moves from water Ow to histidine NE2. In the represented proton relay, His ND1 loses HD1 to Asp OD2. The resulting model intermediate uses HIE486 and ASH450: histidine bears its NE2 proton, and Asp is protonated. The Ser O1–C1 bond remains intact. These descriptions specify endpoint bond/proton bookkeeping; the current data do not resolve the precise timing of each transfer along the sampled path.

TS3 denotes the first transition-state region in Pinto's numbering, not a separately supplied TS structure. Pinto's reported first local barrier is 19.35 ± 0.15 kcal/mol from AEI. The provisional TI2 structure and protonation assignment require validation against the reference chemistry and enzyme environment.

## Step 2: intermediate collapse, TI2 → TS4 → products

The tetrahedral intermediate collapses and the C1–O1 bond to serine breaks. Carbonyl character is restored in the product carboxyl group. Ow remains part of the TPA-derived product, while Hw2 moves from His NE2 to Ser O1, restoring the serine hydroxyl. The tracked HD1 proton returns from Asp OD2 to His ND1, restoring the modeled His/Asp protonation pattern. Product TPA is no longer covalently bound to serine; the endpoint description alone does not demonstrate its diffusion out of the active site.

TS4 is the second transition-state region. The reported 1.86 ± 0.08 kcal/mol barrier is local to TI2, not measured from AEI. In the supplied reference transcription, TI2 lies about +11.36 kcal/mol above AEI (figure reading), so TS4 lies about +13.22 kcal/mol on that common reference. This energy-level arithmetic is a literature comparison, not an assembled result of the current EVB simulations. Neither a TS3 nor a TS4 coordinate set is currently supplied.

## Reactive atom map

The table gives the reactive atom identities used by the current two-step scaffold. O2 is included because its carbonyl/oxyanion response is part of the chemistry, although it is not one of the five explicit Morse pairs listed for either step. Confirm these labels against the coordinate map before fitting.

| Atom label | Role | Reactant to TI2 (step 1) | TI2 to product (step 2) |
|---|---|---|---|
| C1 | TPA-derived acyl carbon | Forms C1–Ow as water attacks; enters tetrahedral geometry | C1–O1 breaks; product carbonyl connectivity is restored |
| O1 | Ser183 Oγ (paper Ser225) | Remains bonded to C1 | C1–O1 breaks; O1 receives Hw2 and regenerates Ser–OH |
| Ow | Attacking-water oxygen | Forms C1–Ow and loses Hw2 to His NE2 | Remains attached to C1 in released TPA |
| Hw2 | Transferred water proton | Moves from Ow to His486 NE2 | Moves from His NE2 to Ser O1 |
| His486 NE2 | Water-facing imidazole N (paper His528) | Accepts Hw2 | Donates Hw2 to O1 |
| His486 ND1 / HD1 | Second catalytic His N and its proton | ND1–HD1 breaks; HD1 moves to Asp450 OD2 | HD1 returns from Asp OD2 and reforms ND1–HD1 |
| Asp450 OD2 | Catalytic Asp oxygen (paper Asp492) | Accepts HD1 | Donates HD1 back to His ND1 |
| O2 | Acyl carbonyl oxygen | Bond order and charge respond as the tetrahedral/oxyanion region forms | Carbonyl character is restored during collapse |

![Two-step MHETase deacylation scheme](../docs/two_step_mechanism.png)

Figure 2. Pinto-based two-step deacylation: AEI → TS3 → TI2 → TS4 → products. Starting classical charges and parameters are supplied by Pedro/the laboratory; the constructed TI2 and added EVB terms remain subject to validation. This is a project mechanism schematic, not a reproduced paper figure or a calculated free-energy profile.


## Initial EVB results: step 1 and step 2

### Barrier comparison: preliminary OpenMM results and literature

All energies below are in kcal/mol. The OpenMM/EVBOpenMM numbers are single-replica enzyme-target scan outputs, not independently predicted or converged barriers. Their close agreement with Pinto is partly imposed by scanning α/H12 against those same targets.

| Quantity and energy reference | Current OpenMM/EVBOpenMM | Pinto et al. (2021), B3LYP/MM | Pedro/Platero-Rochart et al. (2023), DFTB3/MM |
|---|---|---|---|
| Step 1: AEI → TS3, barrier relative to AEI | 19.375 (about 19.37); disconnected profile, unresolved internal bins; unreliable for physical interpretation | 19.35 ± 0.15 | No separate step-1 barrier reported |
| Step 2: TI2 → TS4, local barrier relative to TI2 | 1.985 (about 1.99); continuous displayed profile, single replica; convergence unverified | 1.86 ± 0.08 | No separate step-2 barrier reported |
| Overall deacylation activation barrier from AEI | Not established; the two preliminary scans cannot yet be assembled as a validated profile | 19.35 ± 0.15; TS3 is rate-limiting on the reported deacylation profile | 18.22; one overall deacylation barrier from steered DFTB3/MM/Jarzynski-based analysis |

The numerical differences from the chosen Pinto targets are about +0.025 for step 1 and +0.125 for step 2. These small differences are fitting residuals, not estimates of predictive accuracy. There is no replica-derived SEM for either present OpenMM value. Pinto's quoted uncertainties belong to its QM/MM calculation and must not be assigned to our EVB results. Pedro's 18.22 value cannot be split into two local barriers or applied to both steps.

Pinto's step-2 barrier is measured above TI2, whereas its overall activation barrier is measured from AEI. The local barriers must not be added: 19.35 + 1.86 is not the overall barrier. Using the figure-derived TI2 level of about +11.36 gives TS4 about +13.22 relative to AEI, below TS3. The current OpenMM model still needs consistent shared-TI2 Hamiltonians and adequate sampling before analogous overall levels can be interpreted. Activation barriers are distinct from the overall reaction free energy of −10.46 ± 0.04 reported by Pinto.

Source locations: Pinto, pp. 10422–10423 and Figure 8 (DOI https://doi.org/10.1021/acscatal.1c02444); Platero-Rochart, p. 4627 (DOI https://doi.org/10.1021/acs.jcim.3c00772). OpenMM values: plots/leg1_scan.json and plots/leg2_scan.json, best candidate from replica 1 of each step.

The committed plots/leg1_scan.json and plots/leg2_scan.json describe scans of α and H12 using replica 1 from each step. The original composite plots combine parameter heat maps with an EVB free-energy panel. Only that bottom-right profile panel is reproduced below, cropped directly from the saved image. Its energy origin, raw energy-gap axis, curve and missing-bin gaps are unchanged. The vertical axis of these two saved crops is not referenced to the reactant minimum; a local barrier is the difference between the relevant reactant minimum and intervening maximum, not the plotted absolute height.

Plotting convention adopted from 23 November 2026: every free-energy profile is shown relative to the reactant minimum (AEI for step 1, TI2 for step 2), which is set to zero, so the barrier is the positive height of the transition state above it and a downhill product lies below zero, as in Pinto et al. Free energy has no absolute zero, so negative values on an unreferenced axis are not a physical barrier. This is a constant shift only; it changes neither the fit nor the barrier. scripts/profile_plotting.py takes the reactant basin identified by the analysis, does not interpolate missing bins, and labels a profile with unresolved bins as not validated. scripts/scan_alpha_h12.py now writes plots/leg1_scan_profile.png and plots/leg2_scan_profile.png (with SVG, CSV and JSON copies); scripts/plot_results.py shifts the fitted-profile panel in the same way. The two crops below were made before this change. They remain here as the saved evidence and are to be replaced by the referenced versions once the scans are re-run on the machine that holds the sampling records.

![Step 1: preliminary fitted EVB free-energy panel with unresolved internal bins](figures/step1_preliminary_profile.png)

Figure 3. Step 1 (AEI → TI2), preliminary single-replica target scan. The saved candidate has α = 113.0 and H12 = 293.0 kcal/mol and reports ΔG‡ = 19.375 and ΔG = +11.397 kcal/mol against targets 19.35 and +11.36. However, the profile is disconnected and the JSON explicitly flags internal unresolved fitted-profile bins. The numerical match does not establish a valid barrier across the missing region. This step remains problematic and requires improved sampling and overlap before interpretation; no line is drawn through the gap.

![Step 2: continuous preliminary fitted EVB free-energy panel](figures/step2_preliminary_profile.png)

Figure 4. Step 2 (TI2 → P), preliminary single-replica target scan. The saved candidate has α = −77.5 and H12 = 102.0 kcal/mol, with ΔG‡ = 1.985 and ΔG = −21.879 kcal/mol against targets 1.86 and −21.82. The displayed curve is continuous and the scan's fitted-profile checker reports no issues. This is encouraging coverage for the displayed analysis, not evidence of convergence or an independently predicted barrier. The small TI2-to-TS4 barrier is measured from the first local minimum, not the highest value at the left plot boundary.

What is now done: both steps have logged first-replica CUDA sampling and saved α/H12 scans, and step 2 has a continuous preliminary profile. The completed scan is a single-replica enzyme-target match. It is distinct from acceptance by the normal multi-replica fitter. Multiple parameter pairs meet the scan tolerance (93 for step 1 and 16 for step 2); numerical agreement does not uniquely determine or physically validate the parameters, particularly the large step-1 coupling.

What remains: the poorly covered step-1 gap region has been identified from the raw per-window records (see the diagnostic figure below) and a replica with extra windows there (replica 3) has finished and still shows the hole, and its trajectory shows that the reacting water has left the active site in the reactant state; the correction is to restrain that water and rerun, as set out under Step 1 sampling problem. Additional parameter combinations alone cannot fill a sampling gap. For both steps, assess window overlap, autocorrelation/effective sample sizes, forward/reverse consistency and sensitivity to binning; obtain at least three independent equilibrated replicas and quantify replica variation. No physical barrier SEM is inferred from these single-replica scans. Validate parameter transfer and the shared TI2 Hamiltonian before combining step profiles. Step 2 may also require longer sampling after these checks, even though its current curve is continuous.

### Step 2 profile referenced to the reactant

![Step 2 free-energy profile, replica 1](figures/step2_referenced_profile.png)

Figure 4b. Step 2 (TI2 → P), replica 1, α = −77.5 and H12 = 102 kcal/mol. The profile runs from the reactant (TI2) minimum, set to 0, to the product minimum. The barrier is 2.0 kcal/mol and the reaction free energy is −21.9 kcal/mol; the dotted lines mark the reference values (1.86 and −21.82 kcal/mol, the figure-derived reading used by the scan; the other reading of the supporting-information figure is −22.04). The reaction coordinate is the energy gap measured from the reactant minimum. The product lies below the reactant because step 2 is downhill, so the negative value is the reaction free energy and not a negative barrier. This figure supersedes the unreferenced crop in Figure 4. The profile is continuous and comes from a single replica, and α and H12 were fitted to the same targets, so the agreement (about 0.1 kcal/mol for the barrier and 0.1 to 0.2 for the reaction energy) shows that a valid fit exists, not that the barrier is predicted.

### Step 1 sampling problem

The raw per-window records of step 1 replica 1 show why its profile is disconnected. The mean gap V2−V1 falls from about +410 kcal/mol to about +10 kcal/mol over λ = 0.72 to 0.67, and the gap histograms form two groups with no samples between roughly +100 and +350 kcal/mol. The path switches between two groups of configurations in a first-order-like jump instead of moving continuously. The trajectory of replica 3 (below) identifies the cause as the reacting water leaving and re-entering the active site; replica 1 has not been checked in the same way. The neighbour-overlap panel, computed on 40 raw bins, stays above its 0.03 gate across this region, so that gate alone does not expose the problem. A new pre-check, scripts/check_windows.py, tests every replica for jumps in the mean gap, unsampled gap ranges, low neighbour overlap and drift within a window, and with --suggest prints a denser λ schedule. Step 2 shows no such jump.

![Step 1 replica 1 sampling diagnostics: gap histograms, mean gap, neighbour overlap and fitted profile](figures/step1_sampling_diagnostics.png)

Figure 5. Step 1 (AEI → TI2), replica 1, 41 windows. Top left: gap histograms per window, showing the unsampled range. Top right: mean gap against λ with its jump. Bottom left: neighbour-window overlap. Bottom right: an earlier fit (α = −5.1, H12 = 150.0), whose profile is disconnected. The colour bar of the top-left panel is labelled by window index, so the purple end is λ = 1.

![Step 1 α/H12 scan, replica 1](figures/step1_scan_composite.png)

Figure 6. Step 1 α/H12 scan, replica 1 (diagnostic). The acceptable region (93 pairs within ±0.5 kcal/mol of both targets) is a narrow ridge at α about 104 to 113 and H12 about 285 to 295 kcal/mol, close to the upper edge of the scanned H12 range of 300. The profile in the last panel has a gap between about −350 and −80 kcal/mol, so the barrier cannot be read from it. The scan used the figure-derived reaction target +11.36 kcal/mol.

![Step 2 α/H12 scan, replica 1](figures/step2_scan_composite.png)

Figure 7. Step 2 α/H12 scan, replica 1 (diagnostic). The acceptable region (16 pairs) is a narrow ridge at α about −78 to −76.5 and H12 about 101 to 104 kcal/mol. The profile is continuous, with a reactant well, a small barrier and a deeper product well. The scan used the figure-derived reaction target −21.82 kcal/mol; against the other reading of the supporting-information figure (−22.04) the reaction energy of −21.88 differs by about 0.16 kcal/mol. The vertical axis in Figures 5 to 7 is the unreferenced one.

Replica 3, run on 23 to 24 November with a denser schedule, did not remove the problem. It added nine windows between λ = 0.725 and 0.70 (spacing 0.0025) and used 2,000 equilibration and 40,000 production steps per window. The window check returned WARN: the 41 windows cover gaps from −629 to +736 kcal/mol, but no window sampled a gap between +105 and +326 kcal/mol (82 samples fall in that range), and the window at λ = 0.7175 drifted from a first-half mean of 398 to a second-half mean of 183 (SD 156). The α/H12 fitter is built to reject such a replica (it accepts only continuous profiles), so it is expected to report no valid pair; that is the correct outcome, because a barrier matched across an unsampled range has no data behind it.

The per-window gap statistics around the problem show what happens.

| λ | Mean gap | SD | Mean in each quarter of the window |
|---|---|---|---|
| 0.7250 | 419.9 | 14.5 | 419.8 / 419.1 / 420.7 / 420.1 |
| 0.7225 | 416.5 | 14.8 | 423.3 / 415.7 / 412.9 / 414.1 |
| 0.7200 | 408.4 | 16.6 | 414.9 / 414.1 / 405.4 / 399.1 |
| 0.7175 | 290.4 | 155.6 | 397.5 / 399.1 / 314.7 / 50.4 |
| 0.7150 | 48.4 | 18.2 | 48.3 / 50.7 / 47.1 / 47.4 |
| 0.7125 | 37.9 | 17.5 | 38.3 / 37.1 / 38.7 / 37.3 |
| 0.7100 | 38.1 | 19.0 | 38.7 / 37.7 / 39.3 / 36.5 |
| 0.7075 | 37.7 | 18.1 | 38.3 / 36.6 / 37.6 / 38.3 |
| 0.7050 | 36.5 | 18.2 | 37.5 / 33.5 / 38.4 / 36.6 |
| 0.7025 | 32.4 | 17.5 | 30.0 / 34.6 / 31.7 / 33.5 |
| 0.7000 | 29.9 | 17.9 | 32.8 / 28.6 / 29.7 / 28.7 |

Table 1. Step 1 replica 3: gap V2−V1 (kcal/mol) per λ window, from the saved records.

Reading of the table:

- Every window except λ = 0.7175 is stable, with an SD of 15 to 19 kcal/mol and agreeing quarters. Windows at λ ≥ 0.72 sit near +415 and windows at λ ≤ 0.715 near +40.
- The window at λ = 0.7175 stays near +398 for its first two quarters, is at +315 in the third and ends at +50. This is a single one-way switch, caught near the end of the window.
- The mean gap changes by about 360 kcal/mol for a change of 0.005 in λ, and no window samples the range between the two groups.

What changes at the switch. scripts/diagnose_flip.py reads the saved trajectory (1,722 frames, one per 1,000 steps, which matches 41 windows of 42 frames) and gives the distances of the five reactive pairs in each window. The reacting water is residue 562: Ow is its oxygen and Hw2 the hydrogen that moves to His NE2.

| λ | C1–Ow (Å) | Hw2–NE2 (Å) | Ow–Hw2 / ND1–HD1 / HD1–OD2 (Å) |
|---|---|---|---|
| 0.7250 | 20.35 | 20.85 | 0.96 / 1.13 / 1.36 |
| 0.7225 | 21.50 | 21.91 | 0.96 / 1.12 / 1.37 |
| 0.7200 | 16.27 | 15.95 | 0.95 / 1.12 / 1.38 |
| 0.7175 | 7.96 | 8.08 | 0.98 / 1.13 / 1.36 |
| 0.7150 | 2.03 | 1.45 | 1.05 / 1.14 / 1.34 |
| 0.7125 | 2.05 | 1.45 | 1.05 / 1.14 / 1.34 |

Table 2. Step 1 replica 3: mean reactive-pair distances per window, from trajectory.dcd.

- At λ ≥ 0.72 the reacting water is 16 to 21 Å from the substrate carbon C1, and its hydrogen Hw2 is about as far from His NE2. The water itself is intact (Ow–Hw2 about 0.96 Å) and the His and Asp relay distances are normal. In the reactant structure the project started from, this water was 3.3 Å from C1 and Hw2 was 2.0 Å from NE2 (docs/path_candidate_metrics.json). So the water has left the active site.
- In the λ = 0.7175 window, C1–Ow stays near 12 Å for the first 21 frames (about 5 ps), then falls from 11 to 2 Å within about 8 frames (about 2 ps) and stays at 2.0 Å. Hw2–NE2 falls in step, from 12 to 1.5 Å, and Ow–Hw2 lengthens from 0.95 to 1.05 Å as the proton begins to move.
- At λ ≤ 0.715 the water sits at C1–Ow 2.0 Å and Hw2–NE2 1.45 Å, the geometry of the formed addition.

Cause. The gap jump is the reacting water being pulled from far away into the active site. It is not a barrier crossing between two chemical states. In the reactant state this water is an ordinary water with no force holding it near the carbon, so it diffuses away during equilibration and the early windows (a water moves tens of Å in a nanosecond). The mapping potential draws it back only once λ is low enough for the attractive reactive terms of the intermediate state to dominate. The unsampled gap range (+105 to +326 kcal/mol) is the few picoseconds of that transit. The large gap values of step 1 (span about 1,190 kcal/mol, reorganisation about 600) are therefore largely the cost of evaluating the intermediate state's reactive terms with the water 20 Å away, and must not be read as chemistry. This is consistent with step 2 being continuous, because in TI2 the water is already bonded to the carbon. The same cause probably explains the jump in replica 1, but that replica has not been checked.

Consequence. No step 1 profile from replicas 1 or 3 can be used, and denser windows or longer production would not help. The reactant ensemble itself is wrong: it does not contain the water in position for attack. Earlier statements in this document and in the run notes that attributed the hole to slow switching or hysteresis within 10 ps windows, and that suggested much longer windows, are superseded.

Proposed correction (implemented in scripts/water_restraint.py; tested on a toy system only, not yet run on the real system). Hold the reacting water in the reactive pocket in the reactant state with a flat-bottom distance restraint on C1–Ow (no force up to about 4 Å, harmonic beyond that), applied identically to both states and in every window, including the equilibration. Because it is the same in both states it adds the same energy to both and cancels in the gap, and it is inactive wherever the reaction happens, so it should not change the profile. It is added in an OpenMM force group that EVBOpenMM does not register, and EVBOpenMM computes the state energies and the gap from registered groups only, so it changes the dynamics but not E_R, E_I or the gap (checked on a toy system; to be confirmed on the real scaffold by comparing the gap of one frame with and without it). The reactant must then be re-equilibrated with the restraint and new step 1 replicas run. At the measured 50 steps/s on an unshared GPU, 1.72 million steps is about 10 hours per replica. scripts/check_reactive_water.py reports C1–Ow of any equilibrated structure, and run_leg_mapping_fep.py now refuses to start step 1 from a structure with the water beyond 4 Å.

The larger gap span of step 1 (about 1,190 kcal/mol, with a spread of about 30 kcal/mol per window) implies a reorganisation energy of roughly 600 kcal/mol and a diabatic crossing about 150 kcal/mol above the reactant. Matching the targets then needs H12 of about 200 to 300 kcal/mol, which is a formal fitting parameter and not a physical coupling. Given the finding above, these numbers describe the displaced-water ensemble and are not expected to survive a corrected reactant ensemble.

The extracted panels are traceable through proposal/figures/extraction_provenance.json to the original plots. Figures 5 to 7 are copies of plots/leg1.png, plots/leg1_scan.png and plots/leg2_scan.png. The full scan grids and JSON summaries remain in plots/ for inspecting parameter sensitivity.

## Next steps

- Run scripts/diagnose_flip.py with --lam-min 0 --lam-max 1 on step 1 replicas 1 and 3 to find at which λ the reacting water leaves the pocket, and check the starting structure of each replica.
- Run scripts/check_reactive_water.py on the equilibrated R structures. If the water is already beyond 4 Å, re-equilibrate R with equilibrate_state.py --restrain-water. Then run new step 1 replicas, which restrain C1–Ow (flat bottom at 4 Å, identical in both states) by default, and compare the gap of one frame with and without the restraint to confirm it does not enter the state energies.
- Use scripts/diagnose_flip.py on the new replicas to confirm that C1–Ow stays below about 4 Å in every window before fitting.
- Run scripts/fit_alpha_h12_grid.py on a step 1 replica only after it passes the window check and the C1–Ow check. The earlier pair (α 113, H12 293) is not accepted until the profile is continuous, referenced to AEI = 0, and has its barrier top inside the sampled gap range.
- Do not resume step 1 replica 2: it uses the old uniform schedule and will almost certainly show the same hole. Resume step 2 replica 2, run the pre-check on it, and repeat the scan. Run a sensitivity check of the step 2 fit with 80 gap bins in place of 40.
- Step 2 is re-plotted relative to the reactant (Figure 4b). A referenced step 1 profile will replace the unreferenced crop in Figure 3 once a step 1 replica passes the window check.
- Fit α and H12 on wild type only, from replicas that pass the checks, and report the accepted ridge region and the replica mean and SD. The current fits are two-replica diagnostics, below the three-replica gate.
- For later mutants hold α and H12 at the wild-type values and evaluate them with scripts/eval_fixed_params.py, so that the mutant sampling alone sets the barrier shift. Refitting per mutant would re-match the same targets and remove the effect. Mutants stay outside the three-week scope.
- Assemble the two-step profile only after the shared TI2 Hamiltonian and the missing dispersion correction are resolved. Push scripts, plots and documents to the repository; runs/ stays out because of file size.

## Systems prepared and work completed

The classical reactant and product systems and a new provisional intermediate system have been prepared. Each solvated state has 84,829 particles and ten Na+ ions, with net charge approximately zero. All-particle R→I and I→P maps are bijective and conserve mapped masses. Both mobile proton identities are explicit; proton relocation does not create or delete nuclei.

The intermediate coordinates are aligned to the reactant environment, and local bond and interface terms have been added where needed. Backbone and residue naming differences between the structures have also been reconciled. This establishes consistent atom bookkeeping, not a validated TI2 structure. Initial minimizations and solvent-overlap checks are not equilibrated enzyme trajectories.

Two OpenMM EVB implementations have been prepared, each with five reactive pairs per step, periodic electrostatics and Amber-style Lennard–Jones combining rules. Atom and topology checks and short CPU mapping checks pass; these are software checks only. Endpoint energy comparisons do not yet establish a consistent dispersion contribution: step 2 differs by about 3.28 kcal/mol after the reactive terms are replaced, so the energy components still need to be examined. Candidate Morse and soft-pair terms are based on Bauer et al. (2016), DOI https://doi.org/10.1039/C6OB00060F; supporting information: https://www.rsc.org/suppdata/c6/ob/c6ob00060f/c6ob00060f1.pdf. They were transferred from an OPLS epoxide-hydrolase model and require chemical and unit-convention validation before use for MHETase.

A review corrected the separation between constant-volume heating and constant-pressure equilibration. Further checks cover atom mapping, finite coordinates, equilibration records, replica identity, sampling coverage and fit results. These checks support reliable use of the implementation; they do not establish physical validity.

## Reference targets and their status

The supplied transcription of the Pinto et al. article reports provisional local barriers of 19.35 ± 0.15 kcal/mol for step 1 and 1.86 ± 0.08 kcal/mol for step 2, with an overall reaction free energy of −10.46 ± 0.04 kcal/mol. The step-1 reaction free energy is approximately +11.36 kcal/mol, read from Fig. 8 with about ±0.4 kcal/mol reading uncertainty; the step-2 value of approximately −21.82 kcal/mol is derived from the overall change. The two step reaction-energy estimates share correlated uncertainty. The local barrier and overall reaction-energy numbers are supplied article-text transcriptions; the +11.36 step value is figure-derived and the −21.82 value is derived arithmetically. They remain provisional until checked against the original article and supporting information; none is a new result from this EVB calculation.

A separate extraction of the supporting-information figures gives alternative step reaction free energies of approximately +11.58 and −22.04 kcal/mol. These too are figure readings rather than the authors’ raw WHAM data. The difference between the two extractions indicates reading sensitivity; it is not independent-replica uncertainty.

Knott et al. report a separate overall QM/MM umbrella-sampling barrier of 19.8 ± 0.10 kcal/mol and reaction free energy of +2.6 ± 0.07 kcal/mol. Platero-Rochart et al. report the 18.22 kcal/mol steered-trajectory estimate. These overall quantities come from different calculations and are not the two local barriers assigned to the Pinto steps. None directly sets α, H12, Morse dissociation energies, or soft-pair parameters.

The reference statistical uncertainties are not uncertainties on this transferred Amber EVB model. Fitting an enzyme profile to those same values would be calibration, not an independent prediction. The reported target transcriptions and their figure-reading limits are retained provisionally until checked against the source pages and supplementary information.

## Sampling, fitting and combined profile

Each step uses the Hamiltonian [[V1,H12],[H12,V2+α]]. H12 is the off-diagonal mixing energy and α the state offset; neither equals the activation barrier. Morse alpha is a different inverse-length parameter. Mapping windows sample λV1+(1−λ)V2 and save both diabatic energies; fitting/reweighting reconstructs the EVB profile only where sampling supports it.

The planned workflow covers preparation, bounded relaxation, preflight, both-step smoke checks, restrained NVT/NPT equilibration, independent mapping replicas and fitting. Diagnostic defaults are 0.25 fs flexible-bond dynamics, 51 windows and 20 ps production/window. These are starting heuristics, not production recommendations. At least three independently equilibrated replicas per step, adequate gap overlap, decorrelation/effective sample size, forward/reverse consistency and time-extension tests remain necessary. GPU execution and long stability have not been established by this CPU review.

The analysis applies MBAR/BAR to diabatic energies and reports neighboring-window overlap, effective sampling, and disagreement between forward and reverse estimates. Synthetic examples recover a known free-energy difference and identify poor overlap and correlated sampling. These checks verify the analysis approach, not convergence for MHETase; energy-gap checks can miss slow motions outside the reaction coordinate. The implementation uses PyMBAR.

The fitting procedure records failed fits and variation among replicas, and rejects incompatible or duplicated records. It has not yet been validated on converged two-step MHETase data. Automatic continuation after an interrupted run is not yet available; periodic checkpoints, energy records and coordinate trajectories are diagnostic outputs.

The current model omits long-range dispersion correction, so its energy convention must be reconciled across replica boxes and the shared intermediate. Conditional assembly of the energy levels reports replica SD and SEM separately. With consistent conventions, I=ΔG1, TS3=ΔG†1, TS4=ΔG1+ΔG†2 and P=ΔG1+ΔG2 relative to R=0. Local barriers must not be added.

## Shared-intermediate consistency and uncertainty

The shared intermediate currently uses different reactive-pair treatments in the two steps. A preliminary comparison gives V_I(step 1)−V_I(step 2) values of −0.641 and −0.364 kcal/mol at two intermediate geometries. These values have not been independently reproduced, and their geometry dependence means they cannot be treated as a universal energy-zero correction. Two geometry points cannot establish an ensemble free-energy correction.

A constant added to all energies of one step cancels from that step’s reaction free energy and local barrier. A previous analysis incorrectly included such a constant in those differences; that calculation has been corrected, and unsupported post-hoc energy corrections are rejected. Before interpreting a physical combined profile, implement and verify a common I Hamiltonian or derive an appropriate sampled transformation with adequate overlap. This should be resolved before committing to long production under the final model.

Conditional level arithmetic and SD/SEM reporting are implemented. For n independent replica estimates, SEM=SD/sqrt(n); propagating contributions from different steps assumes independence. Unknown uncertainty is retained as unknown, not zero. Fitted-replica variation excludes source-target uncertainty, force-field error, the shared-I mismatch and other systematic errors. The uncertainty of the apparent barrier, which involves selecting a maximum, needs joint resampling rather than a fabricated scalar error bar. No current SD or SEM is reported for a physical MHETase barrier because acceptable real replica data are not yet available.

## Additional intermediate and parameter evidence

The available checks include local intermediate minimization, bonded-term coverage, laboratory DFT-fragment geometry, transferred-potential curvature and dispersion comparisons. These are supporting diagnostics, not proof of a complete or validated model. Local minimization is not equilibration, and agreement near a bond minimum does not validate its dissociation or proton-transfer potential. A gas-phase fragment does not validate the enzyme HIE/ASH microstate. Reported uncovered torsions need a physical/parameter-source justification; comparable interface coverage alone is not proof of a complete potential.

The supplied dispersion comparison finds small relative corrections in the particular boxes tested, but this does not establish volume independence across equilibrated replica boxes. Proposed residue-deletion comparisons are single-structure activation-energy contributions, not experimental mutation free energies. Comparing a TS position on an EVB energy-gap axis directly to Pinto’s geometric xi4 axis would require a sampled coordinate mapping.

## Three Week Plan and Decision Gates

**Week 1 — Confirm the chemistry and references.** Check the Pinto article and SI values against the original pages, verify the TI2 geometry, protonation and atom identities, and review the force-field and transferred reactive-term conventions. Resolve the shared-I Hamiltonian and dispersion treatment before committing to production. The deliverable is a documented, internally consistent two-step model and reference record. If the proton relay or TI2 state cannot be represented with the current state definitions, revise the model before fitting.

**Week 2 — Test stability and prepare sampling.** Run GPU preflight and progressively longer tests for both steps. After stable energies, forces, density and active-site geometry are demonstrated, complete justified equilibration and begin independent mapping replicas. The deliverable is stable starting ensembles and diagnostic records. The recorded CUDA completions establish execution of the logged mapping jobs, but energy, geometry, density and effective-sampling checks remain needed to assess their stability and quality.

**Week 3 — Sample, analyse and report what the data support.** Aim for at least three independent mapping replicas per step. Extend or refine windows based on measured energy-gap overlap and effective sampling; check forward/reverse agreement, uncertainty and path geometries. Fit α and H12 only against a stated reference route and acceptable sampled records. Assemble the two steps only after the shared TI2 Hamiltonian is consistent or an ensemble correction is validated. The deliverable is either a checked preliminary two-step profile with uncertainty or a clear work-in-progress report identifying the unresolved checks. Do not call an incomplete profile a converged barrier.

This schedule is conditional on resolving the chemical-state and model-consistency questions early. A three-week stay may produce a reproducible preparation and diagnostic profile without reaching a converged physical result. Full production time should be estimated from GPU benchmarks, not assumed in advance.

## Evidence and reproducibility records

System construction, atom mapping and CPU diagnostic evidence are recorded in docs/review_2026-11-17/. The subsequent analysis tests and supplied-evidence classifications are in docs/sampling_evidence/ and docs/parameter_evidence/. These records distinguish independently executed software checks from supplied geometry/source claims; they do not represent production trajectories or a calibrated profile.

## Current computational capability and validation limits

The current implementation includes PDF provenance tools, an optional ESI table parser and an experimental opt-in native-matched Morse parameter record. The default sampling/fitting model and prior runtime fixes remain unchanged. The recorded software review ran 46 tests: 45 passed and the real-source-PDF integration check was skipped in that historical run. The two main article PDFs were subsequently supplied and inspected for this update; the original parameter-source ESI and automated integration check have not been newly validated. Synthetic parser checks accept matching values and reject deliberately altered values; this does not verify the original source tables.

The native-matched parameters constrain the bond potential near equilibrium only. The reported −0.172 mean and 0.089 kcal/mol SD come from 16 random local perturbations, not equilibrated sampling or a thermodynamic correction. They do not resolve the shared-I mismatch. The experimental record is limited to explicitly selected scaffold construction; no new native-variant MD, calibrated alpha/H12 or physical enzyme barrier is claimed. The reviewed NVT barostat handling, conservative timesteps, replica/data-provenance checks and fit serialization remain in place. The experimental variant does not change the default model, and no unsupported endpoint-offset correction is applied. See docs/parameter_evidence/ for source provenance and test evidence.

## Selected references

Pinto, F. A. et al. Reaction Mechanism of MHETase, a PET Degrading Enzyme. ACS Catalysis 2021. https://doi.org/10.1021/acscatal.1c02444.

Platero-Rochart, D. et al. Prediction of Enzyme Catalysis by Computing Reaction Energy Barriers via Steered QM/MM Molecular Dynamics Simulations and Machine Learning. Journal of Chemical Information and Modeling 2023, 63, 4623–4632. https://doi.org/10.1021/acs.jcim.3c00772.

Knott, B. C. et al. Characterization and Engineering of a Two-Enzyme System for Plastics Depolymerization. Proceedings of the National Academy of Sciences 2020, 117, 25476–25485. https://doi.org/10.1073/pnas.2006753117.

Palm, G. J. et al. Nature Communications 2019, 10, 1717. https://doi.org/10.1038/s41467-019-09326-3; Sagong, H.-Y. et al. ACS Catalysis 2020, 10, 4805–4812. https://doi.org/10.1021/acscatal.9b05604; Liu, X. et al. Chinese Journal of Catalysis 2025, 78, 182–191. https://doi.org/10.1016/S1872-2067(25)64802-9.

Bauer, P. et al. Organic & Biomolecular Chemistry 2016. https://doi.org/10.1039/C6OB00060F. These reactive terms come from a different enzyme and remain provisional for MHETase.
