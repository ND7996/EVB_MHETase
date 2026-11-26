# Two Step EVB Model of MHETase Deacylation

MHETase completes one stage of PET breakdown by hydrolysing MHET to terephthalic acid (TPA) and ethylene glycol. This project will use OpenMM and EVBOpenMM to model the two elementary events proposed for MHETase deacylation: water attack to form the tetrahedral intermediate, followed by collapse of that intermediate and release of TPA. The three-week work will focus on wild-type enzyme.

The reactant, intermediate and product systems, two EVB scaffolds, atom maps and analysis tools have been prepared. The TI2 structure, transferred reactive parameters, shared-intermediate energy convention, GPU stability and sampling still need validation before a physical profile can be reported.

Updated 26 November 2026 against GitHub main at b4de8a9, including the supplied execution and diagnostic records from 23–24 November. The present deliverable is a reproducible wild-type MHETase diagnostic workflow. Preliminary single-replica enzyme-target scans are available; no validated activation barrier or converged two-step free-energy profile has been obtained. The current grid reports contain continuous single-replica candidates for both steps. Earlier step-1 scan/replica failures remain historical diagnostic evidence and are not the displayed results.

## Project overview: what has been done and where it stands

### The question

Can a two-step empirical valence bond (EVB) model, run in OpenMM with EVBOpenMM, reproduce the QM/MM free-energy profile that Pinto et al. (2021) report for MHETase deacylation of the wild-type enzyme? Step 1 is water attack on the acyl-enzyme (AEI) to form the tetrahedral intermediate TI2. Step 2 is collapse of TI2 to the products. The displayed grid fits use barrier/reaction targets of 19.35/+11.36 kcal/mol for step 1 and 1.86/−21.82 kcal/mol for step 2. The alternate figure readings +11.58/−22.04 are sensitivity targets, not the targets used for these displayed candidates.

### What has been built

- Three solvated systems for the reactant (AEI), the intermediate (TI2, still provisional) and the product, each with 84,829 particles and ten Na+ ions, joined by bijective atom maps.
- Two EVB scaffolds, one per step, each with five reactive pairs and 38 atoms in the reactive region. 45 software tests pass; they check bookkeeping, not chemistry.
- Sampling and analysis tools: a mapping-potential free-energy sampler (41 λ windows from 1 to 0, 10 ps per window, 303.15 K, GPU), a window-quality check, an α/H12 fitter that only accepts continuous profiles, and a plotting convention that sets the reactant minimum to zero.

### What the runs have shown

- Step 1: plots/leg1_grid.json reports a continuous candidate from replica 1, α = 89.0 and H12 = 77.0 kcal/mol, barrier 19.310 and reaction free energy +11.307 kcal/mol.
- Step 2: plots/leg2_grid.json reports a continuous candidate from replica 1, α = −76.5 and H12 = 102.5 kcal/mol, barrier 1.819 and reaction free energy −21.795 kcal/mol.
- Both candidates are enzyme-target fits, not independent predictions. Each uses one replica; SD and SEM are unavailable. Earlier failed step-1 scans or replica-3 checks must not be confused with the current valid_pair_found=true grid candidates.

### What still needs validation

A continuous displayed profile and a valid grid candidate do not establish convergence. Review raw-window coverage and reactive-water geometry, resolve TI2/parameter/shared-intermediate questions, and demonstrate agreement across at least three independently equilibrated replicas per step. The cloud review inspected committed figures and JSON reports; it did not rerun ignored raw sampling records.

### What happens next

Validate the sampling and model behind both current grid candidates, run additional independent replicas, and quantify uncertainty before combining the two steps. If the earlier reactive-water problem persists in a candidate's underlying records, correct and re-equilibrate that ensemble before further sampling. Review the effect of any restraint on the sampled ensemble; equal restraint energies in both states cancel in the instantaneous gap but do not in general guarantee an unchanged free-energy profile.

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
| Reference and parameter fitting | Continuous single-replica grid candidates for both steps | Barriers 19.310/1.819 kcal/mol; target fits, not predictions. Replica uncertainty and physical validation remain pending |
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


## Initial EVB results: complete step 1 and step 2 grid profiles

The figures below are the complete standalone profiles already committed in plots/leg1_grid_profile.png and plots/leg2_grid_profile.png. They replace the old disconnected step-1 scan and unreferenced/composite figures. Each is referenced to its own reactant minimum: AEI = 0 for step 1 and TI2 = 0 for step 2. The blue curve is the current single-replica candidate; grey dotted lines mark the literature barrier and reaction-energy targets, not an independently computed paper curve. The x axis is an energy-gap coordinate, not time or a geometric reaction path.

### Barrier comparison with the papers

All values are in kcal/mol. Values are taken from the matching grid JSON files, not from the older scan reports.

| Quantity | Current OpenMM/EVBOpenMM grid candidate | Pinto B3LYP/MM | Pedro/Platero-Rochart DFTB3/MM |
|---|---|---|---|
| Step 1 barrier, AEI → TS3 | 19.310 | 19.35 ± 0.15 | Not separately reported |
| Step 2 local barrier, TI2 → TS4 | 1.819 | 1.86 ± 0.08 | Not separately reported |
| Overall activation barrier from AEI | Not validated as a combined profile | 19.35 ± 0.15 | 18.22 overall |

The small deviations from Pinto (−0.040 for step 1 and −0.041 for step 2) are residuals of fitting to the same enzyme targets, not predictive errors. Local barriers must not be added. A negative product free energy describes a downhill reaction, not a negative activation barrier. Pinto's statistical uncertainties do not transfer to our results.

![Step 1: complete preliminary grid profile, AEI referenced to zero](figures/step1_complete_grid_profile.png)

Figure 3. Step 1, AEI → TI2: plots/leg1_grid_profile.png and plots/leg1_grid.json, replica 1. The selected α = 89.0 and H12 = 77.0 kcal/mol give a positive barrier of 19.310 and reaction free energy of +11.307 kcal/mol. The report marks valid_pair_found=true with one valid replica. The profile is continuous over the fitted reactant-to-product region. Eight parameter pairs meet the chosen tolerance; the fit does not identify unique physical parameters or establish convergence. The alternative leg1_grid_11p58 result uses a different reaction target and is not mixed with this figure.

![Step 2: complete preliminary grid profile, TI2 referenced to zero](figures/step2_complete_grid_profile.png)

Figure 4. Step 2, TI2 → P: plots/leg2_grid_profile.png and plots/leg2_grid.json, replica 1. The selected α = −76.5 and H12 = 102.5 kcal/mol give a positive local barrier of 1.819 and reaction free energy of −21.795 kcal/mol. The report marks valid_pair_found=true with one valid replica. Sixteen parameter pairs meet the tolerance. The product lies below TI2 because this step is downhill. The older nonneg/scan candidate (barrier 1.985 at α = −77.5, H12 = 102) is a separate candidate and is superseded in this results presentation.

### α and H12 used for the displayed WT profiles

All parameter values below are in kcal/mol. These are the selected grid-fit parameters for Figures 3 and 4, not universal MHETase constants and not the parameters of older scan figures.

| Step and state order | α, added to the second state | H12, off-diagonal coupling | Exact result record |
|---|---|---|---|
| Step 1: AEI (R) → TI2 (I) | +89.0 | 77.0 | plots/leg1_grid.json |
| Step 2: TI2 (I) → products (P) | −76.5 | 102.5 | plots/leg2_grid.json |

For each step, the two-state Hamiltonian is H = [[V1, H12], [H12, V2 + α]]. α shifts the relative energy of state 2; H12 mixes the two diabatic states and lowers the ground eigenvalue near their crossing. Neither is the activation barrier. The plotted zero shift is a separate display convention and does not alter these parameters. The α sign and state ordering must be retained when reproducing the calculation. Different acceptable parameter pairs exist, so uncertainty and parameter sensitivity must be assessed before adopting the WT model.

### Why α is positive for step 1 and negative for step 2

Our convention adds α to the second diagonal state: H22 = V2 + α. A positive α raises that state's energy; a negative α lowers it. This changes its energy relative to state 1, rather than shifting the whole plotted curve.

- Step 1 uses state 1 = AEI and state 2 = TI2. α = +89.0 kcal/mol raises the TI2 diabatic energy relative to its unshifted value, leaving AEI unchanged by this offset.
- Step 2 uses state 1 = TI2 and state 2 = products. α = −76.5 kcal/mol lowers the product diabatic energy relative to its unshifted value, leaving TI2 unchanged by this offset.

The two offsets are fitted to different pairs of underlying force-field states, whose unshifted energy differences are different. Opposite signs are therefore possible; they do not represent opposite signs of the activation barrier. A negative α also does not, by itself, prove a downhill reaction. The reaction free energy and barrier follow from the sampled, mixed-state free-energy profile, including the underlying potentials, coupling and statistical weights.

For the displayed candidates, the activation barriers remain positive: 19.310 kcal/mol for step 1 and 1.819 kcal/mol for step 2. Their reaction free energies are +11.307 and −21.795 kcal/mol, respectively. Those quantities are distinct from α. Referencing AEI or TI2 to zero on the plot changes neither α nor any energy difference.

Keep the signs when reproducing the model: changing −76.5 to +76.5 raises the product diagonal energy by 153.0 kcal/mol relative to the fitted convention. The sign would have a different interpretation under another offset convention or state ordering, so both must be documented. Independently fitted step offsets do not resolve the shared-TI2 Hamiltonian consistency question.

### Completed work and remaining checks

Done: prepared systems and two-step scaffolds, logged CUDA mapping, current complete standalone profiles, grid parameter scans and literature comparison. Both JSON reports contain one valid replica and null replica SD fields; no SEM is inferred.

Remaining: verify raw sampling coverage, decorrelation, forward/reverse agreement and binning sensitivity for the displayed candidates; inspect reacting-water placement and drift; obtain at least three independent equilibrated replicas per step; validate TI2 protonation/geometry, transferred terms and restraint treatment; reconcile the common TI2 Hamiltonian and dispersion convention before physical two-step assembly. Keep α/H12 fixed when testing mutants after WT calibration is accepted.

Earlier disconnected step-1 scans and the failed replica-3 grid remain in plots/ as diagnostic history. They are excluded from the proposal figures and do not invalidate or independently validate the separate current grid candidate. A file-level record of profile sources and checksums is stored in proposal/figures/complete_profiles_provenance.json. No dynamics or raw-record reanalysis was performed for this document update.

## Next steps and proposed mutant tests

The current deliverable is WT only. The following is a staged plan, not a claim that mutant structures, parameters or trajectories already exist.

1. Audit the displayed WT records: confirm model fingerprints, temperature, charge and atom maps; inspect the reacting water and active-site geometry; check window coverage, forward/reverse consistency, decorrelation and effective sample sizes. Compare profiles at more than one binning/count threshold. Revisit any failed reactive-water ensemble before adding more dynamics; assess restraint effects explicitly.
2. Obtain at least three independent equilibrated replicas per step. Evaluate one common candidate parameter pair per step across all replicas, rather than independently retuning every replica to the reference. Report individual barriers, mean, SD and SEM only when independent accepted replicas exist. Keep Pinto target uncertainty and model-systematic errors separate from replica uncertainty.
3. Validate the common TI2 state and Hamiltonian conventions, protonation, transferred reactive terms and dispersion treatment. Combine the steps only once their common-intermediate reference is physically consistent. Use Pedro's overall 18.22 kcal/mol as an external comparison, not a second local target or an extra fitted constraint.
4. Freeze the accepted WT α/H12 values separately for each step, document the chosen pair and sensitivity range, then prepare and equilibrate each mutant independently with matched conditions and the same reactive chemistry. The values in the table above are the present candidates; they may change during WT validation. Do not refit each mutant to Pinto's WT targets.
5. For each accepted mutant ensemble, calculate both local barrier changes ΔΔG‡ = ΔG‡(mutant) − ΔG‡(WT), reaction-energy changes and replica uncertainty. A lower barrier may suggest a chemical-step improvement; it does not alone predict kcat, substrate binding, product release or enzyme stability. Mutants that change the proton relay or reaction states need a revised model and cannot be treated as simple parameter transfers.

### Initial mutant panel

Use paper/UniProt numbering below. Confirm each site by sequence alignment and the residue identity in the actual supplied PDB before building it; do not assume one constant numbering offset across the protein. The catalytic Ser225/His528/Asp492 map is established, but these proposed mutation sites require their own structure mapping. S131G, E226T and F495I are literature-motivated follow-ups discussed in the Knott et al. context (PNAS 2020, DOI https://doi.org/10.1073/pnas.2006753117); the directional hypotheses below are project questions, not established EVB outcomes.

| Proposed single mutant | Mechanistic question and measurements | Priority and interpretation |
|---|---|---|
| S131G | Does removal of the Ser hydroxyl change attacking-water positioning, occupancy and the step-1 barrier? Monitor Ow–C1 approach, water contacts and both step profiles. Pedro describes an occasional Ser131–attacking-water interaction. | First mechanistic follow-up after WT acceptance; test for either improvement or loss of preorganization, without assuming the sign. |
| E226T | How does modifying the Glu226 region affect oxyanion stabilization and the relative energies of AEI, TI2 and the transition regions? Inspect the actual backbone/side-chain contacts and protonation. | Second follow-up; Pinto describes contacts in the Gly132/Glu226 oxyanion region. Mutation does not necessarily remove a backbone hydrogen bond, so inspect geometry rather than assuming it does. |
| F495I | Does altered aromatic packing change substrate orientation, water access and the two chemical barriers? Compare reactive geometries and water occupancy before interpreting ΔΔG‡. | Third follow-up; Pedro discusses the Trp397/Phe495 packing region. Separating structural effects from sampling changes is essential. |

Test single mutants first to keep attribution clear. Consider combinations only after single-mutant ensembles are stable and interpretable; do not assume additive barrier effects. Catalytic-triad substitutions are not the first panel because they can change the reaction/protonation scheme. The proposed panel remains subject to supervisor/laboratory priorities and experimental relevance.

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
