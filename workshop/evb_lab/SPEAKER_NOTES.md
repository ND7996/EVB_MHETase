# Speaker notes — EVB with OpenMM and Q

30-minute talk + 30-minute practical. Slides 1–24 form the talk; 25–29 are appendix references. Installation is pre-work.

## 01. From molecular motion to chemical reactions

Welcome participants. Ask who has run molecular dynamics before. State the teaching goal: understand the model, execute a small workflow, and judge what the output can support. The enzyme application in this repository is MHETase deacylation; PETase is a distinct enzyme and would need its own model. The force model is native-reference matched; its staged PMF is conditional on a fixed framework. Experimental/bulk-water validation is separate.

Sources: Repository state: 9 November 2026

## 02. What you will be able to do

Agenda: slides 1–9 foundations (~10 min), 10–13 software comparison (~5 min), 14–20 demonstration and settings (~9 min), 21–24 interpretation and enzyme transfer (~6 min). Appendix slides are reference material rather than extra speaking time. Installation happens before the practical.

Sources: EVB theory; full references in SOURCES.md

## 03. Why ordinary MD does not describe this reaction

MD is a sampling procedure, not automatically a chemistry model. Standard biomolecular force fields usually keep covalent topology fixed. OpenMM supports custom interactions, but installing it does not automatically supply a reactive potential. Do not confuse reaction free energy with binding free energy.

Sources: OpenMM user guide; EVB reviews

## 04. EVB: mix alternative bonding descriptions

A diabatic state is a chemical bonding description, not a separate set of atoms and not necessarily an excited electronic state. Both energies are evaluated at the same nuclear coordinates. EVB uses empirically parameterized force-field-like diagonal energies and a coupling. It is not a full electronic-structure calculation at every MD step.

Sources: EVB theory; full references in SOURCES.md

## 05. The smallest EVB Hamiltonian

One state offset is chosen as the energy reference. The lower eigenvalue is (V_R + V_P + alpha)/2 minus sqrt((V_R − V_P − alpha)^2/4 + H12^2). Alpha influences thermodynamics but is not generally numerically identical to the reaction free energy; entropy and environmental sampling also contribute. A constant H12 is the simple case; coordinate-dependent couplings are possible. Here symmetric exchange requires alpha = 0.

Sources: EVB theory; full references in SOURCES.md

## 06. Mixing changes the potential surface

This figure is a deliberately synthetic analytic example in arbitrary units. Do not read a physical water barrier from it. Increasing coupling lowers the lower eigenvalue especially near the crossing; the resulting barrier relative to a basin depends on the full model. Potential energy and sampled free energy are different quantities.

Sources: EVB theory; full references in SOURCES.md

## 07. Potential energy is not free energy

A reaction-coordinate free-energy profile includes environmental and configurational contributions integrated over other degrees of freedom. The peak of an energy-minimized scan is not automatically an activation free energy. Basin definitions, projection and binning affect extracted numerical values. A projected barrier is not automatically a rate constant; dynamical recrossing and proton quantum effects may matter.

Sources: EVB theory; full references in SOURCES.md

## 08. How we sample: mapping windows

The current staged sampler uses coupling-assisted mapping: lambda V_R +(1-lambda) V_P -abs(H12) + wall. It is not an unbiased ground-state trajectory or the unassisted Q-style linear potential. The bias improves central support and is removed with per-frame MBAR weights targeting the true lower variable-coupling EVB energy plus the same wall. Different window potentials are legitimate only with the correct reweighting. FEP trajectory hopping times are not physical reaction rates. A lambda value is a sampling control, not elapsed reaction time or a proton position. The new workflow uses multistate likelihood/MBAR reweighting; the legacy/Q-style example uses adjacent-window FEP conventions. Other EVB implementations can use related or different protocols.

Sources: Voth staged sampler; Shirts & Chodera (2008); Q6 manual

## 09. A broken profile is a sampling warning

The pinned sampler uses coefficients [1, −1]. Reactant-like geometries tend to have negative gap because V_R is lower. A nonzero state offset changes the shifted gap convention. Sign conventions vary across tools and must be documented. This figure is schematic, not raw histograms. More windows help overlap; longer dynamics help local equilibration, but neither guarantees convergence or a correct force field.

Sources: Pinned EVBOpenMM system.py; Q6 manual, Qfep6 section

## 10. OpenMM: the simulation engine

OpenMM has a high-performance core and a Python API. A System defines particles and forces; an Integrator defines propagation; a Context combines these with a compute platform. GPU availability depends on installation, drivers, precision and force support. This seven-atom tutorial deliberately uses Reference; GPU speedup is not promised. EVBOpenMM is a separate project, not the name of a built-in OpenMM force field.

Sources: OpenMM user guide; Eastman et al., 2017; EVBOpenMM source

## 11. Q: a package built for free-energy work

Q here means the molecular dynamics package developed in the Åqvist/Kamerlin community, not a synonym for quantum mechanics. The reviewed Q6 source is largely Fortran with serial and MPI build options. Qprep uses libraries/parameters and produces topology; Qdyn uses MD and FEP definitions; Qfep analyzes energy files and applies offsets/couplings. The Q6 manual documents both spherical and periodic boundaries and more than two EVB states.

Sources: Q6 README and manual, commit d993af2; Marelius et al., 1998

## 12. EVB with Q versus EVB with OpenMM

Compare the EVB method independently from its implementation. Both can support mapped FEP and EVB reconstruction, but available features and conventions must be checked at specific versions. OpenMM offers programmable custom forces and accelerated platforms; Q supplies a longstanding specialized EVB/FEP workflow. No claim is made that this repository has reproduced a Q result. Cross-engine validation requires matched Hamiltonians and energy/force tests, not just matching alpha and H12.

Sources: Q6 manual; pinned EVBOpenMM source; see COMPARISON.md

## 13. Choose the implementation for the question

Q parameters cannot simply be copied into an OpenMM System. Check harmonic prefactors, angle/torsion forms, LJ sigma versus radius conventions, mixing rules, exclusions and 1–4 scaling, soft reactive pairs, constraints, boundary conditions and energy-gap sign. Q6 also supports periodic boundaries; OpenMM is not restricted to PME. MPI availability is not the same as verified GPU acceleration. This workshop runs only the OpenMM route; the Q comparison is instructional, not a second tested practical.

Sources: Q6 force-field and boundary documentation; COMPARISON.md

## 14. Our exact water reaction: seven atoms

Show the atom labels and ask participants to identify the moving proton. Spectator hydrogens remain on their original oxygens. This is not the old neutral-water autoionization reaction 2 H2O → OH− + H3O+. Equivalent endpoint environments justify alpha = 0, but do not establish two physical basins or a central transition state. The new primary structural-coordinate check examines proton sharing and O–O dependence; the current toy potential fails that intended physical check. A bulk-water test requires a distinct documented model such as the Voth MS-EVB reference, not this cluster. Bulk water, other proton-relay mechanisms, and literature intrinsic barriers are distinct systems.

Sources: Water_Bond_EVB_Test inputs and model audit

## 15. Install before the practical

Use HANDS_ON.md for exact Conda commands, the verified upstream EVBOpenMM source and pinned commit. Do not use the authoring environment to install dependencies into a participant system. Reuse a healthy existing environment. No GPU or CUDA toolkit is required for the Reference-platform lab. No Matplotlib, six or python-pptx is needed to run and view the main exercise. A network is needed for initial installation, not for the installed local exercise.

Sources: Water_Bond_EVB_Test/environment.yml; HANDS_ON.md

## 16. The 30-minute practical

Installation must be completed beforehand. Run the current Voth-demo commands in HANDS_ON.md, with native compilation done as pre-work if repeating calibration. Skip the optional timestep experiment during the 30-minute class; explain its saved evidence instead. Do not wait more than five minutes on an installation or compute problem: switch to bundled profiles. The old toy FEP timing examples do not predict the new native-build cost; the prebuilt-calibration OpenMM scan needs no native compilation. Other hardware may differ.

Sources: HANDS_ON.md; recorded validation evidence

## 17. The same staged commands, Voth by default

Use the exact staged water_protocol.py commands in HANDS_ON.md. prepare writes the model, relax minimizes diabatic starts, fep runs dynamics, diagnose checks overlap and bins, fit performs native-reference fitting, and profile reweights the sampled EVB target. Voth is the default; the toy needs --model legacy. The sampled case fixes O positions and spectator framework; only H2 moves. A far wall defines a finite cluster domain and was inactive in the pilot. Coupling-assisted mapping improves support and is removed by MBAR, using actual variable H12 per frame. This is not the relaxed potential scan or bulk water. calibrate_voth_water.py --open repeats the native-reference fit and should be prepared before class because its first run downloads/builds pinned native sources. The fit recovers amplitude -21.064268 kcal/mol from a starting magnitude of 10, plus a shared energy origin numerically zero. Forces are never fitted. Native gas comparison requires an explicitly recorded legacy cut-pair initialization patch; this is not experimental or full bulk-water validation. Existing toy FEP records are never relabeled as Voth results.

Sources: calibration.json; native held-out energies and forces

## 18. Exactly what to edit for longer Voth sampling

These settings now control Voth mapping-FEP, not the retired toy. Step counts are per window and replica. An explicit lambda_schedule overrides lambda_windows. The default pilot uses 21 windows, 1000 equilibration and 8000 production steps, interval10, 0.25 fs, friction5/ps and one seed, 101. More samples do not guarantee convergence. Only H2 moves in the declared fixed framework; do not present this as flexible/bulk water. sample_interval is saving frequency, not simulated duration. The standalone static run_voth_water.py still uses configs/voth_water_scan.json and does no MD.

Sources: configs/voth_fep.json; SETTINGS.md

## 19. How much simulation are you asking for?

These are the current Voth conditional-mapping settings. Simulation time and saved frame count scale with windows, seeds and steps. The sampling bridge is -abs(H12); MBAR explicitly removes it and targets the original lower EVB energy plus the declared far wall. The bridge is not a fitted physical barrier. A short 1 ps NVE screen passed at lambda 1, .5 and 0 for 0.25 fs. This is an integration screen, not a general timestep-convergence or bulk validation. The standalone relaxed coordinate scan requests no MD time.

Sources: configs/voth_fep.json; staged 0.25 fs NVE screen

## 20. Read the outputs using their actual meaning

The staged demo runs real mapping-window dynamics. Its 16800-record pilot had 39 resolved bins, no internal gaps, converged MBAR, minimum neighbor overlap about .104, no detected additional native states and zero wall energy. There is only one seed, so this does not establish repeatability or convergence. Importance-weight ESS is not autocorrelation corrected. Keep gaps visible in other runs. The native fit is independent of the PMF: it never fits a chosen barrier. The exported XML contains the matched two-state force model. Native files/hashes and the compatibility patch are recorded by the full calibration command. The staged PMF is plotted on the energy-gap coordinate. The standalone relaxed potential scan uses delta; the two observables/constraints must not be conflated. A central peak is not forced to zero; at the shortest O–O distance it is a minimum instead. Individual slice baselines are not activation free energies.

Sources: Voth staged sampling.json and sampled PMF

## 21. The reference model depends on O–O distance

These are actual Voth-reference-matched model outputs with all 183 spectator optimizations passing and no active spectator bounds. The grid extent is increased at longer O–O distance so the minima are resolved. Each curve fixes O positions and the axial bridging proton, then relaxes four spectator H atoms. It is a classical local potential slice, not a free-energy PMF, spectrum, quantum proton distribution or unconstrained equilibrium. The increase at 0.30 nm is not an enzyme target or failed attempt to force all water barriers low. Exact constraint/environment definitions matter.

Sources: Native-reference-calibrated scan; fixed O–O and delta

## 22. What calibration actually fitted

The amplitude multiplies a geometry-dependent function, so it is neither a constant H12 nor a barrier. Fit targets are native potential energies at 15 geometries. Five initial amplitude magnitudes (5, 10, 15, 25, 35) are crossed with common origins (-5, 0, 5), giving 15 optimizer starts. All recover the same native amplitude. Select on training cost only; held-out forces/energies are never used for tuning. A common energy origin is not the relative state offset. Twelve perturbed geometries are held out and forces are not in the objective. Additional relaxed configurations and XML replay are checked. Errors near floating-point precision establish implementation agreement, not physical accuracy, parameter uncertainty or bulk transferability. Native source has a gas-mode warning and needs a documented cut-pair compatibility patch. Source paper quantitative/spectral data have not been independently read here. The coefficients/equations are matched to the versioned official implementation.

Sources: Official Voth RAPTOR source; VOTH_REFERENCE_CALIBRATION.md

## 23. Transfer the workflow to PETase / MHETase

PETase hydrolyzes PET and MHETase hydrolyzes MHET; they are distinct enzymes. The current repository focuses on WT MHETase deacylation. A serine-hydrolase mechanism can involve acylation, deacylation, tetrahedral intermediates and histidine-mediated proton relay. The required number of states depends on the chosen elementary step and evidence; do not assume a two-state water toy captures it. Compare like-for-like WT/mutant models and maintain a consistent parameterization policy.

Sources: Repository README; WT_OpenMM_Start/amber_lane/README.md

## 24. What is ready, and what still needs work?

For MHETase the supplied endpoint Systems contain 84699 particles each with matching mapped masses and total charge −10 e. Important blockers: large initial forces/geometry contacts, absent explicit neutralizing ions, two aromatic improper warnings, incomplete reactive soft-pair/cutoff parameters, path fidelity and unfitted EVB parameters. Do not launch enzyme production from these files. Ask participants to name one sampling check and one chemistry check before starting the practical.

Sources: WT_OpenMM_Start/amber_lane/README.md; physical-reference requirements

## 25. Quick reference: installations

This appendix is a checklist. See HANDS_ON.md for complete commands and import checks. Q is not required for the OpenMM exercise. A separate validated Q practical would require force-field libraries, topology and FEP files for the same reaction, not only a compiler. GPU drivers are optional for this Reference-platform exercise. Build slide files only if authoring: python-pptx, reportlab, matplotlib and Pillow.

Sources: Environment YAML; Q6 README; HANDS_ON.md

## 26. Quick reference: configuration files

The new parameter JSON contains the complete checked two-water restriction and the config controls its scan grid. The native-reference fit and conditional PMF are separate. The historical toy model requires --model legacy. Do not mix their parameters or FEP outputs. configs/trial_relax.json controls minimizer iterations, not FEP duration. configs/fit_targets.template.json stores targets but its physical barrier remains null. If a user passes outputs/configs/fep.json on --config then that file, not the trial file, controls their run.

Sources: SETTINGS.md; active --config argument is authoritative

## 27. Quick reference: troubleshooting

Use python -m pip check and inspect imported module paths. EVBOPENMM_SRC is an installation path only once the package is installed. No six.moves or matplotlib import is needed for the main SVG. Validate JSON with python -m json.tool; no trailing commas or extra brackets. Avoid changing thresholds or smoothing simply to pass a diagnostic. Commands and fallback evidence are in the practical guide.

Sources: HANDS_ON.md troubleshooting

## 28. References and reproducibility

Q6 source/manual was checked at d993af2a20623fcf9dc867341fb6902d395c0ec9; EVBOpenMM at dedf301eb9b0021a4be200327cea53f5b7f034c6. OpenMM validation used 8.6.1, Python3.12. The Guthrie SI table has not been verified. Attribute the synthetic EVB and overlap figures as teaching schematics; recorded profile figures derive from the bundled software-test data. Slides 25–29 are optional reference slides.

Sources: SOURCES.md; workshop data provenance

## 29. Reference calibration does not equal bulk validation

The Voth implementation source at 4e6d4f8 and LAMMPS at 7d5fc35 were built reproducibly. The seven-atom restriction has no environment, hence no exchange-charge/environment contribution. Native comparison checks exactly two states and restores a legacy cut-pair initializer while retaining the upstream gas-mode warning. The unmodified periodic 770-atom example ran 100 NVE steps at 0.5 fs (0.05 ps), initially using 26 states; this is not equilibrium/transport validation. The complete multistate solvent model is not ported to OpenMM. Experimental cluster spectra and nuclear quantum behavior need separate references/treatment. Do not transfer water coefficients to MHETase.

Sources: Native build/calibration records; full scope in VOTH_REFERENCE_CALIBRATION.md
