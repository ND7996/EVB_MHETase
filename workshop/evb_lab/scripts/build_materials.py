#!/usr/bin/env python3
"""Rebuild the editable PowerPoint, slide PDF, notes and teaching figures.
Authoring-only dependencies: python-pptx, reportlab, matplotlib, Pillow.
Run from any directory; participant simulations do not need these packages.
"""
from pathlib import Path
import os, csv, math, textwrap, json
os.environ.setdefault('MPLCONFIGDIR','/tmp/evb-lab-mpl')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from PIL import Image
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
ROOT=Path(__file__).resolve().parents[1]
ASSETS=ROOT/'assets'
BG='#102637'; FG='#F3F5F4'; MUTED='#B5C8D1'; TEAL='#5BD6C4'; GOLD='#F1BD68'; CARD='#19384B'
FONT='/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'
BOLD='/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'
pdfmetrics.registerFont(TTFont('DV',FONT)); pdfmetrics.registerFont(TTFont('DVB',BOLD))

# Teaching-only analytic curves: never represented as measured MD free energies.
x=np.linspace(-1.65,1.65,500); vr=9*(x+1)**2; vp=9*(x-1)**2
fig,ax=plt.subplots(figsize=(8,4.8),layout='constrained')
ax.plot(x,vr,'--',color='#147d92',label='Reactant description V_R')
ax.plot(x,vp,'--',color='#c67c18',label='Product description V_P')
for h,c in [(1,'#8d67a8'),(5,'#147052')]:
 e=(vr+vp)/2-np.sqrt((vr-vp)**2/4+h*h)
 ax.plot(x,e,lw=2.3,color=c,label=f'Lower EVB energy, H₁₂ = {h}')
ax.set(ylim=(-5,24),xlabel='Illustrative structural coordinate (arbitrary)',ylabel='Potential energy (arbitrary units)',title='Analytic teaching example — not an MD free-energy profile')
ax.legend(frameon=False,fontsize=9); ax.grid(alpha=.15); ax.spines[['top','right']].set_visible(False)
fig.savefig(ASSETS/'evb_mixing.png',dpi=170); plt.close(fig)
fig,ax=plt.subplots(figsize=(8,4.8),layout='constrained')
for center,c in zip(np.linspace(-4,4,7),plt.cm.viridis(np.linspace(.1,.9,7))):
 xx=np.linspace(-7,7,450); yy=np.exp(-.5*((xx-center)/1.0)**2)
 ax.plot(xx,yy,c=c,lw=2)
ax.set(xlabel='Energy-gap coordinate (schematic)',ylabel='Relative probability',title='Neighboring mapping windows must overlap')
ax.text(.03,.91,'Schematic distributions, not simulation data',transform=ax.transAxes,fontsize=10)
ax.grid(alpha=.15); ax.spines[['top','right']].set_visible(False)
fig.savefig(ASSETS/'window_overlap.png',dpi=170); plt.close(fig)

SLIDES=[]
def slide(title,body,notes,section='FOUNDATIONS',figure=None,source='EVB theory; full references in SOURCES.md',takeaway=None):
 SLIDES.append(dict(title=title,body=body,notes=notes,section=section,figure=figure,source=source,takeaway=takeaway))
slide('From molecular motion to chemical reactions',[
 'EVB with OpenMM and Q',
 'Erasmus laboratory workshop',
 '30-minute introduction + 30-minute practical',
 'Water software test → a route toward enzyme studies'],
 'Welcome participants. Ask who has run molecular dynamics before. State the teaching goal: understand the model, execute a small workflow, and judge what the output can support. The enzyme application in this repository is MHETase deacylation; PETase is a distinct enzyme and would need its own model. The force model is native-reference matched; its staged PMF is conditional on a fixed framework. Experimental/bulk-water validation is separate.',section='WELCOME',source='Repository state: 9 November 2026')
slide('What you will be able to do',[
 'Explain EVB without treating it as a black box.',
 'Distinguish OpenMM, EVBOpenMM, and Q.',
 'Run the original staged commands with Voth as default.',
 'Find the exact file and parameters for longer sampling.'],
 'Agenda: slides 1–9 foundations (~10 min), 10–13 software comparison (~5 min), 14–20 demonstration and settings (~9 min), 21–24 interpretation and enzyme transfer (~6 min). Appendix slides are reference material rather than extra speaking time. Installation happens before the practical.',section='WELCOME')
slide('Why ordinary MD does not describe this reaction',[
 'Molecular dynamics moves atoms using forces from a potential.',
 'A usual fixed-topology force field keeps a chosen bond graph.',
 'A proton-transfer reaction changes that graph and its charges.',
 'We need a reactive model as well as molecular sampling.'],
 'MD is a sampling procedure, not automatically a chemistry model. Standard biomolecular force fields usually keep covalent topology fixed. OpenMM supports custom interactions, but installing it does not automatically supply a reactive potential. Do not confuse reaction free energy with binding free energy.',source='OpenMM user guide; EVB reviews')
slide('EVB: mix alternative bonding descriptions',[
 'Empirical Valence Bond = EVB.',
 'State R describes reactant-like bonds and charges.',
 'State P describes product-like bonds and charges.',
 'Coupling mixes these descriptions into a reactive energy surface.'],
 'A diabatic state is a chemical bonding description, not a separate set of atoms and not necessarily an excited electronic state. Both energies are evaluated at the same nuclear coordinates. EVB uses empirically parameterized force-field-like diagonal energies and a coupling. It is not a full electronic-structure calculation at every MD step.')
slide('The smallest EVB Hamiltonian',[
 'H(x) = [[V_R(x), H₁₂], [H₁₂, V_P(x) + α]]',
 'V_R and V_P: energies of the two bonding descriptions.',
 'α: relative state energy offset; H₁₂: mixing strength.',
 'The lower eigenvalue E₋ gives the reactive EVB potential.'],
 'One state offset is chosen as the energy reference. The lower eigenvalue is (V_R + V_P + alpha)/2 minus sqrt((V_R − V_P − alpha)^2/4 + H12^2). Alpha influences thermodynamics but is not generally numerically identical to the reaction free energy; entropy and environmental sampling also contribute. A constant H12 is the simple case; coordinate-dependent couplings are possible. Here symmetric exchange requires alpha = 0.')
slide('Mixing changes the potential surface',[
 'Uncoupled descriptions cross.',
 'Coupling produces a smooth lower surface.',
 'Changing H₁₂ changes mixing and the barrier.',
 'A lower curve alone does not validate the chemistry.'],
 'This figure is a deliberately synthetic analytic example in arbitrary units. Do not read a physical water barrier from it. Increasing coupling lowers the lower eigenvalue especially near the crossing; the resulting barrier relative to a basin depends on the full model. Potential energy and sampled free energy are different quantities.',figure='evb_mixing.png',takeaway='Analytic illustration; not measured simulation results.')
slide('Potential energy is not free energy',[
 'E(x): energy of one molecular configuration.',
 'G(ξ): free energy after sampling many configurations.',
 'ΔG‡ = G_transition region − G_reactant basin.',
 'ΔG° = G_product basin − G_reactant basin.'],
 'A reaction-coordinate free-energy profile includes environmental and configurational contributions integrated over other degrees of freedom. The peak of an energy-minimized scan is not automatically an activation free energy. Basin definitions, projection and binning affect extracted numerical values. A projected barrier is not automatically a rate constant; dynamical recrossing and proton quantum effects may matter.')
slide('How we sample: mapping windows',[
 'Uλ = λ V_R + (1 − λ) V_P − |H₁₂| + U_wall.',
 'λ runs from 1 (R weighting) to 0 (P weighting).',
 'Equilibrate and sample each intermediate window.',
 'MBAR removes the sampling bias to recover the EVB target.'],
 'The current staged sampler uses coupling-assisted mapping: lambda V_R +(1-lambda) V_P -abs(H12) + wall. It is not an unbiased ground-state trajectory or the unassisted Q-style linear potential. The bias improves central support and is removed with per-frame MBAR weights targeting the true lower variable-coupling EVB energy plus the same wall. Different window potentials are legitimate only with the correct reweighting. FEP trajectory hopping times are not physical reaction rates. A lambda value is a sampling control, not elapsed reaction time or a proton position. The new workflow uses multistate likelihood/MBAR reweighting; the legacy/Q-style example uses adjacent-window FEP conventions. Other EVB implementations can use related or different protocols.',source='Voth staged sampler; Shirts & Chodera (2008); Q6 manual')
slide('A broken profile is a sampling warning',[
 'Energy-gap coordinate: ξ = V_R − V_P in saved records.',
 'Overlapping windows connect the sampled regions.',
 'Too few usable samples leave unresolved bins.',
 'Add sampling where needed; do not draw invented bridges.'],
 'The pinned sampler uses coefficients [1, −1]. Reactant-like geometries tend to have negative gap because V_R is lower. A nonzero state offset changes the shifted gap convention. Sign conventions vary across tools and must be documented. This figure is schematic, not raw histograms. More windows help overlap; longer dynamics help local equilibration, but neither guarantees convergence or a correct force field.',figure='window_overlap.png',source='Pinned EVBOpenMM system.py; Q6 manual, Qfep6 section')
slide('OpenMM: the simulation engine',[
 'OpenMM is a toolkit for molecular simulation.',
 'Python controls systems, forces, integrators, and analysis.',
 'Supported platforms include CPU and GPU backends.',
 'EVBOpenMM or custom code supplies an EVB model/workflow.'],
 'OpenMM has a high-performance core and a Python API. A System defines particles and forces; an Integrator defines propagation; a Context combines these with a compute platform. GPU availability depends on installation, drivers, precision and force support. This seven-atom tutorial deliberately uses Reference; GPU speedup is not promised. EVBOpenMM is a separate project, not the name of a built-in OpenMM force field.',section='Q AND OPENMM',source='OpenMM user guide; Eastman et al., 2017; EVBOpenMM source')
slide('Q: a package built for free-energy work',[
 'Q supports EVB, FEP, and other molecular-simulation methods.',
 'Qprep6: topology and system preparation.',
 'Qdyn6: dynamics and energy sampling.',
 'Qfep6: free-energy and EVB profile analysis.'],
 'Q here means the molecular dynamics package developed in the Åqvist/Kamerlin community, not a synonym for quantum mechanics. The reviewed Q6 source is largely Fortran with serial and MPI build options. Qprep uses libraries/parameters and produces topology; Qdyn uses MD and FEP definitions; Qfep analyzes energy files and applies offsets/couplings. The Q6 manual documents both spherical and periodic boundaries and more than two EVB states.',section='Q AND OPENMM',source='Q6 README and manual, commit d993af2; Marelius et al., 1998')
slide('EVB with Q versus EVB with OpenMM',[
 'Shared physics: bonding states, offsets, coupling, sampling.',
 'Q: Qprep → Qdyn → Qfep; specialized file-based workflow.',
 'Here: native-checked OpenMM forces → Python/MBAR analysis.',
 'Same method does not guarantee identical numerical results.'],
 'Compare the EVB method independently from its implementation. Both can support mapped FEP and EVB reconstruction, but available features and conventions must be checked at specific versions. OpenMM offers programmable custom forces and accelerated platforms; Q supplies a longstanding specialized EVB/FEP workflow. No claim is made that this repository has reproduced a Q result. Cross-engine validation requires matched Hamiltonians and energy/force tests, not just matching alpha and H12.',section='Q AND OPENMM',source='Q6 manual; pinned EVBOpenMM source; see COMPARISON.md')
slide('Choose the implementation for the question',[
 'Existing validated Q model? Preserve its conventions first.',
 'Need Python integration or custom forces? Assess OpenMM.',
 'Compare force terms, units, electrostatics, and boundaries.',
 'Benchmark correctness before discussing speed.'],
 'Q parameters cannot simply be copied into an OpenMM System. Check harmonic prefactors, angle/torsion forms, LJ sigma versus radius conventions, mixing rules, exclusions and 1–4 scaling, soft reactive pairs, constraints, boundary conditions and energy-gap sign. Q6 also supports periodic boundaries; OpenMM is not restricted to PME. MPI availability is not the same as verified GPU acceleration. This workshop runs only the OpenMM route; the Q comparison is instructional, not a second tested practical.',section='Q AND OPENMM',source='Q6 force-field and boundary documentation; COMPARISON.md')
slide('Our exact water reaction: seven atoms',[
 'H₃O⁺(O1) + H₂O(O2) ⇌ H₂O(O1) + H₃O⁺(O2)',
 'Proton H2 transfers: break O1–H2; form O2–H2.',
 'Charge +1; R/P are bonding descriptions, not proven basins.',
 'Isolated cluster software test; not bulk-water transport.'],
 'Show the atom labels and ask participants to identify the moving proton. Spectator hydrogens remain on their original oxygens. This is not the old neutral-water autoionization reaction 2 H2O → OH− + H3O+. Equivalent endpoint environments justify alpha = 0, but do not establish two physical basins or a central transition state. The new primary structural-coordinate check examines proton sharing and O–O dependence; the current toy potential fails that intended physical check. A bulk-water test requires a distinct documented model such as the Voth MS-EVB reference, not this cluster. Bulk water, other proton-relay mechanisms, and literature intrinsic barriers are distinct systems.',section='LIVE DEMONSTRATION',figure='mechanism.png',source='Water_Bond_EVB_Test inputs and model audit')
slide('Install before the practical',[
 'Conda + Git + Python 3.12.',
 'OpenMM 8.6.1, NumPy, SciPy, and pip via environment.yml.',
 'Install the separately pinned EVBOpenMM checkout with pip.',
 'C++ and make are needed only for a native reference rebuild.'],
 'Use HANDS_ON.md for exact Conda commands, the verified upstream EVBOpenMM source and pinned commit. Do not use the authoring environment to install dependencies into a participant system. Reuse a healthy existing environment. No GPU or CUDA toolkit is required for the Reference-platform lab. No Matplotlib, six or python-pptx is needed to run and view the main exercise. A network is needed for initial installation, not for the installed local exercise.',section='LIVE DEMONSTRATION',source='Water_Bond_EVB_Test/environment.yml; HANDS_ON.md')
slide('The 30-minute practical',[
 '0–5 min: activate environment and identify the model.',
 '5–15 min: prepare, relax, and run Voth mapping-FEP.',
 '15–23 min: diagnose, reference-fit, and plot the PMF.',
 '23–30 min: inspect settings and discuss scope.'],
 'Installation must be completed beforehand. Run the current Voth-demo commands in HANDS_ON.md, with native compilation done as pre-work if repeating calibration. Skip the optional timestep experiment during the 30-minute class; explain its saved evidence instead. Do not wait more than five minutes on an installation or compute problem: switch to bundled profiles. The old toy FEP timing examples do not predict the new native-build cost; the prebuilt-calibration OpenMM scan needs no native compilation. Other hardware may differ.',section='LIVE DEMONSTRATION',source='HANDS_ON.md; recorded validation evidence')
slide('The same staged commands, Voth by default',[
 'water_protocol.py --mode prepare / relax',
 'water_protocol.py --mode fep / diagnose',
 'water_protocol.py --mode fit: native-reference calibration',
 'water_protocol.py --mode profile: sampled conditional PMF'],
 'Use the exact staged water_protocol.py commands in HANDS_ON.md. prepare writes the model, relax minimizes diabatic starts, fep runs dynamics, diagnose checks overlap and bins, fit performs native-reference fitting, and profile reweights the sampled EVB target. Voth is the default; the toy needs --model legacy. The sampled case fixes O positions and spectator framework; only H2 moves. A far wall defines a finite cluster domain and was inactive in the pilot. Coupling-assisted mapping improves support and is removed by MBAR, using actual variable H12 per frame. This is not the relaxed potential scan or bulk water. calibrate_voth_water.py --open repeats the native-reference fit and should be prepared before class because its first run downloads/builds pinned native sources. The fit recovers amplitude -21.064268 kcal/mol from a starting magnitude of 10, plus a shared energy origin numerically zero. Forces are never fitted. Native gas comparison requires an explicitly recorded legacy cut-pair initialization patch; this is not experimental or full bulk-water validation. Existing toy FEP records are never relabeled as Voth results.',section='LIVE DEMONSTRATION',source='calibration.json; native held-out energies and forces')
slide('Exactly what to edit for longer Voth sampling',[
 'File: configs/voth_fep.json',
 'production_steps: 8000 → 16000 or more per window.',
 'equilibration_steps: 1000 → 2000; add windows where needed.',
 'replica_seeds: [101] → [101, 202] for repeatability.'],
 'These settings now control Voth mapping-FEP, not the retired toy. Step counts are per window and replica. An explicit lambda_schedule overrides lambda_windows. The default pilot uses 21 windows, 1000 equilibration and 8000 production steps, interval10, 0.25 fs, friction5/ps and one seed, 101. More samples do not guarantee convergence. Only H2 moves in the declared fixed framework; do not present this as flexible/bulk water. sample_interval is saving frequency, not simulated duration. The standalone static run_voth_water.py still uses configs/voth_water_scan.json and does no MD.',section='LIVE DEMONSTRATION',source='configs/voth_fep.json; SETTINGS.md')
slide('How much simulation are you asking for?',[
 'Time = windows × replicas × (equilibration + production) × dt.',
 'Pilot: 21 × 1 × 9000 × 0.25 fs = 47.25 ps.',
 'Recorded frames: 21 × 8000 / 10 = 16,800.',
 'Saved frames are correlated; frame count ≠ independent samples.'],
 'These are the current Voth conditional-mapping settings. Simulation time and saved frame count scale with windows, seeds and steps. The sampling bridge is -abs(H12); MBAR explicitly removes it and targets the original lower EVB energy plus the declared far wall. The bridge is not a fitted physical barrier. A short 1 ps NVE screen passed at lambda 1, .5 and 0 for 0.25 fs. This is an integration screen, not a general timestep-convergence or bulk validation. The standalone relaxed coordinate scan requests no MD time.',section='LIVE DEMONSTRATION',source='configs/voth_fep.json; staged 0.25 fs NVE screen')
slide('Read the outputs using their actual meaning',[
 'diagnostics/sampling.json: overlap, bins and closure.',
 'fit/calibration.json: native fit and all starting guesses.',
 'profile/evb_profile.svg: sampled energy-gap PMF.',
 'Conditional cluster PMF; not a bulk-water barrier.'],
 'The staged demo runs real mapping-window dynamics. Its 16800-record pilot had 39 resolved bins, no internal gaps, converged MBAR, minimum neighbor overlap about .104, no detected additional native states and zero wall energy. There is only one seed, so this does not establish repeatability or convergence. Importance-weight ESS is not autocorrelation corrected. Keep gaps visible in other runs. The native fit is independent of the PMF: it never fits a chosen barrier. The exported XML contains the matched two-state force model. Native files/hashes and the compatibility patch are recorded by the full calibration command. The staged PMF is plotted on the energy-gap coordinate. The standalone relaxed potential scan uses delta; the two observables/constraints must not be conflated. A central peak is not forced to zero; at the shortest O–O distance it is a minimum instead. Individual slice baselines are not activation free energies.',section='LIVE DEMONSTRATION',figure='voth_mapping_fep.png',source='Voth staged sampling.json and sampled PMF')
slide('The reference model depends on O–O distance',[
 '0.24 nm: shared-proton center is the slice minimum.',
 '0.27 nm: center is ~2.542 kcal/mol above the slice minima.',
 '0.30 nm: the corresponding height is ~18.225 kcal/mol.',
 'These are constrained potential differences, not universal barriers.'],
 'These are actual Voth-reference-matched model outputs with all 183 spectator optimizations passing and no active spectator bounds. The grid extent is increased at longer O–O distance so the minima are resolved. Each curve fixes O positions and the axial bridging proton, then relaxes four spectator H atoms. It is a classical local potential slice, not a free-energy PMF, spectrum, quantum proton distribution or unconstrained equilibrium. The increase at 0.30 nm is not an enzyme target or failed attempt to force all water barriers low. Exact constraint/environment definitions matter.',section='INTERPRETATION',figure='voth_reference_calibration.png',source='Native-reference-calibrated scan; fixed O–O and delta',takeaway='No barrier was fitted to a convenient few-kcal number.')
slide('What calibration actually fitted',[
 'Amplitude A: −21.064268 kcal/mol in H12(R,q).',
 'A common energy zero was fitted; relative state offset = 0.',
 '15 starting combinations recover the same native amplitude.',
 'This is model-reference recovery, not a new experiment fit.'],
 'The amplitude multiplies a geometry-dependent function, so it is neither a constant H12 nor a barrier. Fit targets are native potential energies at 15 geometries. Five initial amplitude magnitudes (5, 10, 15, 25, 35) are crossed with common origins (-5, 0, 5), giving 15 optimizer starts. All recover the same native amplitude. Select on training cost only; held-out forces/energies are never used for tuning. A common energy origin is not the relative state offset. Twelve perturbed geometries are held out and forces are not in the objective. Additional relaxed configurations and XML replay are checked. Errors near floating-point precision establish implementation agreement, not physical accuracy, parameter uncertainty or bulk transferability. Native source has a gas-mode warning and needs a documented cut-pair compatibility patch. Source paper quantitative/spectral data have not been independently read here. The coefficients/equations are matched to the versioned official implementation.',section='INTERPRETATION',source='Official Voth RAPTOR source; VOTH_REFERENCE_CALIBRATION.md')
slide('Transfer the workflow to PETase / MHETase',[
 'Define the catalytic step, protonation states, and atom map.',
 'Prepare matched, solvated R/P systems and reactive terms.',
 'Validate reference chemistry before transferring calibration.',
 'Then sample replicas, test convergence, and compare variants.'],
 'PETase hydrolyzes PET and MHETase hydrolyzes MHET; they are distinct enzymes. The current repository focuses on WT MHETase deacylation. A serine-hydrolase mechanism can involve acylation, deacylation, tetrahedral intermediates and histidine-mediated proton relay. The required number of states depends on the chosen elementary step and evidence; do not assume a two-state water toy captures it. Compare like-for-like WT/mutant models and maintain a consistent parameterization policy.',section='ENZYME ROADMAP',source='Repository README; WT_OpenMM_Start/amber_lane/README.md')
slide('What is ready, and what still needs work?',[
 'Ready: small runnable workflow, mapping audit, diagnostics, plotting.',
 'Water: cluster reference matching done; experiment/bulk pending.',
 'MHETase: endpoint candidates exist; preparation is incomplete.',
 'Deliverable today: reproducible reference matching and scope.'],
 'For MHETase the supplied endpoint Systems contain 84699 particles each with matching mapped masses and total charge −10 e. Important blockers: large initial forces/geometry contacts, absent explicit neutralizing ions, two aromatic improper warnings, incomplete reactive soft-pair/cutoff parameters, path fidelity and unfitted EVB parameters. Do not launch enzyme production from these files. Ask participants to name one sampling check and one chemistry check before starting the practical.',section='ENZYME ROADMAP',source='WT_OpenMM_Start/amber_lane/README.md; physical-reference requirements')
slide('Quick reference: installations',[
 'Main lab: Conda, Git, Python, OpenMM, NumPy, SciPy, pip, EVBOpenMM.',
 'Viewing: browser or SVG-capable image viewer.',
 'Optional figures: Matplotlib; optional enzyme viewer: PyMOL/VMD.',
 'Q comparison only: separate Q6 build, gfortran; MPI if selected.'],
 'This appendix is a checklist. See HANDS_ON.md for complete commands and import checks. Q is not required for the OpenMM exercise. A separate validated Q practical would require force-field libraries, topology and FEP files for the same reaction, not only a compiler. GPU drivers are optional for this Reference-platform exercise. Build slide files only if authoring: python-pptx, reportlab, matplotlib and Pillow.',section='APPENDIX',source='Environment YAML; Q6 README; HANDS_ON.md')
slide('Quick reference: configuration files',[
 'configs/voth_fep.json: Voth dynamics and PMF screens.',
 'configs/voth_fit.json: native-reference optimizer starts.',
 'inputs/voth_msevb32_cluster_parameters.json: coefficients.',
 'configs/voth_water_scan.json: separate static scan only.'],
 'The new parameter JSON contains the complete checked two-water restriction and the config controls its scan grid. The native-reference fit and conditional PMF are separate. The historical toy model requires --model legacy. Do not mix their parameters or FEP outputs. configs/trial_relax.json controls minimizer iterations, not FEP duration. configs/fit_targets.template.json stores targets but its physical barrier remains null. If a user passes outputs/configs/fep.json on --config then that file, not the trial file, controls their run.',section='APPENDIX',source='SETTINGS.md; active --config argument is authoritative')
slide('Quick reference: troubleshooting',[
 'Import error? Check active Conda environment and pip installation.',
 'Old model hash? Use fresh outputs and repeat preparation.',
 'Missing bins? Inspect overlap; add targeted windows / sampling.',
 'High barrier with good sampling? Reassess the physical model.'],
 'Use python -m pip check and inspect imported module paths. EVBOPENMM_SRC is an installation path only once the package is installed. No six.moves or matplotlib import is needed for the main SVG. Validate JSON with python -m json.tool; no trailing commas or extra brackets. Avoid changing thresholds or smoothing simply to pass a diagnostic. Commands and fallback evidence are in the practical guide.',section='APPENDIX',source='HANDS_ON.md troubleshooting')
slide('References and reproducibility',[
 'EVB: Warshel & Weiss (1980); Åqvist & Warshel (1993).',
 'Q: Marelius et al. (1998); Q6 README and manual.',
 'OpenMM: Eastman et al. (2017); OpenMM documentation.',
 'Software versions, source links, and access limits: SOURCES.md.'],
 'Q6 source/manual was checked at d993af2a20623fcf9dc867341fb6902d395c0ec9; EVBOpenMM at dedf301eb9b0021a4be200327cea53f5b7f034c6. OpenMM validation used 8.6.1, Python3.12. The Guthrie SI table has not been verified. Attribute the synthetic EVB and overlap figures as teaching schematics; recorded profile figures derive from the bundled software-test data. Slides 25–29 are optional reference slides.',section='APPENDIX',source='SOURCES.md; workshop data provenance')

slide('Reference calibration does not equal bulk validation',[
 'Two-water model matches native energies and forces.',
 'Native gas comparison requires a recorded compatibility patch.',
 'A 100-step native bulk control is an execution check only.',
 'Experimental and full bulk OpenMM validation remain pending.'],
 'The Voth implementation source at 4e6d4f8 and LAMMPS at 7d5fc35 were built reproducibly. The seven-atom restriction has no environment, hence no exchange-charge/environment contribution. Native comparison checks exactly two states and restores a legacy cut-pair initializer while retaining the upstream gas-mode warning. The unmodified periodic 770-atom example ran 100 NVE steps at 0.5 fs (0.05 ps), initially using 26 states; this is not equilibrium/transport validation. The complete multistate solvent model is not ported to OpenMM. Experimental cluster spectra and nuclear quantum behavior need separate references/treatment. Do not transfer water coefficients to MHETase.',section='APPENDIX',figure='voth_reference_calibration.png',source='Native build/calibration records; full scope in VOTH_REFERENCE_CALIBRATION.md')

# The current teaching workflow uses the independently checked Voth coefficient set.
param='voth_msevb32_cluster_parameters.json'

prs=Presentation(); prs.slide_width=Inches(13.333333); prs.slide_height=Inches(7.5)
pdf=canvas.Canvas(str(ROOT/'EVB_lab_workshop.pdf'),pagesize=(960,540))
pdf.setTitle('EVB with OpenMM and Q — Erasmus laboratory workshop')

def rgb(h): return tuple(int(h.lstrip('#')[i:i+2],16)/255 for i in (0,2,4))
def rect(sl,x,y,w,h,color):
 sh=sl.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x),Inches(y),Inches(w),Inches(h)); sh.fill.solid(); sh.fill.fore_color.rgb=RGBColor.from_string(color[1:]); sh.line.fill.background()
 pdf.setFillColorRGB(*rgb(color)); pdf.rect(x*72,540-(y+h)*72,w*72,h*72,fill=1,stroke=0)

def textbox(sl,x,y,w,h,text,size=20,color=FG,bold=False):
 # Use identical explicit line breaks in PPTX and PDF, based on real font metrics.
 font='DVB' if bold else 'DV'
 lines=[]
 for para in text.split('\n'):
  words=para.split(); line=''
  for word in words:
   candidate=(line+' '+word).strip()
   if pdfmetrics.stringWidth(candidate,font,size)>w*72-3 and line:
    lines.append(line); line=word
   else: line=candidate
  lines.append(line)
 leading=size*1.26
 if len(lines)*leading>h*72+2:
  raise ValueError(f'Text overflow on {text[:70]!r}: {len(lines)*leading:.1f} > {h*72:.1f}')
 shape=sl.shapes.add_textbox(Inches(x),Inches(y),Inches(w),Inches(h)); tf=shape.text_frame; tf.clear(); tf.word_wrap=False
 tf.margin_left=tf.margin_right=tf.margin_top=tf.margin_bottom=0
 for idx,line in enumerate(lines):
  p=tf.paragraphs[0] if idx==0 else tf.add_paragraph(); p.text=line; p.font.name='DejaVu Sans'; p.font.size=Pt(size); p.font.bold=bold; p.font.color.rgb=RGBColor.from_string(color[1:]); p.line_spacing=Pt(leading); p.space_after=Pt(0); p.space_before=Pt(0)
 pdf.setFillColorRGB(*rgb(color)); pdf.setFont(font,size)
 for i,line in enumerate(lines): pdf.drawString(x*72,540-y*72-size-i*leading,line)

def picture(sl,path,x,y,w,h):
 iw,ih=Image.open(path).size; scale=min(w/iw,h/ih); ww,hh=iw*scale,ih*scale; xx=x+(w-ww)/2; yy=y+(h-hh)/2
 sl.shapes.add_picture(str(path), Inches(xx),Inches(yy),width=Inches(ww),height=Inches(hh))
 pdf.drawImage(str(path),xx*72,540-(yy+hh)*72,ww*72,hh*72,mask='auto')

for i,s in enumerate(SLIDES,1):
 sl=prs.slides.add_slide(prs.slide_layouts[6]); rect(sl,0,0,13.333333,7.5,BG)
 rect(sl,.42,.45,.07,.3,TEAL); textbox(sl,.65,.42,11,.34,s['section'],12,TEAL,True)
 textbox(sl,.65,1.04,12,.99,s['title'],29,FG,True)
 if s['figure']:
  rect(sl,6.18,2.2,6.5,4.22,'#FFFFFF'); picture(sl,ASSETS/s['figure'],6.23,2.24,6.4,4.12)
  width=5.05; step=1.03; size=17.4
 else:
  width=11.2; step=1.00; size=21
 for j,line in enumerate(s['body']):
  rect(sl,.69,2.29+j*step,.065,.065,TEAL if j<3 else GOLD)
  textbox(sl,.95,2.18+j*step,width,.98,line,size,FG)
 if s.get('takeaway'): textbox(sl,.95,6.38,11.65,.3,s['takeaway'],12,GOLD,True)
 rect(sl,.65,6.96,12.02,.012,'#365364')
 textbox(sl,.65,7.08,11.4,.24,s['source'],8.2,MUTED)
 textbox(sl,12.12,7.06,.65,.28,f'{i:02d}',10,TEAL,True)
 sl.notes_slide.notes_text_frame.text=s['notes']+'\n\nSources: '+s['source']
 pdf.showPage()
prs.save(ROOT/'EVB_lab_workshop.pptx'); pdf.save()
notes=['# Speaker notes — EVB with OpenMM and Q','', '30-minute talk + 30-minute practical. Slides 1–24 form the talk; 25–29 are appendix references. Installation is pre-work.','']
for i,s in enumerate(SLIDES,1):
 notes += [f'## {i:02d}. {s["title"]}','',s['notes'],'','Sources: '+s['source'],'']
(ROOT/'SPEAKER_NOTES.md').write_text('\n'.join(notes))
(ROOT/'slides_content.json').write_text(json.dumps(SLIDES,indent=2,ensure_ascii=False)+'\n')
print(f'Built {len(SLIDES)} slides, PDF, notes; model parameters: {param}')
