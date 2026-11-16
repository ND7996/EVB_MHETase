"""Build original EVB teaching slides and figures from executed labelled results."""
from pathlib import Path
import csv,json,math,os,shutil
os.environ.setdefault("MPLCONFIGDIR","/tmp/kemp-workshop-mpl")
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pptx import Presentation
from pptx.util import Inches,Pt
from pptx.dml.color import RGBColor
from reportlab.pdfgen import canvas
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

TOOLS=Path(__file__).resolve().parent;REPO=TOOLS.parents[1];ROOT=REPO/'workshop/kemp_evb';ASSETS=ROOT/'assets';ASSETS.mkdir(exist_ok=True)
DATA=REPO/'Kemp_EVB/demo_results'
shutil.copy2(DATA/'full_enzyme_engineering/diagonal_energies.png',ASSETS/'full_enzyme_result.png')
shutil.copy2(DATA/'source_parameter_comparison/profile.png',ASSETS/'source_parameter_profile.png')
shutil.copy2(DATA/'workshop_parameter_scan/combinations.png',ASSETS/'workshop_parameter_combinations.png')
shutil.copy2(DATA/'workshop_parameter_scan/reading_axes.png',ASSETS/'workshop_axis_explanation.png')
rows=list(csv.DictReader((DATA/'evb_teaching/teaching_evb.csv').open()))
t=[float(r['path_progress']) for r in rows];vr=[float(r['VR_kcal_mol']) for r in rows];vp=[float(r['VP_unshifted_kcal_mol']) for r in rows];e=[float(r['Eminus_kcal_mol']) for r in rows];prob=[float(r['product_state_weight']) for r in rows]
zero=min(e)
fig,axes=plt.subplots(2,1,figsize=(7,6),sharex=True,layout='constrained',gridspec_kw={'height_ratios':[2,1]})
for y,label,color in [(vr,'Reactant diabat','#1769aa'),(vp,'Product diabat','#df7926'),(e,'Lower EVB potential','#34884d')]:axes[0].plot(t,[v-zero for v in y],label=label,color=color,lw=2)
axes[0].set(ylabel='Potential above common zero (kcal/mol)',title='REDUCED Kemp teaching model — not an enzyme PMF');axes[0].legend(fontsize=8);axes[0].grid(alpha=.2)
axes[1].plot(t,prob,color='#34884d');axes[1].set(xlabel='Imposed geometric path (not time or sampled FEP coordinate)',ylabel='Product-state weight',ylim=(0,1));axes[1].grid(alpha=.2)
fig.savefig(ASSETS/'reduced_evb_result.png',dpi=170);plt.close(fig)
# Original chemical bookkeeping schematic, not copied publisher artwork.
fig,ax=plt.subplots(figsize=(10,3.8),layout='constrained');ax.set_axis_off()
ax.text(.04,.86,'REACTANT STATE',fontsize=15,color='#1769aa',weight='bold');ax.text(.59,.86,'PRODUCT STATE',fontsize=15,color='#34884d',weight='bold')
ax.text(.04,.64,'Substrate CH—HT + Asp162 OD1⁻',fontsize=12);ax.text(.04,.43,'Ring N—O intact',fontsize=12);ax.text(.04,.20,'Reactive region charge: −1',fontsize=12)
ax.text(.59,.64,'Asp162 OD1—HT',fontsize=12);ax.text(.59,.43,'Ring opens; nitrile/phenoxide forms',fontsize=12);ax.text(.59,.20,'Reactive region charge: −1',fontsize=12)
ax.annotate('',xy=(.56,.54),xytext=(.44,.54),arrowprops={'arrowstyle':'<->','lw':2});ax.text(.465,.63,'H₁₂',fontsize=15)
fig.suptitle('Kemp elimination: same atoms, two diabatic bonding descriptions',fontsize=14)
fig.savefig(ASSETS/'kemp_states.png',dpi=170);plt.close(fig)

talk_minutes=[2,3,2,3,2,3,3,2,2,2,2,2,2]
assert sum(talk_minutes)==30
slides=[('EVB with Kemp elimination: one method, two engines',
  ['30-minute talk, then30-minute practical.',
   'Understand states, coupling, offsets and mapping/FEP.',
   "Compare the paper's Q6 calculation with an OpenMM adaptation.",
   'Today: saved results and target-matching exercises, not a validated reproduction.'],
  '2 min. Explain what is executable now and distinguish source comparison from workshop target matching.',
  None),
 ('Define the Kemp reaction and mapped states',
  ['Asp162 abstracts the proton from5-nitrobenzisoxazole.',
   'CH-HT and OR-NR break; Asp OD1-HT forms.',
   'Other bonded terms, charges and nonbonded parameters also change.',
   'R/P share the same atoms; the22-atom reactive region has charge −1 in both.'],
  '3 min. Read numerical identities from the FEP. Some source comments have stale residue numbers. The product is ring-opened nitrile/phenoxide plus '
  'protonated Asp.',
  'kemp_states.png'),
 ('What is EVB? What is a diabatic state?',
  ['EVB describes a reaction by mixing classical bonding/charge patterns.',
   'A diabat is one force-field state, not a second set of atoms.',
   'Each state defines bonded terms, charges, LJ and exclusion rules.',
   'Reference calibration and ensemble sampling are needed for free energies.'],
  '2 min. EVB is a model, not a synonym for either Q6 or OpenMM. Explain why a topology can change while particle identities remain mapped.',
  None),
 ('The two-state EVB Hamiltonian',
  ['H = [[V_R, H12], [H12, V_P + alpha]].',
   'Its lower eigenvalue is the coupled ground-state potential.',
   'Eigenvector weights describe state mixing.',
   'The same matrix algebra applies in Q6 and OpenMM.'],
  '3 min. Write E-minus=(VR+VP+alpha-sqrt((VR-VP-alpha)^2+4H12^2))/2. Distinguish an energy evaluation from a free-energy calculation.',
  None),
 ('Coupling, offset and barrier are different quantities',
  ['Alpha sets the relative diabatic energy origin.',
   'H12 mixes the states and opens an avoided crossing.',
   'Neither coefficient is the activation barrier.',
   'Fit independent reference evidence for a physical model; target matching today is a labelled exercise.'],
  '2 min. A single barrier does not identify two parameters. Do not present a per-enzyme target match as independent validation.',
  None),
 ('What are Q6, OpenMM and EVBOpenMM?',
  ['Q6: standalone MD/EVB toolkit, including Qdyn dynamics and QFEP analysis.',
   'OpenMM: programmable MD engine with Python APIs and CPU/GPU kernels.',
   'EVBOpenMM: the added EVB force/model/workflow layer used here.',
   'File formats, analysis, boundaries and precision can differ even when EVB theory is shared.'],
  '3 min. Neither engine inherently selects one force field. This paper chose OPLS for EVB and Amber for separate conventional MD. Q6 is explained, not '
  'installed for the practical.',
  None),
 ('Mapping/FEP and profile reconstruction',
  ['Sample lambda*V_R + (1-lambda)*V_P at several mapping windows.',
   'Save both state energies at every sampled configuration.',
   'Mix energies per frame, then reweight and bin consistently.',
   'Lambda is not physical reaction time or the adiabatic state-mixing weight.'],
  '3 min. Nonlinear operations do not commute: the default source route mixes per-frame energies before exponential bin averaging. A geometric potential scan '
  'is not an enzyme PMF. Coverage, correlation and replicas matter.',
  None),
 ('What the Nature paper simulated',
  ['Conventional MD: Amber ff19SB/GAFF2 with OPC.',
   'EVB: Q6, OPLS-AA, TIP3P, SCAAS sphere and local reaction field.',
   '30 replicas/case;30 ns equilibration;51 windows x200 ps production.',
   'Des27.7-IN computed mean13.2 +/-0.6 kcal/mol; uncertainty is replica SD.'],
  '2 min. These are published settings/results, not the short workshop run. The paper is Listov et al., Nature2025. Experimental apparent barriers derived '
  'from kcat are distinct observables.',
  None),
 ('What this OpenMM example implements',
  ['All6330 atoms and the supplied reactive changes are imported for Des27.7-IN.',
   'Workflow: minimization, heating, equilibration and restartable mapping production.',
   'Boundary changes: direct nonperiodic electrostatics, droplet wall and fixed outer protein.',
   'No Q6 LRF equivalence or converged physical barrier is claimed.'],
  '2 min. Existing dynamics/energy checks establish execution, not whole-Hamiltonian equivalence. The practical uses saved short energies rather than starting '
  'long MD.',
  None),
 ('Recovered parameters and energy conventions',
  ['Archived qfep.inp: constant H12=100.4 and native alpha = -110 kcal/mol.',
   'Reactive FEP sections match the Des27 inputs after Q-index mapping.',
   'Q6 Morse minimum=-De; EVBOpenMM minimum=0.',
   '+44.5 on P preserves the relative convention: total P offset=-65.5 kcal/mol.'],
  '2 min. The archive is GNCA Kemp-variants data cited by the protocol, not replacement Des27 structures. The44.5 correction is bookkeeping, not a fitted '
  'barrier. Original independent reference targets remain unverified.',
  None),
 ('Read the source-parameter comparison',
  ['Saved21-window short OpenMM run;50 records/window.',
   'At18 coarse bins the source-based comparison is about 9.57 kcal/mol.',
   'No fit to13.2 was used for this curve.',
   'Changed boundary, short correlated data and coarse binning limit interpretation.'],
  '2 min. The paper reference is not reproduced. Explain the full product-side reaction free energy, not only the forward peak. Finer bins remain fragmented.',
  'source_parameter_profile.png'),
 ('Many parameter pairs can match one target',
  ['Reuse the saved energies: no additional MD for the workshop.',
   '25 grid combinations plus5 examples matching the chosen13.2 barrier.',
   'One example: H12 about 88.72, native alpha = -110 kcal/mol.',
   'Matching pairs have different reaction free energies; this is not unique physical calibration.'],
  '2 min. Enable the optional amber archived-parameter OpenMM baseline when comparing. These are explicitly labelled workshop target matches, not predictions.',
  'workshop_parameter_combinations.png'),
 ('Paper reference, profile maximum and coordinate zero',
  ['Grey: paper barrier mean/SD; blue: selected OpenMM candidate; optional amber: archived OpenMM.',
   'The diamond marks a binned maximum, not a validated molecular TS.',
   'Raw or corrected gap zero need not be a free-energy maximum.',
   'TS-centred view applies the same display shift to both curves; energies/barriers do not change.'],
  '2 min. Example grid H12=80, alpha = -90 has raw peak-74.36 and baseline-127.22. Common centring gives selected0, baseline-52.86. Then begin the participant '
  'worksheet. Talk total 30 min.',
  'workshop_axis_explanation.png'),
 ('Practical: first 15 minutes',
  ['0-5: inspect the reaction and Q atom mapping.',
   '5-10: run the core or open its saved viewer; vary coupling/offset.',
   '10-15: read the archived input and recompute the source profile.',
   'Use run_practical.py or the offline index; the sample energies are included.'],
  'Practical instruction slide, not extra talk time. Commands and browser-only alternatives are in HANDS_ON.md and PARTICIPANT_HANDOUT.pdf. Installation is '
  'pre-work.',
  None),
 ('Practical: next 15 minutes',
  ['15-25: compare parameter pairs matching one barrier; record reaction free energies.',
   '25-30: select H12=80, alpha = -90 and toggle the common display shift.',
   'Identify grey paper height, blue maximum marker, optional amber baseline and coordinate zero.',
   'Discuss one shared EVB concept and one Q6/OpenMM implementation difference.'],
  'Practical instruction slide. No long simulation is required. Use saved viewers immediately if computation fails. Instructor answers are in '
  'INSTRUCTOR_GUIDE.md.',
  None),
 ('Backup: five-atom potential exercise',
  ['Three native Morse terms plus selected C-N harmonic terms.',
   '81 imposed geometries; illustrative H12/extra offset.',
   'OpenMM lower eigenvalues checked against EVBOpenMM.',
   'Enzyme, solvent and most force-field terms are omitted; this is not a PMF.'],
  'Optional. The core teaches matrix algebra and parameter roles; its controls must not be relabelled as full-enzyme parameters.',
  'reduced_evb_result.png'),
 ('Backup: native Morse energy origins',
  ['Q6: D*(exp(-2*a*dr)-2*exp(-a*dr)), with minimum-De.',
   'Zero-minimum Morse adds De for every active bond.',
   'For these terms R gains182.75, P gains138.25 kcal/mol.',
   'P-R shifts by-44.5, so add+44.5 to P for convention equivalence.'],
  'Optional. This is only an energy-origin conversion. It does not calibrate the physical model.',
  None),
 ('Backup: full-enzyme execution evidence',
  ['6330 atoms; corrected native LJ import.',
   'Minimization, heating, equilibration and three production windows executed.',
   '480 MD steps at 0.25 fs; checkpoint pause/resume tested.',
   'This saved DCD is a0.12 ps engineering test, not an observed reaction.'],
  'Optional. Load the topology and both saved DCD segments in the documented order. This dataset differs from the21-window1050-energy-record sample used for '
  'profile/scan exercises.',
  'full_enzyme_result.png'),
 ('Backup: source-profile analysis order',
  ['Native QFEP input supplies100.4 coupling and-110 state offset.',
   'Constant coupling permits reanalysis from the saved state energies.',
   'Evaluate the lower eigenvalue per frame before exponential bin averaging.',
   'The sample cannot support native skip4000/minimum 1000 settings; actual settings are disclosed.'],
  'Optional. No native binary energy/QFEP parity run is claimed. Keep archived parameter recovery separate from physical transfer validation.',
  None),
 ('Backup: how to run longer simulations',
  ['Change equilibration_steps and window_equilibration_steps in the chosen JSON.',
   'production_steps_per_window and lambda_schedule set the production length.',
   'Use a new output directory for changed settings and a separate replica seed.',
   'The long template collects10.2 ns; CPU runtime can greatly exceed one night.'],
  'Optional. This is after the workshop. Sampling alone cannot establish a missing physical reference calibration. See the full project README; do not start '
  'this during the practical.',
  None),
 ('Backup: Amber does work with OpenMM',
  ['OpenMM reads Amber prmtop/inpcrd files.',
   'AmberTools is needed to rebuild the optional Amber lane, not this practical.',
   'That classical compatibility example is separate from OPLS EVB.',
   'No Q6, Rosetta or Voth/LAMMPS build is required for today.'],
  "Optional. Do not mix the paper's conventional Amber MD lane with its Q6/OPLS reaction lane.",
  None)]
slides.extend([
 ('Paper, supporting information and deposited inputs',
  ['Listov et al., Complete computational design of high-efficiency Kemp elimination enzymes, Nature (2025).',
   'Article: doi:10.1038/s41586-025-09136-2; associated Supplementary Information, Table 3.',
   'Simulation inputs: Zenodo doi:10.5281/zenodo.14563437 (EVB_Simulations.zip).',
   'Design code: Fleishman-Lab/denovoKemp; design code and EVB inputs have different roles.'],
  'The paper reports computationally designed Kemp eliminases. EVB helps interpret catalytic energetics; the workshop focuses on Des27.7-IN. Cite the SI for protocol details and distinguish computed barriers from kcat-derived apparent experimental barriers.',None),
 ('Related protocol evidence: do not conflate the datasets',
  ['Gutierrez-Rus et al., JACS (2025), doi:10.1021/jacs.4c09428, with its Supporting Information.',
   'GNCA Kemp inputs: Zenodo doi:10.5281/zenodo.12666978; Kemp_variants.zip.',
   'Recovered qfep.inp supplies H12=100.4 and alpha=-110 kcal/mol.',
   'GNCA is a different scaffold: these are protocol evidence, not replacement Des27 coordinates or proof of parameter transfer.'],
  'The related archive resolves analysis parameters, not the validity of the changed OpenMM environment. Use SOURCES.md for attribution and the original authors’ supporting information.',None)
])
slides.extend([
 ('Atom names: read the actual mapping',
  ['Actual PDB identities: SUB257 and catalytic ASP162; stale FEP comments use different residue numbers.',
   'CH=proton-bearing substrate carbon; HT=transferred H; NR=ring nitrogen; OR=ring oxygen.',
   'Asp OD1 accepts HT; OD2 is the other oxygen; CG is its carboxyl carbon.',
   'Q indices are local reactive indices; PDB serials are global atom identifiers. Atom names are not force-field types.'],
  'Use the full 22-atom table on the HTML page. Q1=CH serial4002; Q4=OR4005; Q5=NR4006; Q13=HT4014; Q21=OD12526. The PDB shows Asp162 and substrate257, not the stale comments.',None),
 ('Detailed Kemp mechanism and state bookkeeping',
  ['R: CH-HT and OR-NR bonded; substrate neutral, Asp carboxylate -1.',
   'Coupled proton abstraction and ring opening: OD1 accepts HT, CH-NR gains nitrile character, OR gains phenoxide character.',
   'P: OD1-HT bonded; CH-HT and OR-NR absent; nitrile/phenoxide product -1 and neutral AspH.',
   'Total reactive charge stays -1. This two-state model introduces no separately sampled carbanion intermediate.'],
  'These chemical events are coupled; the bullets are explanatory bookkeeping, not proof of a timed sequence. EVB mixes endpoint force fields rather than explicitly propagating electrons. Inspect geometric distances separately from the energy-gap coordinate.',None)
])
slides.extend([
 ('Published Q6 versus our short OpenMM example',
  ['SI Table3: Des27.7-IN Q6 barrier=13.2 +/-0.6 kcal/mol (replica SD).',
   'Short archived-parameter OpenMM estimate=9.57; no independent-replica uncertainty.',
   'Difference=-3.63 kcal/mol; different boundary and limited sampling prevent an agreement claim.',
   'A target-matched 13.2 workshop curve is not independent reproduction.'],
  'Original article intro/mechanism/results pages and SI Table3 are available in the HTML with full attribution. Native Q6 production was not rerun here. Experiment Des27.7=16.7+/-0.3 is an apparent barrier, not the same observable.',
  'q_openmm_comparison.png')
])
slides.extend([
 ('H12 belongs to the off-diagonal Hamiltonian entries',
  ['H=[[VR,H12],[H12,VP+alpha]]; same molecular coordinates, two bonding/charge descriptions.',
   'Alpha shifts the P diagonal; H12 couples R/P. Both have energy units; neither is the barrier.',
   'Diagonalization gives mixed energies and state weights. At equal diagonals, splitting=2|H12|.',
   'The webpage matrix calculator shows eigenvalues/weights; free energies still require ensemble sampling.'],
  'An eigenvector is cR|R>+cP|P>; squared coefficients are mixing weights. The constant-coupling ground-state potential follows the lower eigenvalue. Explain the difference between lambda mapping weights and electronic-state coefficients.',None),
 ('Native Q6 reconstruction: what the archive actually contains',
  ['Fresh Zenodo inspection: matching source hash; 89 nonmetadata files; 25 empty members.',
   'No native .en energy trajectories or QFEP files in the Nature archive.',
   '13.2 +/-0.6 is the reported SI result; its original replica profiles have not been regenerated.',
   'OpenMM can run EVB, but current boundary/LRF treatment and short samples prevent an exact-Q6 claim.'],
  'Recover original native energies and QFEP outputs or complete run scripts before a faithful rerun. The related GNCA QFEP input is evidence, not a Des27 native output. A numerical match after target fitting is not independent validation.',None),
 ('Grey curve: a baseline, not the paper profile',
  ['Grey=archived parameters evaluated on our saved OpenMM samples.',
   'Blue=selected alternative parameters on those same samples.',
   'Red=chosen 13.2 kcal/mol target; not a reconstructed native Q6 profile.',
   'We compare a short unvalidated 9.57 estimate with the reported Q6 mean, not two converged reproductions.'],
  'Use the inline website comparison and audit. No native Q6 production or new full OpenMM production is claimed. Common display centring does not change barriers or prove the molecular TS.',None)
])
slides.append(('Native Q6 now executes; reproduction still needs production',
 ['Qdyn6/Qfep6 built at the topology-recorded Q6 revision; native first-stage check terminated normally.',
  '50 steps x0.1 fs=5 fs; hot-atom warnings during relaxation. No production barrier follows from this check.',
  '65-stage reconstruction driver prepared: source inputs retained; missing stages recovered/generated with provenance.',
  'Actual EVBOpenMM full-enzyme checks passed; saved-profile estimate rerun=9.572629. Published Q6 minus OpenMM=3.627371 kcal/mol.'],
 'A native first-stage engineering check is not reproduction of the30-replica result. Full equilibration/production and original Des27 analysis confirmation remain required. Original energy trajectories are absent from the source archive.',None))
slides.extend([
 ('Parameter history: do not mix model generations',
  ['Hong et al.2018, doi:10.1038/s41467-018-06305-y, SI Table10: H12=225, alpha=-324 kcal/mol.',
   'Historical aqueous-reference target=21.2 kcal/mol; reactive force-field Tables10-21 are available.',
   'Risso et al.2020, doi:10.1039/D0SC01935F, reuses that calibration with Q5.10.',
   'Later JACS/Q6 model updates Morse/LJ terms; archived H12=100.4, alpha=-110. Model generations must not be mixed.'],
  'The full38-page Hong SI was inspected. Its main-text reference substrate naming differs from the enzyme description; check structures. Historical reference evidence is located; updated-model OpenMM reference validation remains absent. See the HTML parameter-history section for all source links.',None),
 ('Which paper supports which statement?',
  ['EVB Hamiltonian: Warshel and Weiss1980, doi:10.1021/ja00540a008.',
   'Q implementation: Marelius et al., doi:10.1016/S1093-3263(98)80006-5; Q6: Bauer et al.2018, doi:10.1016/j.softx.2017.12.001.',
   'Calibration lineage: Hong2018 cites Frushicheva2010/2011 (doi:10.1073/pnas.1010381107; doi:10.1021/bi200063a).',
   'Current target: Listov2025 plus SI/Zenodo; updated protocol: Gutierrez-Rus2025, doi:10.1021/jacs.4c09428.'],
  'The webpage distinguishes papers read in full from bibliographic antecedents. Numerical historical parameters are taken from verified Hong SI Table10, not inferred from unavailable full texts. A published parameter table is not a completed native30-replica simulation.',None)
])
(TOOLS/'slides_content.json').write_text(json.dumps([{'title':t,'bullets':b,'notes':n,'image':im,'section':'talk' if i<13 else ('practical' if i<15 else 'backup'),'minutes':talk_minutes[i] if i<13 else None} for i,(t,b,n,im) in enumerate(slides)],indent=2)+'\n')
md='# Kemp EVB workshop: slides and speaker notes\n\n'
for i,(title,bullets,notes,image) in enumerate(slides,1):md+=f'## {i}. {title}\n\n'+''.join(f'- {b}\n' for b in bullets)+f'\nSpeaker notes: {notes}\n\n'
(ROOT/'guides/SLIDES.md').write_text(md.rstrip()+'\n')
prs=Presentation();prs.slide_width=Inches(13.333);prs.slide_height=Inches(7.5)
for i,(title,bullets,notes,image) in enumerate(slides,1):
 slide=prs.slides.add_slide(prs.slide_layouts[6]);slide.background.fill.solid();slide.background.fill.fore_color.rgb=RGBColor(245,248,252)
 tf=slide.shapes.add_textbox(Inches(.6),Inches(.4),Inches(12.1),Inches(.9)).text_frame;p=tf.paragraphs[0];p.text=title;p.font.size=Pt(28);p.font.bold=True;p.font.color.rgb=RGBColor(20,53,78)
 body=slide.shapes.add_textbox(Inches(.7),Inches(1.55),Inches(5.4 if image else 11.9),Inches(5.1)).text_frame;body.word_wrap=True
 for j,bullet in enumerate(bullets):
  p=body.paragraphs[0] if j==0 else body.add_paragraph();p.text='• '+bullet;p.font.size=Pt(22 if not image else 20);p.space_after=Pt(18)
 if image:
  from PIL import Image
  with Image.open(ASSETS/image) as source_image:iw,ih=source_image.size
  scale=min(6.1/iw,5.0/ih);dw,dh=iw*scale,ih*scale
  slide.shapes.add_picture(str(ASSETS/image),Inches(6.4+(6.1-dw)/2),Inches(1.65+(5.0-dh)/2),width=Inches(dw),height=Inches(dh))
 tf=slide.shapes.add_textbox(Inches(.7),Inches(7),Inches(12),Inches(.3)).text_frame;tf.text=f'Kemp | EVB concepts and labelled OpenMM teaching results | {i}/{len(slides)}';tf.paragraphs[0].font.size=Pt(10)
 slide.notes_slide.notes_text_frame.text=notes

from matplotlib import font_manager
pdfmetrics.registerFont(TTFont('KempSans',font_manager.findfont(font_manager.FontProperties(family='DejaVu Sans'))))
pdfmetrics.registerFont(TTFont('KempBold',font_manager.findfont(font_manager.FontProperties(family='DejaVu Sans',weight='bold'))))
pdfmetrics.registerFont(TTFont('KempMono',font_manager.findfont(font_manager.FontProperties(family='DejaVu Sans Mono'))))
c=canvas.Canvas(str(ROOT/'Kemp_EVB_workshop.pdf'),pagesize=(960,540))
for i,(title,bullets,notes,image) in enumerate(slides,1):
 c.setFillColorRGB(.96,.975,.99);c.rect(0,0,960,540,fill=1,stroke=0);c.setFillColorRGB(.08,.21,.31);c.setFont('KempBold',24);c.drawString(40,490,title)
 y=432;size=16 if image else 17;width=395 if image else 850;c.setFont('KempSans',size)
 for bullet in bullets:
  for j,line in enumerate(simpleSplit(bullet,'KempSans',size,width)):
   c.drawString(45 if j==0 else 59,y,('- ' if j==0 else '')+line);y-=23
  y-=13
 assert y>45,(title,y)
 if image:c.drawImage(str(ASSETS/image),450,100,width=475,height=330,preserveAspectRatio=True,anchor='c')
 c.setFont('KempSans',10);c.drawString(40,20,f'Kemp | EVB teaching, not full paper reproduction | {i}/{len(slides)}');c.showPage()
c.save();print('Built',len(slides),'slides and PDF pages with original figures.')

# Printable participant worksheet; numerical packages are not needed to read it.
from reportlab.platypus import SimpleDocTemplate,Paragraph,Preformatted,Spacer
from reportlab.lib.styles import getSampleStyleSheet,ParagraphStyle
from reportlab.lib.enums import TA_LEFT
from xml.sax.saxutils import escape
import re
styles=getSampleStyleSheet()
styles.add(ParagraphStyle('KempBody',fontName='KempSans',fontSize=10,leading=14,spaceAfter=7))
styles.add(ParagraphStyle('KempHeading',fontName='KempBold',fontSize=15,leading=19,spaceBefore=13,spaceAfter=8))
styles.add(ParagraphStyle('KempCode',fontName='KempMono',fontSize=8,leading=11,spaceAfter=8))
story=[];code=[];in_code=False
for line in (ROOT/'guides/HANDS_ON.md').read_text().splitlines():
 if line.startswith('```'):
  if in_code:story.append(Preformatted('\n'.join(code),styles['KempCode']));code=[]
  in_code=not in_code;continue
 if in_code:code.append(line);continue
 if not line.strip():continue
 heading=line.startswith('#')
 text=line.lstrip('# ').strip() if heading else line
 text=re.sub(r'\[([^]]+)\]\([^)]+\)',r'\1',text)
 text=escape(text).replace('**','').replace('`','')
 story.append(Paragraph(text,styles['KempHeading' if heading else 'KempBody']))
SimpleDocTemplate(str(ROOT/'PARTICIPANT_HANDOUT.pdf'),rightMargin=45,leftMargin=45,topMargin=40,bottomMargin=40).build(story)
from package_workshop import package
package()
