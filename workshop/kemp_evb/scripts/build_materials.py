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

ROOT=Path(__file__).resolve().parents[1];REPO=ROOT.parents[1];ASSETS=ROOT/'assets';ASSETS.mkdir(exist_ok=True)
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

slides=[
('EVB in Q6 and OpenMM: Kemp elimination', ['One method, two simulation engines.', 'Understand states, coupling, sampling and validation.', 'Case: Listov et al., Nature 2025; published enzyme EVB used Q6.', 'Our live OpenMM teaching results are included; full-paper reproduction is a separate unfinished port.'], '2 min. Set a clear expectation: executed reduced teaching model, not the published enzyme PMF.',None),
('Define the reaction before running code', ['Asp162 abstracts the substrate proton.', 'The N–O ring bond breaks; nitrile/phenoxide character develops.', 'R/P describe different bonding and charge distributions of the same mapped atoms.'], '3 min. Use the actual Q6 atom identities CH, HT, OR, NR and Asp OD1. The full reactive region has 22 atoms and charge -1 in both states. Diagram is newly authored.', 'kemp_states.png'),
('What is a diabatic state?', ['A classical force-field description of one bonding/charge pattern.', 'R and P retain the same atom identities and total charge.', 'Each includes its own bonded terms, charges, LJ/exclusion rules and reactive potentials.', 'Diabatic labels are model states, not a claim that every state is a stable physical species.'], '2 min. Distinguish state labels from structures and from a transition state.',None),
('The EVB Hamiltonian', ['H = [[V_R, H12], [H12, V_P + alpha]].', 'Diagonalization gives upper and lower coupled potentials.', 'The lower eigenvalue and its forces define an adiabatic EVB surface.', 'Eigenvector weights describe mixing of the model states.'], '3 min. Write E-minus = (VR+VP+alpha-sqrt((VR-VP-alpha)^2+4H12^2))/2. The same algebra applies in Q and OpenMM.',None),
('Offset and coupling have different roles', ['Alpha sets the relative diabatic energy origin.', 'H12 mixes states and produces an avoided crossing.', 'Neither coefficient equals the activation barrier.', 'Recover a justified reference calibration; do not tune each enzyme to its experimental answer.'], '2 min. The workshop slider values are explicitly illustrative, not recovered paper parameters.',None),
('Mapping/FEP is a sampling strategy', ['Sample mapping potentials, commonly lambda*VR + (1-lambda)*VP.', 'Store per-state energies and an energy-gap coordinate at each sampled geometry.', 'Reweight to the selected EVB target with a method-consistent analysis.', 'Lambda is a sampling control; it is not the adiabatic state-mixing coefficient or physical reaction time.'], '3 min. Distinguish mapping dynamics, adiabatic dynamics, geometric scans and free-energy reconstruction.',None),
('A potential curve is not a free-energy profile', ['A geometric scan evaluates selected configurations; a PMF includes ensemble sampling.', 'Free-energy estimates need overlap, coverage, independent repeats and uncertainty.', 'A smooth line or a peak at zero does not prove convergence.', 'Reaction trajectories and DCDs must be labelled by the sampled Hamiltonian.'], '3 min. Do not convert the reduced teaching scan into an activation free-energy claim.',None),
('What changes between Q6 and OpenMM?', ['The EVB idea and matrix algebra are the same.', 'File formats, parameter conventions, constraints, electrostatics and solvent boundaries may differ.', 'Q .top/.fep files are not direct OpenMM inputs.', 'A faithful port preserves the complete Hamiltonian and verifies matched-coordinate energies/forces and analysis.'], '2 min. An engine change does not justify changing the force field without documenting a new model.',None),
('What the paper actually simulated', ['Conventional MD: Amber ff19SB/GAFF2 with OPC.', 'Enzyme EVB: Q6/OPLS-AA, TIP3P, spherical SCAAS and local reaction field.', '30 replicas per case; 30 ns equilibration each.', '51 mapping windows x 200 ps = 10.2 ns per replica; two designs, in/out poses.', 'Paper example: Des27.7-in calculated13.2 +/-0.6 kcal/mol (replica SD); not a result of our demo.'], '2 min. These are paper methods, not the short workshop settings. Amber support in OpenMM does not make Amber the paper EVB force field.',None),
('Audit the real deposited files', ['Four Q6 starting sets and Amber starting complexes are supplied.', 'The Q reactive region has 22 atoms; numerical atom mapping matters.', 'Some FEP comments are stale; the upload also contains 25 empty templates.', 'Archived Qfep settings recovered: H12=100.4 and native alpha=-110 kcal/mol; boundary transfer remains unvalidated.'], '2 min. Show Q index13 -> global serial4014 -> HT; index21 ->2526 -> Asp162 OD1. Source comments incorrectly mention residue100.',None),
('Our live OpenMM EVB teaching result', ['Three published Morse terms and state-specific C-N harmonic terms.', 'Five-atom imposed geometry path; illustrative H12/extra offset.', 'OpenMM eigenvalues checked against EVBOpenMM at 81 points; not an enzyme PMF.'], '3 min. All other force-field terms, protein, solvent and entropy are omitted. No barrier is extracted. Avoid suggesting the visible potential height reproduces the paper.', 'reduced_evb_result.png'),
('What the audience can explore', ['Move the coupling and offset sliders in the offline viewer.', 'Recompute a chosen combination in an actual OpenMM Context.', 'Inspect lower energies, changing state weights and unit conventions.', 'Saved CSV/HTML and a separately labelled Amber protein trajectory are available.'], '2 min. Sliders are algebraic recalculation of evaluated diabats, not fresh molecular dynamics or fitting.',None),
('Full enzyme: relaxation through production', ['Corrected native LJ conversion; all 6330 enzyme/solvent atoms imported.', 'Minimization, heating, equilibration and restartable mapping production now run.', 'One-command short run: full_enzyme.py --mode run --config configs/full_enzyme_short.json', 'Still required: broader Hamiltonian validation, reference calibration and converged sampling.'], '1 min. Talk total30min. Current inspected EVBOpenMM explicitly documents no LRF.',None),
('Practical: first 15 minutes', ['0-5: identify bond/charge changes from the real FEP file.', '5-10: run the input audit and inspect atom identities and missing inputs.', '10-15: run kemp_protocol.py --mode evb-demo and open the offline viewer.', 'All installation and optional AmberTools setup are pre-work.'], 'Practical first15min. Use HANDS_ON.md exact commands.',None),
('Practical: next 15 minutes', ['15-20: recompute a second coupling/offset combination and compare.', '20-25: inspect native -De Morse wells and the energy-origin conversion.', '25-30: inspect the coupling/offset grid; find two pairs matching one barrier.', 'If a live run is slow, use the recorded, clearly labelled results.'], 'Practical next15min. A short mapping trajectory is not an observed Kemp reaction; calibration and convergence remain separate.',None),
('Appendix: Amber does work with OpenMM', ['AmberTools builds prmtop/inpcrd; prepared default-case files are included.', 'OpenMM reads these directly; AmberTools is not needed for the prepared-file live run.', 'Our optional4015-atom test: bounded minimization, then100 steps at0.5fs,100K, vacuum heavy-atom restraints.', 'It writes an actual DCD/PDB/energy trace; it is not paper OPLS/Q6 EVB.'], 'Optional. The source structure has close contacts; recorded minimization reduces the high initial forces. Finite short dynamics is not equilibration. Workshop uses AmberTools26, not exact paper Amber24.',None),
('Appendix: native Morse energy origins', ['Q6 uses D*(exp(-2*a*dr)-2*exp(-a*dr)), with minimum -De.', 'A zero-minimum Morse implementation adds De for each active bond.', 'For only the three published Morse terms: R gains182.75, P gains138.25 kcal/mol.', 'Thus P-R shifts by -44.5; compensating P by +44.5 preserves that convention-only gap.'], 'Do not treat44.5 as a physical correction to fit the enzyme. Whole-model conversion must include every term and existing fitted offset.',None),
('Appendix: full-enzyme production execution', ['6330 atoms; corrected native LJ coefficient conversion.', 'Minimization, heating, equilibration and three mapping production windows.', '480 MD steps at0.25fs;15 samples; checkpoint resume tested.', 'Execution evidence only: no calibrated enzyme barrier or convergence claim.'], 'Optional. Load topology.pdb, then trajectory.dcd and trajectory_resume.dcd from the corrected recorded results. The short trajectory is not an observed chemical reaction.', 'full_enzyme_result.png'),
('Appendix: archived analysis input recovered', ['The new GNCA archive contains qfep.inp: H12=100.4, native alpha=-110 kcal/mol.', 'Morse convention correction +44.5 gives total P offset -65.5 kcal/mol.', 'Default profile mixes state energies per frame before exponential bin averaging.', 'Short OpenMM comparison: about9.57 kcal/mol at18 coarse bins; not fitted to13.2, not convergence evidence.'], 'Optional. Source reactive parameters match after Q-index mapping. No GNCA structures replace Des27. Explain the source settings versus the short sampling settings and the remaining boundary/reference validation.', 'source_parameter_profile.png'),
('Appendix: many combinations, one workshop target', ['No longer simulation: reuse the completed short-run state energies.', '25 grid combinations plus5 matches to the chosen13.2 kcal/mol barrier.', 'One example keeps alpha=-110 and uses H12 about88.72 kcal/mol.', 'Compare reaction free energies: one matched barrier does not identify two parameters.', 'These are workshop target matches, not independent predictions or convergence evidence.'], 'Optional hands-on extension. Run full_enzyme.py --mode scan --open. The dropdown/table keeps the archived baseline visible. Ask participants to find two equal forward barriers with different reaction free energies. Raw records and archived parameters are not modified.', 'workshop_parameter_combinations.png'),
('Appendix: grey baseline and where to put zero', ['Grey dashed: archived H12=100.4, alpha=-110; blue: selected candidate on the same saved energies.', 'Markers show binned free-energy maxima, not independently validated molecular transition states.', 'Raw or offset-corrected gap zero need not be a free-energy maximum.', 'Optional TS-centred view shifts both curves equally and changes no energies or barriers.'], 'Optional. The illustration uses grid H12=80, alpha=-90. Its raw maximum is-74.36 kcal/mol; a common shift puts it at0 and the baseline at-52.86. Keep the original coordinates and coarse-bin resolution explicit. Use the live viewer checkbox.', 'workshop_axis_explanation.png'),
]
(ROOT/'slides_content.json').write_text(json.dumps([{'title':t,'bullets':b,'notes':n,'image':im} for t,b,n,im in slides],indent=2)+'\n')
md='# Kemp EVB workshop: slides and speaker notes\n\n'
for i,(title,bullets,notes,image) in enumerate(slides,1):md+=f'## {i}. {title}\n\n'+''.join(f'- {b}\n' for b in bullets)+f'\nSpeaker notes: {notes}\n\n'
(ROOT/'SLIDES.md').write_text(md.rstrip()+'\n')
prs=Presentation();prs.slide_width=Inches(13.333);prs.slide_height=Inches(7.5)
for i,(title,bullets,notes,image) in enumerate(slides,1):
 slide=prs.slides.add_slide(prs.slide_layouts[6]);slide.background.fill.solid();slide.background.fill.fore_color.rgb=RGBColor(245,248,252)
 tf=slide.shapes.add_textbox(Inches(.6),Inches(.4),Inches(12.1),Inches(.9)).text_frame;p=tf.paragraphs[0];p.text=title;p.font.size=Pt(28);p.font.bold=True;p.font.color.rgb=RGBColor(20,53,78)
 body=slide.shapes.add_textbox(Inches(.7),Inches(1.55),Inches(5.4 if image else 11.9),Inches(5.1)).text_frame;body.word_wrap=True
 for j,bullet in enumerate(bullets):
  p=body.paragraphs[0] if j==0 else body.add_paragraph();p.text='• '+bullet;p.font.size=Pt(22 if not image else 20);p.space_after=Pt(18)
 if image:slide.shapes.add_picture(str(ASSETS/image),Inches(6.4),Inches(1.65),width=Inches(6.1))
 tf=slide.shapes.add_textbox(Inches(.7),Inches(7),Inches(12),Inches(.3)).text_frame;tf.text=f'Kemp | EVB concepts and labelled OpenMM teaching results | {i}/{len(slides)}';tf.paragraphs[0].font.size=Pt(10)
 slide.notes_slide.notes_text_frame.text=notes
prs.save(ROOT/'Kemp_EVB_workshop.pptx')
pdfmetrics.registerFont(TTFont('KempSans','/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'));pdfmetrics.registerFont(TTFont('KempBold','/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'))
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
