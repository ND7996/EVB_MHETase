"""Build the enzyme workshop without importing simulation results."""
from pathlib import Path
import json
from xml.sax.saxutils import escape
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from reportlab.pdfgen import canvas
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

ROOT = Path(__file__).resolve().parents[1]
slides = [('MHETase WT: audited lab inputs in OpenMM',
  ['30-minute introduction + 30-minute practical.',
   'Build and check classical endpoint candidates from the new Gaussian/Amber lab files.',
   'Both R/P 0.05 ps restrained initialization tests ran with finite energies and DCD output.',
   'Reactive EVB/FEP calibration and scientific validation remain separate tasks.'],
  '2 min. Execution is demonstrated; equilibrium and chemical accuracy are not.'),
 ('The chemical system and numbering',
  ['MHETase deacylation: acyl-Ser plus attacking water -> regenerated Ser plus TPA.',
   'Local Ser183 / His486 / Asp450 correspond to paper Ser225 / His528 / Asp492.',
   'R uses the 25-atom STP acyl-serine unit. P has regenerated Ser and 17-atom monoanionic TPA.',
   'The 27-atom STM unit is an intermediate candidate, requiring a matching His protonation change.'],
  '3 min. This is MHETase, not PETase. Follow the proton and conserve total charge.'),
 ('The two-state EVB Hamiltonian',
  ['H = [[V_R, H12], [H12, V_P+alpha]] in the reactant/product diabatic basis.',
   'The lower eigenvalue is (V_R+V_P+alpha)/2 - sqrt(((V_R-V_P-alpha)/2)^2+H12^2).',
   'H12 is state coupling; alpha shifts the product diagonal energy. Neither is itself a free-energy '
   'barrier.',
   'A barrier comes from sampled and reconstructed free energies, relative to the reactant basin.'],
  '3 min. A model needs correct state chemistry, not only a chosen peak height.'),
 ('Q6 and EVBOpenMM',
  ['Q6 supplies its own topology, force-field, boundary, mapping-energy and QFEP workflow.',
   'OpenMM supplies forces, integrators, platforms and reporters. EVBOpenMM adds a reactive Hamiltonian '
   'and analysis.',
   'Compare states, energy conventions, exclusions, electrostatics, sampling and analysis before '
   'claiming equivalent results.',
   'The new MHETase lab runner is classical OpenMM endpoint MD; it does not yet run reactive EVB.'],
  '3 min. The Kemp workshop contains actual native-Q6 and changed-model EVBOpenMM examples.'),
 ('What the water and Kemp examples teach',
  ['The separate old_water model is an illustrative software test; the Voth workflow has its own '
   'native-reference checks.',
   'Kemp shows how an archived model can be adapted, and why changed electrostatics/sampling affect '
   'comparison.',
   'Grey in the Kemp viewer is the published barrier; blue is the explicitly identified computed '
   'profile.',
   'Water/Kemp H12 and alpha values do not supply MHETase calibration.'],
  '2 min. Keep all three systems and their evidence separate.'),
 ('New Gaussian and Amber inputs',
  ['STP: 25 library atoms, charge -1; 37-atom Gaussian fragment. STM: 27/-2; 39-atom fragment. TPA: '
   '17/-1.',
   'All optimization and charge jobs terminate normally. Charges were calculated with B3LYP/6-31G(d,p), '
   'Pop=MK.',
   'MK/ESP logs are not evidence of a subsequent RESP fit; retain supplied library charges as supplied.',
   'The 18-atom TPA xTB XYZ is inconsistent with the 17-atom Gaussian job and is excluded.'],
  '3 min. Explain fragment caps, atom mapping and charge-fit provenance.'),
 ('Structure and parameter audit',
  ['561 aligned protein residues, no substitutions versus aligned 6QZ4, seven missing N-terminal '
   'reference residues.',
   'Five disulfide-distance pairs retained; catalytic residue numbering checked.',
   'Custom residue types are namespaced. Internal library terms are retained; peptide boundary terms '
   'use ff14SB aliases.',
   'The supplied structures omit the calcium present in 6QZ4: review this with the lab before '
   'scientific production.'],
  '3 min. Matching names/counts and finite energies do not establish chemical correctness.'),
 ('Install and prepare before the practical',
  ['From WT_OpenMM_Start: conda env create -f environment_lab.yml',
   'conda activate mhetase-lab-openmm',
   'python scripts/lab_openmm.py --mode audit',
   'python scripts/lab_openmm.py --mode prepare',
   'OpenMM 8.4, NumPy, ParmEd, NetworkX and Biopython; no Voth compiler or AmberTools build is needed '
   'for this route.'],
  '2 min. Install beforehand. Preserve old Psi4/OPLS models as separate routes.'),
 ('The actual short protocol',
  ['New R/P candidates: 84,829 particles each, shared TIP3P solvent, 10 Na+, 9.613 nm box, PME.',
   'Check mode: 20 bounded minimizer iterations, 20 steps at 0.1 fs.',
   'Run mode: 200 bounded minimizer iterations, 200 steps at 0.25 fs = 0.05 ps.',
   '300 K Langevin, friction 5/ps, one CPU thread; heavy-solute restraints 1000 kJ/mol/nm2 remain on.',
   'Both endpoints completed. Minimization convergence and equilibration are not established.'],
  '3 min. Residual forces remain high: inspect geometry/minimization before extending.'),
 ('Outputs and duration',
  ['python scripts/lab_openmm.py --mode check',
   'python scripts/lab_openmm.py --mode run --state R',
   'Outputs: runs/lab_gaussian_start/solvated/R/short_run/trajectory.dcd, energy.csv, final.pdb, '
   'checkpoint.chk, summary.json.',
   "Use that endpoint's start.pdb as the trajectory topology. P runs independently.",
   'Edit templates/lab_amber_short.json: steps controls duration; report_interval controls frames. 4000 '
   'steps at 0.25 fs = 1 ps.'],
  '2 min. A repeated run is newly initialized, not checkpoint continuation.'),
 ('What remains for reactive EVB/FEP?',
  ['Validated reaction-state geometries, connectivity, proton relay and charge/protonation balance.',
   'A consistent reactive Hamiltonian: bond changes, soft pairs and applicable nonbonded treatment.',
   'Same-model reference data and calibration of H12/alpha; endpoint ESP jobs alone do not provide an '
   'activation reference.',
   'Equilibration, adequate overlap, independent replicas and uncertainty analysis.',
   'Review calcium, intended pH/TPA protonation and fragment-charge provenance with the lab.'],
  '2 min. Do not use arbitrary parameters to force an enzyme barrier.'),
 ('When lab structures change',
  ['A coordinate-only replacement is safe only for compatible atom identities/order, connectivity, '
   'protonation and box.',
   'Otherwise rebuild both Systems and the map; recheck disulfides, ions, residue graph and custom '
   'parameters.',
   'Repeat restrained minimization, force/geometry checks and short timing before extending.',
   'Current candidates are runnable classical starting points, not a validated MHETase reaction model.'],
  '2 min. Talk total: 30 minutes.'),
 ('Practical: first 15 minutes',
  ['0-5: activate the installed environment; run the parameter and structure audit.',
   '5-10: identify STP versus STM, the missing calcium, atom map and source hashes.',
   '10-15: use preprepared endpoints to run check mode for R.',
   'Preparation and installation are pre-work if the laptop is slow; use saved audit evidence as '
   'fallback.'],
  'Practical 0-15 minutes. Use HANDS_ON.md.'),
 ('Practical: next 15 minutes',
  ['15-20: run the short R endpoint if timing permits; inspect finite energy/force results.',
   '20-25: load start.pdb plus trajectory.dcd; inspect energy.csv and final geometry.',
   '25-30: identify missing reactive model/calibration work and compare the Kemp replica exercise.',
   'The default both-state run is sequential; no wall-time guarantee. Preserve outputs in new '
   'preparation directories.'],
  'Practical 15-30 minutes. Avoid calling 0.05 ps equilibrium or production.')]
(ROOT/'slides_content.json').write_text(json.dumps([{'title':t,'bullets':b,'notes':n} for t,b,n in slides],indent=2)+'\n')
md='# MHETase WT workshop slides and speaker notes\n\n'
for i,(title,bullets,notes) in enumerate(slides,1):
 md+=f'## {i}. {title}\n\n'+''.join(f'- {b}\n' for b in bullets)+f'\nSpeaker notes: {notes}\n\n'
(ROOT/'SLIDES.md').write_text(md.rstrip()+'\n')
prs=Presentation();prs.slide_width=Inches(13.333);prs.slide_height=Inches(7.5)
for i,(title,bullets,notes) in enumerate(slides,1):
 slide=prs.slides.add_slide(prs.slide_layouts[6])
 slide.background.fill.solid();slide.background.fill.fore_color.rgb=RGBColor(245,248,252)
 shape=slide.shapes.add_textbox(Inches(.6),Inches(.4),Inches(12.1),Inches(.9));tf=shape.text_frame
 p=tf.paragraphs[0];p.text=title;p.font.size=Pt(29);p.font.bold=True;p.font.color.rgb=RGBColor(20,53,78)
 body=slide.shapes.add_textbox(Inches(.7),Inches(1.55),Inches(11.9),Inches(5.1)).text_frame;body.word_wrap=True
 for j,bullet in enumerate(bullets):
  p=body.paragraphs[0] if j==0 else body.add_paragraph();p.text='• '+bullet;p.font.size=Pt(22);p.space_after=Pt(18)
 footer=slide.shapes.add_textbox(Inches(.7),Inches(7),Inches(12),Inches(.3)).text_frame
 footer.text=f'MHETase WT | Classical endpoint test | {i}/{len(slides)}';footer.paragraphs[0].font.size=Pt(11)
 slide.notes_slide.notes_text_frame.text=notes
prs.save(ROOT/'MHETase_WT_workshop.pptx')
# Generate an independent readable PDF with wrapped text and no external renderer.
pdfmetrics.registerFont(TTFont('WorkshopSans', '/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'))
pdfmetrics.registerFont(TTFont('WorkshopSansBold', '/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'))
width,height=960,540;c=canvas.Canvas(str(ROOT/'MHETase_WT_workshop.pdf'),pagesize=(width,height))
for i,(title,bullets,notes) in enumerate(slides,1):
 c.setFillColorRGB(.96,.975,.99);c.rect(0,0,width,height,fill=1,stroke=0)
 c.setFillColorRGB(.08,.21,.31);c.setFont('WorkshopSansBold',25);c.drawString(42,height-54,title)
 y=height-104;c.setFillColorRGB(.12,.16,.2);c.setFont('WorkshopSans',17)
 for bullet in bullets:
  # Standard PDF font substitutes technical Unicode symbols with explicit ASCII.
  bullet=bullet.replace('−','-').replace('→','->').replace('α','alpha').replace('×','x').replace('–','-').replace('’',"'").replace('sqrt','sqrt')
  for j,line in enumerate(simpleSplit(bullet,'WorkshopSans',17,width-110)):
   c.drawString(48 if j==0 else 62,y,('- ' if j==0 else '')+line);y-=23
  y-=14
 assert y>44,(title,y)
 c.setFont('WorkshopSans',10);c.drawString(42,22,f'MHETase WT | Classical endpoint test | {i}/{len(slides)}');c.showPage()
c.save()
print(f'Built {len(slides)} slides and PDF pages.')
