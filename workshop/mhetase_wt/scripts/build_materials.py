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
slides = [
('MHETase WT: from water to an enzyme', ['30-minute introduction + 30-minute hands-on', 'Goal: audit supplied enzyme inputs and execute a short restrained classical endpoint test.', 'Water EVB workshops remain separate; no enzyme reaction barrier is generated today.'], '2 min. Establish the scope before demonstrating commands.'),
('What chemical system is supplied?', ['Wild-type MHETase deacylation: acyl-Ser225–TPA plus attacking water → regenerated Ser225 plus TPA.', 'R is an acyl-enzyme endpoint; P is the regenerated-Ser/product endpoint.', 'Mapped structure numbering: Ser225 → residue 183; His528 → residue 486.', 'These are not PETase structures or an apo-protein model.'], '3 min. Endpoint labels describe different chemical connectivities. An ordinary MD run does not switch between them.'),
('Classical MD, EVB and OpenMM', ['Classical endpoint MD evolves one fixed-connectivity force field.', 'EVB combines diabatic states with an offset and coupling to describe a reaction surface.', 'For two states: E− = (V_R + V_P)/2 − sqrt(((V_R − V_P)/2)^2 + H12^2).', 'OpenMM is the simulation engine; EVB requires an additional Hamiltonian implementation and reactive parameters.'], '3 min. Explain state offset as part of the state energies; H12 is not the barrier.'),
('Q versus EVB in OpenMM', ['Q provides established EVB/mapping workflows within its own parameter and topology conventions.', 'OpenMM supplies programmable forces, integrators and CPU/GPU platforms; EVB is implemented through an added model/workflow.', 'Equivalent results require equivalent states, electrostatics, bonded/exclusion terms, coupling, ensembles and analysis.', 'Q input files and parameters cannot be copied blindly into OpenMM. Today’s enzyme runner is ordinary OpenMM endpoint MD.'], '3 min. No Q run or numerical Q/OpenMM equivalence is claimed.'),
('What the water tests teach', ['The old_water model is an illustrative seven-atom constant-coupling software test.', 'The Voth two-water workflow checks a restricted model against native reference energies, then analyzes a conditional PMF.', 'Coupling scans, missing-bin diagnostics and reference fitting are distinct tasks.', 'Neither water model supplies MHETase reactive parameters; keep both as teaching examples.'], '3 min. Link the existing water workshop and show how scope differs from the enzyme.'),
('The uploaded Amber v2 input set', ['Both endpoint structures and complete classical OpenMM Systems are supplied.', '84,679 particles each; 9.613 nm cubic box; PME real-space cutoff 1.0 nm.', 'Explicit solvent and 10 Na+ ions; net charge approximately zero in R and P.', 'Amber ff14SB + TIP3P + GAFF2/Psi4-RESP. Keep this family separate from OPLS/FFLD.'], '3 min. Clarify that neutralization-only is not a chosen physiological salt concentration.'),
('Audit atom identity, not just atom count', ['The explicit R-to-P map covers all 84,679 atoms, including common ions.', 'Particle-index order differs around the reacting Ser/TPA region.', 'The audit checks mapping bijection, mapped masses, PME/box, neutral charge and plausible bond lengths.', 'The serialized XML is authoritative; a stale uploaded product mass sidecar is excluded from the active inputs.'], '3 min. Count agreement alone cannot establish atom-order or chemical correctness.'),
('Minimal installation and commands', ['conda env create -f environment.yml', 'conda activate mhetase-wt-short', 'python scripts/run_wt_short.py --mode audit', 'python scripts/run_wt_short.py --mode run --state R --run', 'Run from WT_OpenMM_Start. OpenMM + NumPy suffice; no Voth compiler or parameter-generation tool is needed.'], '2 min. Environment creation is pre-work. Show the exact working directory.'),
('What the short protocol does', ['Continue restrained PME minimization from supplied partially minimized coordinates.', 'Default: 200 maximum minimizer iterations, then 2,000 steps × 0.5 fs = 1 ps.', '300 K Langevin NVT, 5 ps−1 friction, CPU with 2 threads.', 'Protein/ligand heavy atoms restrained at 1,000 kJ mol−1 nm−2 throughout.', 'A bounded minimizer and finite trajectory are execution checks, not evidence of equilibrium.'], '3 min. Explain why the constraints and small timestep are kept initially.'),
('Read outputs and change duration', ['runs/wt_short/R/run_summary.json: actual settings, force/energy checks and timing.', 'trace.csv and trajectory.dcd: reporting every 100 steps; final.pdb and checkpoints are also saved.', 'Edit amber_lane/configs/wt_short.json: steps, minimizer budget, reports, CPU threads and platform.', '20,000 steps at 0.5 fs gives 10 ps. Estimate runtime from your own timing result.', 'Generated run results stay under ignored runs/ and are not added to GitHub.'], '2 min. Very short timing tests may not reach a trajectory reporting interval.'),
('What still blocks enzyme EVB/FEP?', ['Missing C/O/H soft-pair C/a parameters and compatible QM-region cutoff.', 'Gas-phase Morse candidates need reaction-path/environment validation.', 'His528 relay and C1–O2 valence response need evidence; the current four-pair adapter lacks a transient His–H pair.', 'The EVB builder needs validated ion-aware mapping/count support for the v2 inputs.', 'Endpoint equilibration and adequate FEP sampling precede justified α/H12 calibration.'], '2 min. Do not replace these tasks by forcing a desired barrier.'),
('When the laboratory structures arrive', ['A coordinate-only replacement works only for an exactly compatible parameterized atom inventory and topology.', 'Otherwise rebuild state Systems and mapping for atom order, protonation, ligand connectivity, solvent/ions and box.', 'Repeat input audit, restrained minimization, geometry/force inspection and timing test.', 'The workflow is reusable; the current parameterization is not automatically portable to a different PTase.'], '1 min. Talk total: 30 minutes. Invite one practical question.'),
('Hands-on: first 15 minutes', ['0–5 min: activate the prepared environment and check OpenMM platforms.', '5–10 min: audit R/P and identify the explicit map, ions and different particle order.', '10–15 min: start the 20-step/20-minimizer-iteration timing test.', 'Use HANDS_ON.md for exact commands. Runtime varies; allow minimization to finish.'], 'Practical 0–15 min. Keep package installation out of the live slot.'),
('Hands-on: next 15 minutes', ['15–20 min: inspect progress/summary; optionally start the default 1 ps run.', '20–25 min: inspect final coordinates, trace and actual settings.', '25–30 min: identify missing EVB parameters and discuss lab-structure changes.', 'Use a fresh output directory for repeated tests. Do not interpret a finite short run as a reaction or convergence result.'], 'Practical 15–30 min. Slow CPU runs may finish after the session; no runtime guarantee.'),
]
slides.append(('Optional: provisional reactive mapping test', ['The later upload supplies default soft-pair values and proposed cutoffs, not fitted enzyme terms.', 'run_wt_evb_trial.py --mode fep --allow-provisional --run', '3 windows; 90 steps at 0.25 fs; 12 samples. Actual mapping dynamics, insufficient for a PMF/barrier.', 'The adapter repairs ion labels, native unshared bonds/angles and mapped-coordinate comparisons.', 'Use HANDS_ON.md for installation. This optional follow-on is separate from the 30-minute classical practical.'], 'Appendix. No physical barrier, convergence, calibrated alpha/H12 or His528 path validation is claimed.'))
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
