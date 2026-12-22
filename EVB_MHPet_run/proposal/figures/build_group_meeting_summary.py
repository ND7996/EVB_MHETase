from docx import Document
from docx.shared import Cm, Pt, RGBColor
from docx.enum.section import WD_ORIENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
import os
F=os.path.dirname(os.path.abspath(__file__))+'/'; M='/tmp/v3b/word/media/'   # M = media of the proposal docx (mechanism and calibration images)
OUT=os.environ.get('OUT','/home/claude/two5/MHETase_group_meeting_summary.docx')
d=Document(); s=d.sections[0]
s.orientation=WD_ORIENT.LANDSCAPE; s.page_width=Cm(29.7); s.page_height=Cm(21.0)
s.left_margin=s.right_margin=Cm(1.2); s.top_margin=Cm(1.0); s.bottom_margin=Cm(0.9)
st=d.styles['Normal']; st.font.name='Calibri'; st.font.size=Pt(10.5); st.paragraph_format.space_after=Pt(0)
GREY=RGBColor(0x66,0x66,0x66)
def run(p,t,bold=False,size=None,color=None):
    r=p.add_run(t); r.bold=bold
    if size: r.font.size=Pt(size)
    if color: r.font.color.rgb=color
    return r
def lead(cell_or_doc,a,b,after=3,size=10.5,first=False):
    p=cell_or_doc.paragraphs[0] if first else cell_or_doc.add_paragraph(); run(p,a,bold=True,size=size); run(p,b,size=size); p.paragraph_format.space_after=Pt(after); return p
def bullet(cell_or_doc,a,b,size=10):
    p=cell_or_doc.add_paragraph(); p.paragraph_format.left_indent=Cm(0.4); p.paragraph_format.first_line_indent=Cm(-0.4); p.paragraph_format.space_after=Pt(2)
    run(p,'•  ',size=size); 
    if a: run(p,a,bold=True,size=size)
    run(p,b,size=size); return p
def header(t,sub=''):
    p=d.add_paragraph(); run(p,t,bold=True,size=15); 
    if sub: run(p,'   '+sub,size=10,color=GREY)
    p.paragraph_format.space_after=Pt(4)
def nobord(tbl):
    b=OxmlElement('w:tblBorders')
    for e in ('top','left','bottom','right','insideH','insideV'):
        x=OxmlElement('w:'+e); x.set(qn('w:val'),'nil'); b.append(x)
    tbl._tbl.tblPr.append(b)
def grid(widths):
    t=d.add_table(rows=1,cols=len(widths)); nobord(t); t.autofit=False
    for c,w in zip(t.rows[0].cells,widths): c.width=Cm(w)
    return t
def pic(cell,path,w,cap=None,first=False):
    p=cell.paragraphs[0] if first else cell.add_paragraph(); p.add_run().add_picture(path,width=Cm(w))
    if cap:
        q=cell.add_paragraph(); q.paragraph_format.space_after=Pt(5); run(q,cap[0],bold=True,size=8.5); run(q,cap[1],size=8.5,color=GREY)
def txt(cell,items,first=True):
    pass
# ---------- page 1
header('MHETase deacylation: two-step EVB','group meeting, 16 December 2026  ·  1 Background and question')
lead(d,'Question  ','Can a calibrated two-state EVB model in OpenMM resolve both deacylation events of MHETase (step 1 water attack, step 2 TPA release) and show how each mutation shifts the two barriers?',after=2)
lead(d,'Hypothesis  ','With α and H12 fitted on the wild type and then held fixed, mutations near the reactive water, the oxyanion site or the bound substrate give reproducible ΔΔG‡. Matching the wild-type targets is calibration, not validation; independent replicas are the test.',after=2)
lead(d,'Reaction  ','Ser225-acyl enzyme, water attack forms the tetrahedral intermediate (TI2), TI2 collapses and releases TPA; His528 and Asp492 relay the protons. Pinto (B3LYP/MM) gives two barriers, 19.35 and 1.86 kcal/mol; Platero-Rochart (DFTB3/MM) one overall barrier, 18.22, used only as a rough check.',after=5)
t=grid([12.4,14.9])
pic(t.cell(0,0),M+'image1.png',11.8,('Mechanism. ','Acylation and deacylation (Pinto et al.); this project models the lower half.'),first=True)
pic(t.cell(0,1),M+'image2.png',14.0,('Second step. ','Acyl-intermediate, tetrahedral intermediate, enzyme + TPA (Platero-Rochart et al.).'),first=True)
pic(t.cell(0,1),M+'image5.png',11.0,('Why an enzyme lowers the barrier. ','Schematic only, no numbers: pre-oriented dipoles vs reorganisation in water.'))
d.add_page_break()
# ---------- page 2 structure
header('Where the mutations sit','2 Wild-type structure, active site and the 15 mutants (10 positions, some with two variants)')
t=grid([13.65,13.65])
pic(t.cell(0,0),F+'structure_overview.png',13.4,('Whole enzyme. ','Wild-type snapshot (PyMOL), cartoon; mutated side chains and catalytic residues as sticks.'),first=True)
pic(t.cell(0,1),F+'structure_active_site.png',13.4,('Active site. ','Distance = closest side-chain atom to the acyl carbon C1, wild-type snapshot, residue numbers as in the papers.'),first=True)
rows=[('Position','E226','S131','F495','W397','R411','F424','S416','H488','F415','S419'),
('Variants','T','G','A, I','A','A, Q','N, Q','A, G','A','A, H','G'),
('Distance to C1 (Å)','4.0','4.9','4.5','5.5','7.5','9.3','9.0','9.7','10.1','10.4')]
tb=d.add_table(rows=len(rows),cols=11); tb.style='Table Grid'; tb.autofit=False
for i,r in enumerate(rows):
    for j,v in enumerate(r):
        cell=tb.cell(i,j); cell.width=Cm(4.0 if j==0 else 2.3); p=cell.paragraphs[0]; p.paragraph_format.space_after=Pt(0)
        run(p,v,bold=(i==0 or j==0),size=8.5)
        if i==0:
            sh=OxmlElement('w:shd'); sh.set(qn('w:val'),'clear'); sh.set(qn('w:fill'),'D9EAF7'); cell._tc.get_or_add_tcPr().append(sh)
q=d.add_paragraph(); q.paragraph_format.space_before=Pt(4)
run(q,'Reading the picture  ',bold=True,size=9.5); run(q,'catalytic residues (Ser225 carrying the acyl group, His528, Asp492) are blue, mutated positions orange. The 10 positions lie 4.0 to 10.4 Å from the carbon that the water attacks, with E226, F495, S131 and W397 closest. Distances come from one simulated frame and move with thermal motion.',size=9.5)
d.add_page_break()
# ---------- page 3 gallery
header('The 15 mutants in the active site','3 Wild-type residue against the mutant residue, one panel each')
d.add_picture(F+'structure_mutant_gallery.png',width=Cm(25.2)); d.paragraphs[-1].alignment=1
q=d.add_paragraph(); run(q,'Each mutant comes from its own simulated structure, aligned on the Cα atoms of the wild type, so side-chain positions also reflect thermal motion. F415H is drawn as the protonated histidine (HIP) in the setup, which is still an open decision.',size=9,color=GREY)
d.add_page_break()
# ---------- page 4
header('Wild-type calibration','4 Reference values and fitted profiles')
t=grid([13.65,13.65])
pic(t.cell(0,0),M+'image3.png',13.0,('Step 1, RS → TS1 → intermediate. ','Wild type, Pinto structure; α 94.5, H12 76.5 give ΔG‡ 19.31 and ΔG° +11.41 kcal/mol.'),first=True)
pic(t.cell(0,1),M+'image4.png',13.0,('Step 2, intermediate → TS2 → product. ','α −76.5, H12 102.5 give ΔG‡ 1.82 and ΔG° −21.80 kcal/mol.'),first=True)
t=grid([13.65,13.65])
pic(t.cell(0,0),M+'image6.png',13.0,('Reference values. ','Pinto and Pedro, wild type only; step values for Pedro are not reported.'),first=True)
c=t.cell(0,1); lead(c,'Calibration  ','α and H12 were fitted once on the wild type against Pinto’s two steps and are never refitted.',first=True,after=3)
bullet(c,'Pinto structure: ','19.31 / +11.41 (step 1) and 1.82 / −21.80 (step 2), against targets 19.35 / +11.36 and 1.86 / −21.82.')
bullet(c,'Pedro structure (used for all mutants): ','same α and H12 give 19.23 / +12.04 and 2.21 / −21.12 kcal/mol, so the wild type is reproduced within 0.7.')
bullet(c,'Overall barrier ','= step 1 here (19.2), against 18.22 from the steered-MD estimate.')
bullet(c,'Caution: ','reproducing the targets is calibration, not a test of predictive accuracy.')
d.add_page_break()
# ---------- page 3
header('Design and method','5 What was run')
t=grid([13.4,13.9])
pic(t.cell(0,0),F+'fig5_experimental_design.png',12.9,('Design. ','16 structures × 2 steps now (one replica); three replicas later for error bars.'),first=True)
c=t.cell(0,1); lead(c,'Method','',first=True,after=3)
bullet(c,'Model. ','Mapping-potential EVB/FEP, 51 λ windows per step, 0.5 fs time step, 303 K, OpenCL on GPU; H = [[V1, H12], [H12, V2 + α]].')
bullet(c,'Sampling. ','Per window 2,500 equilibration and 40,000 production steps; each leg has about 2.2 million production steps.')
bullet(c,'Equilibration. ','Stepwise heating, then 1 ns NPT; done on CPU nodes, production on the GPU node (about 9 h per step 1, 17 h per step 2 on the faster card).')
bullet(c,'Parameters. ','α and H12 enter only in the analysis, so refitting needs no new simulation.')
bullet(c,'Step 1 restraints. ','Flat-bottom, C1–Ow ≤ 4.0 Å and Hw2–NE2 ≤ 2.5 Å, to keep the reactive water in place; none in step 2.')
bullet(c,'Structures. ','Wild type plus the 15 mutants of the Pedro set, one MD frame each.')
lead(c,'Planned analyses','',after=3).paragraph_format.space_before=Pt(8)
bullet(c,'','ΔG‡ against ΔG° across mutants (first version on page 6).')
bullet(c,'','Electrostatic and non-electrostatic parts of ΔΔG‡ per mutant.')
bullet(c,'','Three replicas per step: mean and SEM instead of single values.')
d.add_page_break()
# ---------- page 4
header('Results so far','6 Wild type and eleven mutants, both steps, one replica each')
t=grid([13.65,13.65])
pic(t.cell(0,0),F+'h_barriers.png',13.1,('Barriers. ','Wild type blue, mutants orange, kcal/mol; dotted line = wild type.'),first=True)
pic(t.cell(0,1),F+'h_reaction.png',13.1,('Reaction free energies. ','Step 1 R → I, step 2 I → P, kcal/mol.'),first=True)
t=grid([13.65,13.65])
c=t.cell(0,0)
rows=[('Structure','Step 1 ΔG‡','Step 1 ΔG°','Step 2 ΔG‡','Step 2 ΔG°','ΔΔG‡ vs WT'),('Pinto reference','19.35','+11.36','1.86','−21.82','–'),('Wild type','19.23','+12.04','2.21','−21.12','–'),('S131G','17.55','+12.29','1.01','−24.62','−1.68'),('F424Q','18.45','+10.30','2.75','−20.20','−0.78'),('S416G','18.51','+9.44','2.31','−21.90','−0.72'),('E226T','19.04','+14.67','1.04','−24.64','−0.19'),('R411A','19.65','+12.63','1.73','−24.13','+0.42'),('F415A','20.36','+13.31','1.26','−22.04','+1.13'),('S419G','20.66','+12.48','2.58','−20.37','+1.43'),('F495I','21.20','+15.70','0.33','−25.41','+1.97'),('F424N','21.34','+16.21','1.50','−23.22','+2.11'),('F415H','21.64','+13.84','1.40','−23.50','+2.41'),('H488A','21.71','+17.30','1.40','−20.64','+2.48')]
tb=c.add_table(rows=len(rows),cols=6); tb.style='Table Grid'; tb.autofit=False
ws=[3.0,1.9,1.9,1.9,1.9,2.0]
for i,r in enumerate(rows):
    for j,(v,w) in enumerate(zip(r,ws)):
        cell=tb.cell(i,j); cell.width=Cm(w); p=cell.paragraphs[0]; p.paragraph_format.space_after=Pt(0)
        run(p,v,bold=(i==0 or i==2),size=8.5)
        if i==0:
            sh=OxmlElement('w:shd'); sh.set(qn('w:val'),'clear'); sh.set(qn('w:fill'),'D9EAF7'); cell._tc.get_or_add_tcPr().append(sh)
q=c.add_paragraph(); run(q,'kcal/mol; ΔG‡ = barrier, ΔG° = reaction free energy; same α and H12 for every structure.',size=8,color=GREY)
bullet(c,'S131G ','lowers the step 1 barrier most (−1.7); F424Q and S416G a little (−0.8, −0.7); H488A, F415H, F424N and F495I raise it by 2.0 to 2.5; E226T and R411A stay within 0.5.')
bullet(c,'Same change, different effect: ','F424N raises and F424Q lowers the barrier; S416G lowers and S419G raises it (−0.7, +1.4). The residue and its place both matter.')
bullet(c,'Step 2 ','barriers are lower than the wild type (2.2) in eight mutants (0.3 to 1.7) and 0.1 to 0.5 higher in S416G, S419G and F424Q; step 2 never limits the overall barrier.')
pic(t.cell(0,1),F+'h_relation.png',13.1,('ΔG‡ against ΔG°. ','One point per structure, line fit for orientation only; the sketch of the planned relation is now filled with data.'),first=True)
q=t.cell(0,1).add_paragraph(); run(q,'Read with care  ',bold=True,size=9.5); run(q,'one replica per bar and no error bars: differences of a few kcal/mol are unresolved, and the slopes above rest on twelve points.',size=9.5)
d.add_page_break()
# ---------- page 7 profiles
header('Profiles against the wild type','7 Step 1, water attack: one panel per mutant')
pic(d,F+'h_profiles_step1.png',25.4,('Step 1, water attack. ','Wild type blue, mutant orange; red text: ΔG‡ wild type → mutant, ΔΔG‡ (kcal/mol).'),first=False)
d.paragraphs[-2].alignment=1
d.add_page_break()
header('Profiles against the wild type','8 Step 2, TPA release, and what comes next')
pic(d,F+'h_profiles_step2.png',22.0,('Step 2, TPA release (zoom on the barrier). ','Same layout.'),first=False)
d.paragraphs[-2].alignment=1
lead(d,'Status  ','12 of 16 structures have both steps (wild type and eleven mutants). F495A has both steps, but its step 2 window check reports a gap, so it is held out; R411Q has gaps in both steps and needs both repeated. For S416A and W397A step 2 is done and step 1 did not start, because the reacting water sat 4.35 and 4.39 Å from C1 after equilibration (limit 4.25 Å); they are being re-equilibrated with another seed, result expected on 23 December.',after=2)
lead(d,'Next  ','independent replicas for error bars; repeat the comparison with the refitted wild-type α and H12 (93.5 / 75.5 and −77.0 / 103.5) as a robustness check; electrostatic split of ΔΔG‡.',after=2)
lead(d,'To decide  ','15 or 17 mutants; whether F415H means a protonated histidine; effect of the step 1 restraints on R411Q, S131G and W397A; whether to repeat R411Q and F495A step 2 now.',after=0)
d.add_page_break()
# ---------- page 8 analysis
header('Analysis','9 What the first results say, and what they do not')
t=grid([14.6,12.7])
c=t.cell(0,0)
lead(c,'1  Step 1 limits the rate in every structure. ','In all twelve structures the first barrier (17.6 to 21.7 kcal/mol) is higher than the intermediate energy plus the second barrier (11.8 to 18.7), so the overall barrier equals the step 1 barrier. Step 2 barriers are small (0.3 to 2.8) and cannot change the ranking.',first=True,after=5,size=10)
lead(c,'2  S131G lowers the barrier most. ','It reaches 17.6 (−1.7 against wild type), the only value below the 18.2 reference from Platero-Rochart, which comes from a different method; F424Q (18.4) and S416G (18.5) are just above it. E226T and R411A stay within 0.5 of the wild type; F415A (+1.1), S419G (+1.4), F495I (+2.0), F424N (+2.1), F415H (+2.4) and H488A (+2.5) raise it.',after=5,size=10)
lead(c,'3  A less stable intermediate usually means a higher barrier. ','Across the twelve structures the step 1 barrier rises by about 0.45 kcal/mol for each kcal/mol of intermediate energy (correlation 0.74). H488A (intermediate +5.3, barrier +2.5), F424N (+4.2, +2.1), F495I (+3.7, +2.0), F424Q (−1.7, −0.8) and S416G (−2.6, −0.7) follow it. E226T (+2.6, −0.2), S131G (+0.3, −1.7) and S419G (+0.4, +1.4) break the pattern, so the intermediate is not the whole story. For step 2 the slope is 0.32 (correlation 0.81), over a range of only 0.3 to 2.8.',after=5,size=10)
lead(c,'4  Distance to the reaction centre does not predict the effect. ','Positions 4.5 to 10.4 Å from C1 give anything between −1.7 and +2.5. The largest increases come from H488, F415 and F424 (9 to 10 Å) and F495I (4.5 Å), while E226 at 4.0 Å barely moves the barrier and S131 at 4.9 Å lowers it. The residue counts as well as the place: F424N +2.1 against F424Q −0.8, S416G −0.7 against S419G +1.4. Long-range effects would point to electrostatics or to changes in the surrounding structure; with one frame per structure, sampling is the other possibility.',after=5,size=10)
lead(c,'5  Step 2 is lower in most mutants. ','The barrier falls by 0.5 to 1.9 in eight of eleven mutants (S416G, S419G and F424Q are 0.1 to 0.5 higher), and the product is more stable by 0.8 to 4.3 kcal/mol in eight of eleven (H488A, S419G and F424Q are less stable by 0.5 to 0.9). Most shifts have one sign, so the wild-type step 2 value may simply be high; it does not touch the overall barrier.',after=5,size=10)
c=t.cell(0,1)
pic(c,F+'h_distance.png',12.3,('ΔΔG‡ of step 1 against distance. ','One point per mutant against the wild type; F415 appears twice (A, H).'),first=True)
rows=[('Mutant','ΔΔG‡ 1','ΔΔG° 1','ΔΔG‡ 2','ΔΔG° 2','Overall'),('Wild type','–','–','–','–','19.2'),('S131G','−1.7','+0.3','−1.2','−3.5','17.6'),('F424Q','−0.8','−1.7','+0.5','+0.9','18.4'),('S416G','−0.7','−2.6','+0.1','−0.8','18.5'),('E226T','−0.2','+2.6','−1.2','−3.5','19.0'),('R411A','+0.4','+0.6','−0.5','−3.0','19.6'),('F415A','+1.1','+1.3','−1.0','−0.9','20.4'),('S419G','+1.4','+0.4','+0.4','+0.8','20.7'),('F495I','+2.0','+3.7','−1.9','−4.3','21.2'),('F424N','+2.1','+4.2','−0.7','−2.1','21.3'),('F415H','+2.4','+1.8','−0.8','−2.4','21.6'),('H488A','+2.5','+5.3','−0.8','+0.5','21.7')]
tb=c.add_table(rows=len(rows),cols=6); tb.style='Table Grid'; tb.autofit=False
for i,r in enumerate(rows):
    for j,v in enumerate(r):
        cell=tb.cell(i,j); cell.width=Cm(2.6 if j==0 else 2.0); p=cell.paragraphs[0]; p.paragraph_format.space_after=Pt(0)
        run(p,v,bold=(i==0 or j==0),size=8.5)
        if i==0:
            sh=OxmlElement('w:shd'); sh.set(qn('w:val'),'clear'); sh.set(qn('w:fill'),'D9EAF7'); cell._tc.get_or_add_tcPr().append(sh)
q=c.add_paragraph(); run(q,'Differences from the wild type in kcal/mol; 1 = step 1, 2 = step 2; ΔΔG° = reaction free energy; Overall = overall barrier.',size=8,color=GREY)
lead(d,'Not shown yet  ','one replica per structure and no error bars, so a difference near 1 kcal/mol is not yet an effect; α and H12 were fixed from the wild type and mutants may need their own; F415H step 1 and H488A step 2 carry drift flags, so F415H +2.4 needs care; the F495I step 2 profile has only 15 bins and its transition state sits at the first bins; profiles have 15 to 21 bins; 11 of 15 mutants are in (F495A and R411Q held out, S416A and W397A step 1 pending, see page 8).',after=2,size=10).paragraph_format.space_before=Pt(6)
lead(d,'Next tests  ','three replicas per step for error bars; split ΔΔG‡ into electrostatic and non-electrostatic parts to tell direct from long-range effects; repeat with the refitted wild-type α and H12; redraw the distance plot with all 15 mutants (4 still to come).',after=0,size=10)
d.save(OUT)
