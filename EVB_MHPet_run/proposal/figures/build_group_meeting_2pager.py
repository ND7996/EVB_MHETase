from docx import Document
from docx.shared import Cm, Pt, RGBColor
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
F='/home/claude/evbclone2/EVB_MHPet_run/proposal/figures/'
d=Document(); s=d.sections[0]
s.orientation=WD_ORIENT.LANDSCAPE; s.page_width=Cm(29.7); s.page_height=Cm(21.0)
for m in ('left_margin','right_margin'): setattr(s,m,Cm(1.2))
s.top_margin=Cm(1.0); s.bottom_margin=Cm(0.9)
st=d.styles['Normal']; st.font.name='Calibri'; st.font.size=Pt(10); st.paragraph_format.space_after=Pt(0); st.paragraph_format.space_before=Pt(0)
GREY=RGBColor(0x66,0x66,0x66)
def run(p,t,bold=False,size=None,color=None,italic=False):
    r=p.add_run(t); r.bold=bold; r.italic=italic
    if size: r.font.size=Pt(size)
    if color: r.font.color.rgb=color
    return r
def para(cell_or_doc,t='',**k):
    p=cell_or_doc.add_paragraph(); 
    if t: run(p,t,**k)
    return p
def nobord(tbl):
    tblPr=tbl._tbl.tblPr; b=OxmlElement('w:tblBorders')
    for e in ('top','left','bottom','right','insideH','insideV'):
        x=OxmlElement('w:'+e); x.set(qn('w:val'),'nil'); b.append(x)
    tblPr.append(b)
def fixw(tbl,widths):
    tbl.autofit=False
    for row in tbl.rows:
        for c,w in zip(row.cells,widths): c.width=Cm(w)
def cellpic(cell,path,w,cap=None,first=False):
    p=cell.paragraphs[0] if first else cell.add_paragraph()
    p.add_run().add_picture(path,width=Cm(w))
    if cap:
        q=cell.add_paragraph(); q.paragraph_format.space_after=Pt(4); a,b=cap; run(q,a,bold=True,size=8.5); run(q,b,size=8.5,color=GREY)
def header(t,sub):
    p=d.add_paragraph(); run(p,t,bold=True,size=15); run(p,'   '+sub,size=10,color=GREY); p.paragraph_format.space_after=Pt(3)
# page 1
d.paragraphs[0]._element.getparent().remove(d.paragraphs[0]._element) if d.paragraphs else None
header('MHETase deacylation: two-step EVB','group meeting, 16 December 2026')
p=d.add_paragraph(); run(p,'Question  ',bold=True,size=10); run(p,'Can a calibrated two-state EVB model resolve both deacylation events (step 1 water attack, step 2 TPA release) and show how each mutation shifts the barriers?',size=10); p.paragraph_format.space_after=Pt(1)
p=d.add_paragraph(); run(p,'Hypothesis  ',bold=True,size=10); run(p,'With α and H12 fitted on the wild type and never changed, mutations near the water, the oxyanion site or the substrate give reproducible ΔΔG‡.',size=10); p.paragraph_format.space_after=Pt(4)
t=d.add_table(rows=1,cols=2); nobord(t); fixw(t,[13.4,13.9])
cellpic(t.cell(0,0),F+'fig5_experimental_design.png',12.9,('Design. ','16 structures × 2 steps now; 3 replicas later for error bars.'),first=True)
cellpic(t.cell(0,1),F+'h_barriers.png',13.4,('Barriers. ','Wild type blue, mutants orange, one replica each, kcal/mol; dotted line = wild type.'),first=True)
cellpic(t.cell(0,1),F+'h_reaction.png',13.4,('Reaction free energies. ','Step 1 R→I and step 2 I→P, kcal/mol, same settings.'))
d.add_page_break()
# page 2
header('Free-energy profiles against the wild type','one panel per finished mutant')
t=d.add_table(rows=1,cols=2); nobord(t); fixw(t,[13.65,13.65])
cellpic(t.cell(0,0),F+'h_profiles_step1.png',13.2,('Step 1, water attack. ','Wild type blue, mutant orange; red text gives ΔG‡ (wild type → mutant) and ΔΔG‡, kcal/mol.'),first=True)
cellpic(t.cell(0,1),F+'h_profiles_step2.png',13.2,('Step 2, TPA release (zoom on the barrier). ','Same layout.'),first=True)
p=d.add_paragraph(); p.paragraph_format.space_before=Pt(3)
run(p,'Status  ',bold=True,size=10)
run(p,'7 of 16 structures finished both steps (wild type, S131G, E226T, R411A, F415A, F415H, H488A). Step 1 is still queued for F424N, F424Q, F495A, F495I; R411Q step 2 must be repeated; S416A, S416G, S419G, W397A are running or queued. Expected done 20–21 Dec.',size=10)
p=d.add_paragraph(); p.paragraph_format.space_before=Pt(2)
run(p,'Read with care  ',bold=True,size=10); run(p,'one replica per bar, no error bars: differences of a few kcal/mol are unresolved. Next: replicas.',size=10)
d.save('/home/claude/two/MHETase_group_meeting_2pager.docx')
