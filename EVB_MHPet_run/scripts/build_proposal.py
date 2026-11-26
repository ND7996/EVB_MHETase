#!/usr/bin/env python3
"""Build the standalone MHETase proposal from its current Markdown source.

Document-generation dependencies: python-docx and PyMuPDF, not required for MD.
No historical proposal is imported: unrelated case studies and embedded media
must not reappear when this proposal is regenerated.
"""
from pathlib import Path
from zipfile import ZipFile
import hashlib
import json
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

PROJECT = Path(__file__).resolve().parents[1]



def add_editable_pathway(doc):
    """Add Figure 1 as a native Word table so users can edit every label."""
    table = doc.add_table(rows=1, cols=3)
    table.style = 'Table Grid'
    table.autofit = False
    table.alignment = 0
    boxes = [
        ('START →', 'Water approaches the MHET-derived group attached to a serine in the enzyme.', 'EAF2F8'),
        ('STEP 1 · Water attack', 'Water bonds to the group’s central carbon. Protons move through histidine and aspartate, forming a provisional tetrahedral intermediate.', 'FFF3DD'),
        ('→ STEP 2 · TPA release', 'The bond to serine breaks. A proton returns to serine, TPA is released, and the catalytic serine is restored.', 'E7F2E9'),
    ]
    for cell, (heading, body, fill) in zip(table.rows[0].cells, boxes):
        cell.width = Inches(2.08)
        cell.vertical_alignment = 1
        cell.text = ''
        p = cell.paragraphs[0]
        p.paragraph_format.space_after = Pt(4)
        run = p.add_run(heading)
        run.bold = True
        run.font.size = Pt(10)
        p = cell.add_paragraph(body)
        p.paragraph_format.space_after = Pt(2)
        p.paragraph_format.line_spacing = 1.05
        for run in p.runs:
            run.font.size = Pt(9.5)
        tc_pr = cell._tc.get_or_add_tcPr()
        shade = OxmlElement('w:shd')
        shade.set(qn('w:fill'), fill)
        tc_pr.append(shade)
        margins = OxmlElement('w:tcMar')
        for side in ('top', 'start', 'bottom', 'end'):
            node = OxmlElement(f'w:{side}')
            node.set(qn('w:w'), '130')
            node.set(qn('w:type'), 'dxa')
            margins.append(node)
        tc_pr.append(margins)
    return table


def build():
    source_path = PROJECT / 'proposal/PROPOSAL.md'
    out = PROJECT / 'proposal/MHETase_project_proposal_two_step_deacylation.docx'
    source = source_path.read_text(encoding='utf-8')
    doc = Document()
    section = doc.sections[0]
    section.header.paragraphs[0].text = 'MHETase | Two-step deacylation EVB project'
    normal = doc.styles['Normal']
    normal.font.name = 'Calibri'
    normal.font.size = Pt(11)
    normal.paragraph_format.space_after = Pt(7)
    for style in ('Title', 'Heading 1', 'Heading 2'):
        doc.styles[style].font.color.rgb = RGBColor.from_string('000000')
    title_style_ppr = doc.styles['Title']._element.get_or_add_pPr()
    title_border = title_style_ppr.find(qn('w:pBdr'))
    if title_border is not None:
        title_style_ppr.remove(title_border)
    lines = iter(source.splitlines())
    table = None
    in_references = False
    for line in lines:
        if not line.strip():
            table = None
            continue
        if line.startswith('|'):
            cells = [x.strip() for x in line.strip().strip('|').split('|')]
            if all(set(x) <= set('-: ') for x in cells):
                continue
            if table is None:
                table = doc.add_table(rows=0, cols=len(cells))
                table.style = 'Table Grid'
            row = table.add_row().cells
            for cell, value in zip(row, cells):
                cell.text = value
            continue
        table = None
        if line.startswith('# '):
            title_para = doc.add_heading(line[2:], 0)
            title_ppr = title_para._p.get_or_add_pPr()
            title_border = title_ppr.find(qn('w:pBdr'))
            if title_border is not None:
                title_ppr.remove(title_border)
        elif line.startswith('#### '):
            doc.add_heading(line[5:], 3)
        elif line.startswith('### '):
            in_references = line[4:] == 'Selected references'
            doc.add_heading(line[4:], 2)
        elif line.startswith('## '):
            in_references = False
            if line[3:] in ('The two chemical changes', 'Reactive atom map'):
                doc.add_page_break()
            doc.add_heading(line[3:], 1)
        elif line.startswith('![') and '](' in line:
            target = line.split('](', 1)[1].rsplit(')', 1)[0]
            if 'flowchart' in target:
                add_editable_pathway(doc)
            else:
                image_path = (source_path.parent / target).resolve()
                if not image_path.is_file():
                    raise FileNotFoundError(f'Proposal figure not found: {image_path}')
                picture = doc.add_picture(str(image_path), width=Inches(6.35))
                picture._inline.docPr.set('descr', line.split('![', 1)[1].split(']', 1)[0])
        elif line.startswith('- '):
            doc.add_paragraph(line[2:], style='List Bullet')
        else:
            para = doc.add_paragraph(line.replace('**', '').replace('`', ''))
            if in_references:
                para.paragraph_format.space_after = Pt(3)
                para.paragraph_format.line_spacing = 1.0
                para.paragraph_format.keep_together = True
                for run in para.runs:
                    run.font.size = Pt(9.5)
    doc.core_properties.title = 'Two Step EVB Model of MHETase Deacylation'
    doc.core_properties.subject = 'MHETase EVB implementation, evidence and next milestones'
    doc.core_properties.comments = 'Proposal generated from proposal/PROPOSAL.md; supervisor-resolved background and atom mapping integrated into the two-step mechanism.'

    widths = {(0, 3): (2.08, 2.08, 2.08), (1, 4): (0.82, 1.38, 2.08, 2.07), (2, 4): (1.45, 1.8, 1.5, 1.6), (3, 4): (1.4, 1.2, 1.0, 2.65), (4, 3): (1.55, 1.35, 3.45), (5, 3): (1.1, 2.85, 2.4)}
    for tbl_index, tbl in enumerate(doc.tables):
        tbl.autofit = False
        tbl.alignment = 0
        tbl_widths = widths.get((tbl_index, len(tbl.columns)))
        if tbl_widths:
            for row in tbl.rows:
                row_pr = row._tr.get_or_add_trPr()
                no_split = OxmlElement('w:cantSplit')
                row_pr.append(no_split)
                for idx, cell in enumerate(row.cells):
                    cell.width = Inches(tbl_widths[idx])
                    cell.vertical_alignment = 1
                    for para in cell.paragraphs:
                        para.paragraph_format.space_after = Pt(2)
                        para.paragraph_format.line_spacing = 1.0
                        for run in para.runs:
                            run.font.size = Pt(8.5)
                    tc_pr = cell._tc.get_or_add_tcPr()
                    margins = tc_pr.first_child_found_in('w:tcMar')
                    if margins is None:
                        margins = OxmlElement('w:tcMar')
                        tc_pr.append(margins)
                    for side in ('top', 'start', 'bottom', 'end'):
                        node = margins.find(qn(f'w:{side}'))
                        if node is None:
                            node = OxmlElement(f'w:{side}')
                            margins.append(node)
                        node.set(qn('w:w'), '90')
                        node.set(qn('w:type'), 'dxa')
                    borders = tc_pr.first_child_found_in('w:tcBorders')
                    if borders is None:
                        borders = OxmlElement('w:tcBorders')
                        tc_pr.append(borders)
                    for side in ('top', 'start', 'bottom', 'end', 'insideH', 'insideV'):
                        edge = borders.find(qn(f'w:{side}'))
                        if edge is None:
                            edge = OxmlElement(f'w:{side}')
                            borders.append(edge)
                        edge.set(qn('w:val'), 'single')
                        edge.set(qn('w:sz'), '4')
                        edge.set(qn('w:color'), 'D9D9D9')
            if tbl.rows:
                header = tbl.rows[0]
                tr_pr = header._tr.get_or_add_trPr()
                repeat = OxmlElement('w:tblHeader')
                repeat.set(qn('w:val'), 'true')
                tr_pr.append(repeat)
                for cell in header.cells:
                    tc_pr = cell._tc.get_or_add_tcPr()
                    if tbl_index != 0:
                        shading = OxmlElement('w:shd')
                        shading.set(qn('w:fill'), 'D9EAF7')
                        tc_pr.append(shading)
                    for para in cell.paragraphs:
                        for run in para.runs:
                            run.bold = True
    doc.save(out)
    verified = Document(out)
    assert 'MHETase' in verified.paragraphs[0].text
    assert len(verified.tables) == 6
    assert [len(t.columns) for t in verified.tables] == [3, 4, 4, 4, 3, 3]
    with ZipFile(out) as z:
        assert z.testzip() is None
        xml = b' '.join(z.read(n) for n in z.namelist() if n.endswith('.xml')).decode()
        assert 'Kemp' not in xml and 'Water EVB' not in xml
        assert len([n for n in z.namelist() if n.startswith('word/media/')]) == 5
    assert len(verified.inline_shapes) == 5
    provenance = {
        'scope': 'Standalone MHETase-only proposal; no historical proposal imported.',
        'source': 'proposal/PROPOSAL.md',
        'source_sha256': hashlib.sha256(source_path.read_bytes()).hexdigest(),
        'mechanism_image_source': 'docs/two_step_mechanism.svg',
        'progress_flowchart_source': 'docs/two_step_project_flowchart.svg',
        'contains_progress_flowchart': True,
        'output_sha256': hashlib.sha256(out.read_bytes()).hexdigest(),
        'historical_document_parts_imported': False,
        'contains_progress_table': True,
        'contains_atom_map_table': True,
        'published_mechanism_sources': 'docs/paper_mechanisms/sources.json',
        'embedded_mechanism_images': 3,
        'embedded_preliminary_profile_panels': 2,
        'embedded_diagnostic_figures': 0,
        'result_figure_sources': ['plots/leg1_orient_grid_profile.png', 'plots/leg2_grid_profile.png'],
        'profile_panel_provenance': 'proposal/figures/complete_profiles_provenance.json',
        'note': 'The proposal focuses on the two-step MHETase deacylation path; the reaction water is part of that enzyme mechanism.'
    }
    (PROJECT / 'proposal/build_provenance.json').write_text(json.dumps(provenance, indent=2)+'\n', encoding='utf-8')
    print(out)


if __name__ == '__main__':
    build()
