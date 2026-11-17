#!/usr/bin/env python3
"""Build the standalone MHETase proposal from its current Markdown source.

Document-generation dependencies: python-docx and PyMuPDF, not required for MD.
No historical proposal is imported: unrelated case studies and embedded media
must not reappear when this proposal is regenerated.
"""
from pathlib import Path
from zipfile import ZipFile
import hashlib
import io
import json
from docx import Document
from docx.shared import Inches, Pt, RGBColor
import pymupdf

PROJECT = Path(__file__).resolve().parents[1]


def build():
    source_path = PROJECT / 'proposal/PROPOSAL.md'
    out = PROJECT / 'proposal/MHETase_project_proposal_two_step_deacylation.docx'
    source = source_path.read_text()
    doc = Document()
    section = doc.sections[0]
    section.header.paragraphs[0].text = 'MHETase | Two-step deacylation EVB project'
    normal = doc.styles['Normal']
    normal.font.name = 'Calibri'
    normal.font.size = Pt(11)
    normal.paragraph_format.space_after = Pt(7)
    for style in ('Title', 'Heading 1', 'Heading 2'):
        doc.styles[style].font.color.rgb = RGBColor.from_string('183247')
    lines = iter(source.splitlines())
    table = None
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
                table.style = 'Light Shading Accent 1'
            row = table.add_row().cells
            for cell, value in zip(row, cells):
                cell.text = value
            continue
        table = None
        if line.startswith('# '):
            doc.add_heading(line[2:], 0)
        elif line.startswith('## '):
            doc.add_heading(line[3:], 1)
        elif line.startswith('- '):
            doc.add_paragraph(line[2:], style='List Bullet')
        else:
            doc.add_paragraph(line.replace('**', '').replace('`', ''))
    doc.add_heading('Two-step reaction scheme', 1)
    svg_path = PROJECT / 'docs/two_step_mechanism.svg'
    with pymupdf.open(stream=svg_path.read_bytes(), filetype='svg') as vector:
        with pymupdf.open('pdf', vector.convert_to_pdf()) as pdf:
            png = pdf[0].get_pixmap(matrix=pymupdf.Matrix(1.5, 1.5)).tobytes('png')
    doc.add_picture(io.BytesIO(png), width=Inches(6))
    doc.add_paragraph('Mechanistic schematic and input status; not a calculated free-energy profile.')
    doc.core_properties.title = 'MHETase two-step deacylation: progress and remaining validation'
    doc.core_properties.subject = 'MHETase EVB implementation, evidence and next milestones'
    doc.core_properties.comments = 'Standalone proposal generated from proposal/PROPOSAL.md.'
    doc.save(out)
    verified = Document(out)
    assert 'MHETase' in verified.paragraphs[0].text
    assert len(verified.tables) == 1
    with ZipFile(out) as z:
        assert z.testzip() is None
        xml = b' '.join(z.read(n) for n in z.namelist() if n.endswith('.xml')).decode()
        assert 'Kemp' not in xml and 'Water EVB' not in xml
        assert len([n for n in z.namelist() if n.startswith('word/media/')]) == 1
    provenance = {
        'scope': 'Standalone MHETase-only proposal; no historical proposal imported.',
        'source': 'proposal/PROPOSAL.md',
        'source_sha256': hashlib.sha256(source_path.read_bytes()).hexdigest(),
        'mechanism_image_source': 'docs/two_step_mechanism.svg',
        'output_sha256': hashlib.sha256(out.read_bytes()).hexdigest(),
        'historical_document_parts_imported': False,
        'contains_progress_table': True,
        'note': 'Only the MHETase mechanism image is embedded. Reaction water is part of the MHETase chemistry, not a separate water-model project.'
    }
    (PROJECT / 'proposal/build_provenance.json').write_text(json.dumps(provenance, indent=2)+'\n')
    print(out)


if __name__ == '__main__':
    build()
