#!/usr/bin/env python3
"""Append actual native-replica and lab-setup evidence, preserving proposal parts.

Instructor build dependencies: PyMuPDF and lxml. Original text, figures and other ZIP parts
are retained; only our tagged progress block is replaced on subsequent builds.
"""
import io
import json
from pathlib import Path
from zipfile import ZipFile
from lxml import etree as ET

REPO=Path(__file__).resolve().parents[2]
W='http://schemas.openxmlformats.org/wordprocessingml/2006/main'
R='http://schemas.openxmlformats.org/officeDocument/2006/relationships'
REL='http://schemas.openxmlformats.org/package/2006/relationships'
WP='http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing'
A='http://schemas.openxmlformats.org/drawingml/2006/main'
PIC='http://schemas.openxmlformats.org/drawingml/2006/picture'
TAG='NativeReplicaProgress20261116'


def paragraph(text,heading=False):
    p=ET.Element('{'+W+'}p')
    if heading:
        prop=ET.SubElement(p,'{'+W+'}pPr');ET.SubElement(prop,'{'+W+'}pStyle',{'{'+W+'}val':'Heading2'})
    run=ET.SubElement(p,'{'+W+'}r');ET.SubElement(run,'{'+W+'}t').text=text
    return p


def picture(rid,number,name,cx,cy):
    # DrawingML inline picture, using only a newly added image relationship.
    text=f'''<w:p xmlns:w="{W}" xmlns:r="{R}" xmlns:wp="{WP}" xmlns:a="{A}" xmlns:pic="{PIC}"><w:r><w:drawing><wp:inline distT="0" distB="0" distL="0" distR="0"><wp:extent cx="{cx}" cy="{cy}"/><wp:docPr id="{number}" name="{name}"/><wp:cNvGraphicFramePr><a:graphicFrameLocks noChangeAspect="1"/></wp:cNvGraphicFramePr><a:graphic><a:graphicData uri="{PIC}"><pic:pic><pic:nvPicPr><pic:cNvPr id="0" name="{name}"/><pic:cNvPicPr/></pic:nvPicPr><pic:blipFill><a:blip r:embed="{rid}"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill><pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="{cx}" cy="{cy}"/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr></pic:pic></a:graphicData></a:graphic></wp:inline></w:drawing></w:r></w:p>'''
    return ET.fromstring(text)


def update():
    import pymupdf as fitz
    # Preserve existing prefix choices in the main document where possible.
    target=REPO/'WT_OpenMM_Start/project_docs/MHETase_project_proposal_updated_with_Kemp_EVB_Workshop.docx'
    stats=json.loads((REPO/'Kemp_EVB/demo_results/native_q6_replicas/replica_statistics.json').read_text())
    if stats['n']!=2 or stats['replica_seeds']!=[101,202]:raise ValueError('Expected both completed native replicas101/202.')
    with ZipFile(target) as z:
        info=z.infolist();original={i.filename:z.read(i.filename) for i in info}
    for _,ns in ET.iterparse(io.BytesIO(original['word/document.xml']),events=['start-ns']):
        prefix,uri=ns
        if prefix and not prefix.startswith('ns'):ET.register_namespace(prefix,uri)
    ET.register_namespace('w',W);ET.register_namespace('r',R)
    tree=ET.fromstring(original['word/document.xml']);body=tree.find('{'+W+'}body')
    for node in list(body):
        tag=node.find('.//{'+W+'}tag')
        if node.tag=='{'+W+'}sdt' and tag is not None and tag.get('{'+W+'}val')==TAG:body.remove(node)
    before=[ET.tostring(e) for e in body]
    block=ET.Element('{'+W+'}sdt');prop=ET.SubElement(block,'{'+W+'}sdtPr');ET.SubElement(prop,'{'+W+'}tag',{'{'+W+'}val':TAG});content=ET.SubElement(block,'{'+W+'}sdtContent')
    content.append(paragraph('16 November2026 — native Q6 replicas and new lab Amber setup',True))
    values=stats['barriers_kcal_mol'];mean=stats['mean_barrier_kcal_mol'];sd=stats['sample_sd_kcal_mol'];sem=stats['sem_kcal_mol']
    content.append(paragraph(f'Kemp: two freshly reconstructed shortened native Qdyn6/Qfep6 replicas (seeds101/202) give {values[0]:.2f} and {values[1]:.2f} kcal/mol. Mean={mean:.2f}, sample SD={sd:.3f}, SEM={sem:.3f} kcal/mol. SD uses n−1; SEM=SD/sqrt(n). These are conditional estimates from coarse native QFEP bins, not a reproduced physical barrier.'))
    content.append(paragraph('Each replica uses2.7ps shortened preparation and51windows×200steps×1fs=10.2ps production. The paper reports13.2±0.6kcal/mol (Des27.7-IN, replicaSD;30replicas), following30ns equilibration and10.2ns production per replica. The short protocol was used because this CPU workspace has no connected HPC scheduler. Longer simulations can improve overlap, starting-state relaxation and uncertainty checks; they do not guarantee agreement or repair missing provenance/changed physics. Two replicas give a very uncertain SEM and cannot measure common bias.'))
    content.append(paragraph('The saved EVBOpenMM adaptation gives9.57kcal/mol, with a different boundary/electrostatics, thermostat, timestep and analysis setup. Do not pool Q6 and OpenMM into one replica mean. The grey line/band is the paper barrier height/replicaSD; blue in each viewer identifies the specified computed result. Parameter matching in the OpenMM scan remains a teaching sensitivity exercise, not independent validation.'))
    content.append(paragraph('MHETase: the new supplied Gaussian/Amber lab files were used for separate ff14SB/TIP3P classical endpoint candidates. Both84,829-particle states completed finite-force checks, bounded minimization and0.05ps restrained OpenMM dynamics with DCD/energy output. Mapping distinguishes STP25(acyl Ser), STM27(intermediate) andTPA17(product). Sequence matches561aligned WT residues, with five disulfide-distance pairs.'))
    content.append(paragraph('Remaining MHETase work: review calcium omitted from the supplied structures versus6QZ4; confirm pH/protonation and charge-fit provenance (MK/ESP is shown, subsequent RESP is not documented); validate the His relay, reactive terms and same-model reference calibration. The18-atom TPA xTB XYZ does not match the17-atom Gaussian job and is excluded. The short endpoint checks establish execution, not equilibrium or reactive EVB readiness.'))
    relpath='word/_rels/document.xml.rels';rels=ET.fromstring(original[relpath]);prefix='rIdNativeProgress20261116'
    for old in list(rels):
        if old.get('Id','').startswith(prefix):rels.remove(old)
    added={};ids=[int(e.get('id')) for e in tree.iter('{'+WP+'}docPr') if e.get('id','').isdigit()];number=max(ids+[0])+1
    for i,(folder,name,title) in enumerate([('native_q6_short','profile.svg','Native Q6 seed101 profile'),('native_q6_replicas','replicas.svg','Independent shortened Q6 replicas and SEM')]):
        svg=(REPO/'Kemp_EVB/demo_results'/folder/name).read_bytes();doc=fitz.open(stream=svg,filetype='svg');pdf=fitz.open('pdf',doc.convert_to_pdf());pix=pdf[0].get_pixmap(matrix=fitz.Matrix(1.5,1.5));image=pix.tobytes('png');doc.close();pdf.close()
        media=f'media/native_progress_20261116_{i}.png';rid=prefix+str(i);ET.SubElement(rels,'{'+REL+'}Relationship',Id=rid,Type=R+'/image',Target=media);added['word/'+media]=image
        content.append(paragraph(title,True));cx=4937760;cy=round(cx*pix.height/pix.width);content.append(picture(rid,number+i,title,cx,cy))
    content.append(paragraph('Sources: Listov et al., Nature2025, DOI10.1038/s41586-025-09136-2, Supplementary Table3; published inputs DOI10.5281/zenodo.14563437. Updated workflow, native output, full-protocol requirements and calibration-history citations: https://nd7996.github.io/Kemp-EVB-Workshop/ and https://github.com/ND7996/EVB_MHETase/tree/main/Kemp_EVB . MHETase audit: WT_OpenMM_Start/docs/LAB_GAUSSIAN_AMBER_AUDIT.md.'))
    position=next((i for i,e in enumerate(body) if e.tag=='{'+W+'}sectPr'),len(body));body.insert(position,block)
    assert [ET.tostring(e) for e in body if e is not block]==before,'Existing proposal content changed.'
    replacements={'word/document.xml':ET.tostring(tree,encoding='utf-8',xml_declaration=True),relpath:ET.tostring(rels,encoding='utf-8',xml_declaration=True)}
    if b'Extension="png"' not in original['[Content_Types].xml']:raise ValueError('Expected existing PNG content type; no original package types modified.')
    temp=target.with_suffix('.pending.docx')
    with ZipFile(temp,'w') as z:
        for entry in info:
            if entry.filename not in added:z.writestr(entry,replacements.get(entry.filename,original[entry.filename]))
        for name,data in added.items():z.writestr(name,data)
    with ZipFile(temp) as z:
        assert z.testzip() is None
        for name,data in original.items():
            if name not in replacements and name not in added:assert z.read(name)==data,name
    temp.replace(target);print(f'Updated tagged addendum, preserving existing proposal: {target}')


if __name__=='__main__':update()
