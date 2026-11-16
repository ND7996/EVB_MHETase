#!/usr/bin/env python3
"""Read native QFEP Part3 without interpolation or forced barrier matching."""
import argparse
import csv
import hashlib
import html
import json
from pathlib import Path
import re


def parse(text):
    if '# Part 3:' not in text and '# Part3:' not in text:raise ValueError('Missing QFEP Part3 summary.')
    block=re.split(r'# Part\s*3:',text, maxsplit=1)[1]
    rows=[]
    for line in block.splitlines():
        fields=line.split()
        if len(fields)<8 or not fields[0].isdigit():continue
        try:
            row={'bin':int(fields[0]),'gap_kcal_mol':float(fields[1]),'free_energy_kcal_mol':float(fields[2]),'points':int(fields[4]),'reactant_weight':float(fields[5]),'product_weight':float(fields[6])}
        except ValueError:continue
        if row['points']>0:rows.append(row)
    if not rows:raise ValueError('No populated native QFEP Part3 bins.')
    return rows


def summarize(rows):
    ids={r['bin'] for r in rows};missing=[i for i in range(min(ids),max(ids)+1) if i not in ids]
    # State-character split avoids selecting two noise minima from the same basin.
    left=[i for i,r in enumerate(rows) if r['reactant_weight']>=.5]
    right=[i for i,r in enumerate(rows) if r['product_weight']>.5]
    warnings=[];barrier=None;reaction=None;rs=ps=ts=None
    if missing:warnings.append('Unresolved internal bins; no interpolated barrier is reported.')
    if not left or not right:warnings.append('Both state-character basins are not resolved.')
    else:
        rs=min(left,key=lambda i:rows[i]['free_energy_kcal_mol']);ps=min(right,key=lambda i:rows[i]['free_energy_kcal_mol'])
        if ps<=rs:warnings.append('Reactant/product order is not resolved.')
        else:
            ts=max(range(rs,ps+1),key=lambda i:rows[i]['free_energy_kcal_mol'])
            if ts in (rs,ps):warnings.append('No interior maximum between state-character minima.')
            elif not missing:
                barrier=rows[ts]['free_energy_kcal_mol']-rows[rs]['free_energy_kcal_mol'];reaction=rows[ps]['free_energy_kcal_mol']-rows[rs]['free_energy_kcal_mol']
        if rs in (0,len(rows)-1) or ps in (0,len(rows)-1):warnings.append('At least one minimum is at the sampled edge; basin extent is uncertain.')
    shift=rows[rs]['free_energy_kcal_mol'] if rs is not None else rows[0]['free_energy_kcal_mol']
    return {'conditional_barrier_kcal_mol':round(barrier,2) if barrier is not None else None,'conditional_reaction_dg_kcal_mol':round(reaction,2) if reaction is not None else None,'reactant_bin':rows[rs]['bin'] if rs is not None else None,'product_bin':rows[ps]['bin'] if ps is not None else None,'maximum_bin':rows[ts]['bin'] if ts is not None else None,'internal_missing_bins':missing,'warnings':warnings,'reference_shift_kcal_mol':shift,'convergence_established':False,'paper_barrier_reproduced':False}


def analysis_settings(text):
    header=text.split('# Part 0:',1)[0]
    patterns={'windows':r'Number of files\s*=\s*(\d+)','skip_records':r'Number of data points to skip\s*=\s*(\d+)','bins':r'Number of gap-bins\s*=\s*(\d+)','minimum_per_window_bin':r'Minimum number of points per bin\s*=\s*(\d+)','kT_kcal_mol':r'# kT\s*=\s*([-+.\d]+)'}
    result={}
    for name,pattern in patterns.items():
        match=re.search(pattern,header)
        if not match:raise ValueError('Missing native QFEP setting: '+name)
        result[name]=float(match[1]) if name=='kT_kcal_mol' else int(match[1])
    for name,pattern in {'native_alpha_kcal_mol':r'# Alpha for state\s+2\s*=\s*([-+.\d]+)','coupling_kcal_mol':r'#\s+1\s+2\s+([-+.\d]+)'}.items():
        match=re.search(pattern,header)
        if not match:raise ValueError('Missing native two-state parameter: '+name)
        result[name]=float(match[1])
    return result


def write_report(source,out):
    text=source.read_text(errors='replace');rows=parse(text);summary=summarize(rows);out.mkdir(parents=True,exist_ok=True)
    manifest=source.parent/'preparation.json'
    if manifest.is_file():
        prepared=json.loads(manifest.read_text());summary['seed']=prepared['seed'];summary['shortened_workshop_protocol']=prepared.get('shortened_workshop_protocol',False)
        summary['model_input_sha256']={k:v for k,v in prepared['input_sha256'].items() if k.endswith(('.top','.pdb','.fep'))}
        normalized=[]
        for stage in prepared['steps']:
            path=source.parent/stage['input']
            if not path.is_file():break
            normalized.append(stage['input']+'\n'+re.sub(r'(?m)^random_seed\s+\d+','random_seed REPLICA_SEED',path.read_text()))
        if len(normalized)==len(prepared['steps']):summary['sampling_protocol_sha256']=hashlib.sha256('\n'.join(normalized).encode()).hexdigest()
    summary['analysis_settings']=analysis_settings(text)
    summary.update({'engine':'Native Qdyn6/Qfep6','case':'Des27.7-IN reconstructed shortened protocol','source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'coupling_kcal_mol':summary['analysis_settings']['coupling_kcal_mol'],'native_alpha_kcal_mol':summary['analysis_settings']['native_alpha_kcal_mol'],'paper_mean_kcal_mol':13.2,'paper_replica_sd_kcal_mol':.6,'paper_doi':'10.1038/s41586-025-09136-2','paper_location':'Supplementary Table3','estimate_method':'R/P minima selected by native c1/c2 state character; highest interior bin between them. Gaps are not interpolated. QFEP output precision is0.01kcal/mol.','rows':rows})
    b=summary['conditional_barrier_kcal_mol'];summary['difference_from_paper_kcal_mol']=round(b-13.2,2) if b is not None else None
    (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    with (out/'profile.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0])+['relative_free_energy_kcal_mol']);writer.writeheader()
        for r in rows:writer.writerow({**r,'relative_free_energy_kcal_mol':r['free_energy_kcal_mol']-summary['reference_shift_kcal_mol']})
    xs=[r['gap_kcal_mol'] for r in rows];ys=[r['free_energy_kcal_mol']-summary['reference_shift_kcal_mol'] for r in rows]
    xmin,xmax=min(xs),max(xs);ymin=min(0,min(ys))-3;ymax=max(13.8,max(ys))+3
    x=lambda v:90+760*(v-xmin)/(xmax-xmin or 1);y=lambda v:400-290*(v-ymin)/(ymax-ymin)
    svg='<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 920 520"><rect width="920" height="520" fill="white"/><g font-family="sans-serif" fill="#234"><text x="460" y="25" text-anchor="middle" font-size="20">Kemp: shortened native Q6/QFEP attempt</text><text x="90" y="55">Grey: paper13.2 ±0.6 kcal/mol (replica SD), not a paper curve</text><text x="90" y="80">Blue: one shortened native Q6 replica; not converged</text>'
    svg+=f'<rect x="90" y="{y(13.8)}" width="760" height="{y(12.6)-y(13.8)}" fill="#888" opacity=".2"/><path d="M90 {y(13.2)}H850" stroke="#777" stroke-dasharray="6 5"/><path d="M90 110V400H850" fill="none" stroke="#345"/>'
    for i in range(6):
        gx=xmin+(xmax-xmin)*i/5;gy=ymin+(ymax-ymin)*i/5
        svg+=f'<text x="{x(gx)}" y="425" text-anchor="middle">{gx:.1f}</text><text x="80" y="{y(gy)+4}" text-anchor="end">{gy:.1f}</text>'
    if xmin<0<xmax:svg+=f'<path d="M{x(0)} 110V400" stroke="#ccd"/><text x="{x(0)}" y="445" text-anchor="middle">0</text>'
    previous=None
    for r,gx,gy in zip(rows,xs,ys):
        if previous and r['bin']==previous[0]+1:svg+=f'<path d="M{previous[1]} {previous[2]}L{x(gx)} {y(gy)}" stroke="#1769aa" fill="none"/>'
        svg+=f'<circle cx="{x(gx)}" cy="{y(gy)}" r="3" fill="#1769aa"/>';previous=(r['bin'],x(gx),y(gy))
    svg+='<text x="460" y="475" text-anchor="middle">Native energy-gap coordinate (kcal/mol)</text><text transform="translate(20 260) rotate(-90)" text-anchor="middle">Free energy relative to R estimate (kcal/mol)</text></g></svg>'
    (out/'profile.svg').write_text(svg)
    (out/'profile.html').write_text('<!doctype html><meta charset="utf-8"><title>Native Q6 shortened run</title><style>body{font:17px sans-serif;max-width:1000px;margin:30px auto;padding:20px;color:#234}svg{width:100%}pre{white-space:pre-wrap}</style><h1>Shortened native Q6 hands-on</h1><p>One reconstructed replica:10.2ps production versus the paper’s10.2ns per replica after30ns equilibration,30replicas. No exact reproduction or convergence claim.</p>'+svg+f'<p>Conditional barrier: {b} kcal/mol. Unresolved internal bins: {summary["internal_missing_bins"]}.</p><p>'+html.escape(' '.join(summary['warnings']))+'</p><p><a href="https://doi.org/10.1038/s41586-025-09136-2">Listov et al., Nature2025, Supplementary Table3</a>. Longer simulations can improve equilibration and overlap; agreement also depends on the reconstructed protocol and Hamiltonian.</p>')
    print(json.dumps({k:v for k,v in summary.items() if k!='rows'},indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--qfep-output',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True);a=p.parse_args();write_report(a.qfep_output,a.output_dir)
