#!/usr/bin/env python3
"""Between-replica sample SD and SEM; no convergence inference from a small SEM."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics


def statistics_for(replicas):
    if len(replicas)<2:raise ValueError('At least two completed replicas are required for sample SD/SEM.')
    seeds=[r.get('seed') for r in replicas]
    if None in seeds or len(set(seeds))!=len(seeds):raise ValueError('Distinct recorded replica seeds are required.')
    for key in ['engine','case','coupling_kcal_mol','native_alpha_kcal_mol','estimate_method','shortened_workshop_protocol','analysis_settings','model_input_sha256','sampling_protocol_sha256']:
        if any(r.get(key)!=replicas[0].get(key) for r in replicas):raise ValueError(f'Incompatible replica setting: {key}')
    values=[r['conditional_barrier_kcal_mol'] for r in replicas]
    if any(v is None or not math.isfinite(v) for v in values):raise ValueError('A barrier is unresolved; report this replica rather than dropping it to obtain a SEM.')
    n=len(values);mean=statistics.mean(values);sd=statistics.stdev(values);sem=sd/math.sqrt(n)
    return {'engine':replicas[0].get('engine'),'case':replicas[0].get('case'),'analysis_settings':replicas[0].get('analysis_settings'),'sampling_protocol_sha256':replicas[0].get('sampling_protocol_sha256'),'replica_seeds':seeds,'barriers_kcal_mol':values,'n':n,'mean_barrier_kcal_mol':mean,'sample_sd_kcal_mol':sd,'sem_kcal_mol':sem,'formula':'sample SD uses n−1; SEM = sample SD / sqrt(n)','paper_mean_kcal_mol':13.2,'paper_replica_sd_kcal_mol':.6,'paper_n':30,'derived_paper_sem_kcal_mol':.6/math.sqrt(30),'mean_difference_from_paper_kcal_mol':mean-13.2,'convergence_established':False,'full_paper_reproduction':False,'interpretation':'SEM measures estimated precision of this shortened-protocol mean, not accuracy versus the paper. n counts complete independently seeded calculations, not lambda windows or saved frames. With only two replicas it is highly uncertain; shared starting-state/model bias is not captured. Zero spread of rounded barriers would not imply zero physical uncertainty. Published ±0.6 is SD, not SEM. A ±SEM error bar is not a 95% confidence interval.','shortened_workshop_protocol':replicas[0].get('shortened_workshop_protocol')}


def report(paths,out):
    replicas=[json.loads(p.read_text()) for p in paths];d=statistics_for(replicas);d['source_summaries']=[{'name':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in paths];out.mkdir(parents=True,exist_ok=True)
    (out/'replica_statistics.json').write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')
    with (out/'replica_barriers.csv').open('w',newline='') as handle:
        writer=csv.writer(handle);writer.writerow(['seed','conditional_barrier_kcal_mol'])
        writer.writerows(zip(d['replica_seeds'],d['barriers_kcal_mol']))
    values=d['barriers_kcal_mol'];mean=d['mean_barrier_kcal_mol'];sem=d['sem_kcal_mol'];low=min(min(values),mean-sem,12.6)-1;high=max(max(values),mean+sem,13.8)+1
    y=lambda v:360-250*(v-low)/(high-low);xs=[160+i*400/max(len(values)-1,1) for i in range(len(values))]
    svg='<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 470"><rect width="900" height="470" fill="white"/><g font-family="sans-serif" fill="#234"><text x="450" y="30" text-anchor="middle" font-size="21">Kemp Des27.7-IN: shortened Q6 replicas and SEM</text><text x="85" y="65">Grey: paper Q6 13.2 ±0.6 kcal/mol (replica SD). Blue: our shortened replicas.</text><text x="85" y="90">Blue diamond and error bar: our mean ± SEM (different uncertainty measure).</text>'
    svg+=f'<rect x="85" y="{y(13.8)}" width="710" height="{y(12.6)-y(13.8)}" fill="#888" opacity=".2"/><path d="M85 {y(13.2)}H795" stroke="#777" stroke-dasharray="5 5"/><path d="M85 110V360H795" fill="none" stroke="#345"/>'
    for i in range(6):
        v=low+(high-low)*i/5;svg+=f'<text x="75" y="{y(v)+4}" text-anchor="end">{v:.2f}</text>'
    for x,v,seed in zip(xs,values,d['replica_seeds']):svg+=f'<circle cx="{x}" cy="{y(v)}" r="6" fill="#1769aa"/><text x="{x}" y="385" text-anchor="middle">Seed {seed}</text><text x="{x}" y="{y(v)-12}" text-anchor="middle">{v:.2f}</text>'
    svg+=f'<path d="M720 {y(mean-sem)}V{y(mean+sem)}M708 {y(mean-sem)}H732M708 {y(mean+sem)}H732" stroke="#1769aa" stroke-width="2"/><path d="M720 {y(mean)-7}l7 7 -7 7 -7 -7Z" fill="#1769aa"/><text x="720" y="385" text-anchor="middle">Mean ± SEM</text><text x="450" y="420" text-anchor="middle">Mean={mean:.2f}; sample SD={d["sample_sd_kcal_mol"]:.3f}; SEM={sem:.3f} kcal/mol; n={len(values)}</text><text transform="translate(22 245) rotate(-90)" text-anchor="middle">Conditional barrier (kcal/mol)</text></g></svg>'
    (out/'replicas.svg').write_text(svg)
    (out/'replicas.html').write_text('<!doctype html><meta charset="utf-8"><title>Q6 replica sampling</title><style>body{max-width:1000px;margin:30px auto;padding:20px;font:17px sans-serif;color:#234}svg{width:100%}</style><h1>Why run independent replicas?</h1>'+svg+'<p>'+d['interpretation']+'</p><p>Both runs use the same shortened reconstruction, with independently seeded initial velocities. Neither replaces the published30replicas or long equilibration/production. A small SEM can coexist with a biased mean.</p><p><a href="https://doi.org/10.1038/s41586-025-09136-2">Paper: Listov et al., Nature2025, Supplementary Table3</a></p>')
    print(json.dumps(d,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--summary',type=Path,action='append',required=True);p.add_argument('--output-dir',type=Path,required=True);a=p.parse_args();report(a.summary,a.output_dir)
