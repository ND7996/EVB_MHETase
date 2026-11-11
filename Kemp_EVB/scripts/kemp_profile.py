"""Offline, parameter-conditional Kemp profile reconstruction (no new dynamics)."""
import csv
import html
import json
import math
from pathlib import Path
import webbrowser
from evbopenmm.models import FEPSampleRecord,FEPWindowRecord
from evbopenmm.analysis.mapping_fep import analyze_mapping_fep_umbrella_records
from evbopenmm.analysis.profile import analyze_evb_profile_records


def reconstruct(raw,coupling,extra_offset,bins,min_points):
    if raw.get('schema')!='kemp_full_mapping_records_v1':raise ValueError('Expected full-enzyme mapping records, not diagnostics or the obsolete trial schema.')
    if not math.isfinite(coupling) or coupling<=0 or not math.isfinite(extra_offset):raise ValueError('Coupling must be finite and positive; offset must be finite.')
    if bins<2 or min_points<1:raise ValueError('Use at least two bins and one point per bin.')
    correction=float(raw['metadata']['morse_P_minus_R_correction_kcal_mol'])
    windows=[]
    for window in raw['windows']:
        lam=float(window['lambda_R']);samples=[]
        for row in window['samples']:
            r,p=float(row['E_R_kj_mol']),float(row['E_P_kj_mol'])
            if not all(math.isfinite(v) for v in (r,p)):raise ValueError('Nonfinite raw energy.')
            samples.append(FEPSampleRecord(int(row['step']),lam*r+(1-lam)*p,r-p,(r,p)))
        if not samples:raise ValueError('Each selected mapping window needs samples; complete or resume sampling first.')
        windows.append(FEPWindowRecord(int(window['index']),(lam,1-lam),tuple(samples)))
    temperature=float(raw['config']['temperature_kelvin'])
    base=analyze_mapping_fep_umbrella_records(windows,state_names=('R','P'),kT_kj_mol=.00831446261815324*temperature,
        skip_samples=0,n_gap_bins=bins,min_points_per_bin=min_points,input_energy_unit='kJ/mol')
    analysis=analyze_evb_profile_records(windows,state_names=('R','P'),base_analysis=base,
        diabatic_offsets_kcal_mol=(0.,correction+extra_offset),coupling_matrix_kcal_mol=((0.,coupling),(coupling,0.)),
        skip_samples=0,n_gap_bins=bins,min_points_per_bin=min_points,input_energy_unit='kJ/mol')
    profile=analysis['profile'];ground=profile['state_free_energies_kcal_mol']['evb_ground']
    valid=[i for i,v in enumerate(ground) if v is not None and math.isfinite(v)]
    missing=[i for i in range(min(valid),max(valid)+1) if i not in valid] if valid else []
    summary={'calibrated':False,'convergence_established':False,'physical_barrier_available':False,
        'coupling_kcal_mol':coupling,'extra_product_offset_kcal_mol':extra_offset,'morse_convention_correction_kcal_mol':correction,
        'total_product_offset_kcal_mol':correction+extra_offset,'resolved_bins':len(valid),'internal_missing_bins':missing,
        'conditional_barrier_estimate_kcal_mol':analysis['dg_dagger_kcal_mol'],
        'conditional_reaction_free_energy_kcal_mol':analysis['dg0_kcal_mol'],
        'profile_shape':analysis['profile_shape'],'coverage':analysis['gap_coverage'],
        'sampling_complete':raw['cursor']['phase']=='complete',
        'warnings':list(analysis['thermochemistry']['warnings'])+['Uncalibrated trial parameters; not the paper barrier or a validated physical prediction.','A single short trajectory does not establish convergence or independent-sample uncertainty.']}
    if missing:summary['warnings'].append('Internal unresolved bins: do not interpret a barrier across the disconnected profile.')
    return analysis,summary


def write_outputs(analysis,summary,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    x=list(analysis['profile']['gap_centers_kcal_mol']);y=list(analysis['profile']['state_free_energies_kcal_mol']['evb_ground'])
    finite=[v for v in y if v is not None and math.isfinite(v)];zero=min(finite) if finite else 0.
    y=[None if v is None or not math.isfinite(v) else v-zero for v in y]
    with (out/'profile.csv').open('w',newline='') as handle:
        writer=csv.writer(handle);writer.writerow(['raw_energy_gap_kcal_mol','trial_free_energy_above_minimum_kcal_mol','bin_count'])
        writer.writerows(zip(x,y,analysis['profile']['bin_counts']))
    (out/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    xmin,xmax=min(x),max(x);ymax=max([v for v in y if v is not None]+[1.])*1.08
    def px(v):return 90+760*(v-xmin)/max(xmax-xmin,1e-12)
    def py(v):return 420-320*v/ymax
    elements=['<svg xmlns="http://www.w3.org/2000/svg" width="920" height="540" viewBox="0 0 920 540">',
        '<rect width="920" height="540" fill="white"/><g font-family="sans-serif" fill="#223">',
        '<text x="460" y="30" text-anchor="middle" font-size="20">Kemp EVB — UNCALIBRATED TRIAL PROFILE</text>',
        '<path d="M90 85V420H850" fill="none" stroke="#333"/>']
    for i in range(6):
        xv=xmin+(xmax-xmin)*i/5;yv=ymax*i/5
        elements.extend([f'<text x="{px(xv):.2f}" y="445" text-anchor="middle">{xv:.1f}</text>',f'<text x="80" y="{py(yv)+5:.2f}" text-anchor="end">{yv:.1f}</text>'])
    segment=[]
    for xv,yv in zip(x,y):
        if yv is None:
            if segment:elements.append('<polyline points="'+' '.join(segment)+'" fill="none" stroke="#1769aa" stroke-width="2"/>');segment=[]
        else:
            segment.append(f'{px(xv):.2f},{py(yv):.2f}')
            elements.append(f'<circle cx="{px(xv):.2f}" cy="{py(yv):.2f}" r="3" fill="#1769aa"/>')
    if segment:elements.append('<polyline points="'+' '.join(segment)+'" fill="none" stroke="#1769aa" stroke-width="2"/>')
    elements.extend(['<text x="460" y="480" text-anchor="middle">Raw energy-gap coordinate (kcal/mol)</text>',
        '<text transform="translate(22 250) rotate(-90)" text-anchor="middle">Trial free energy above minimum (kcal/mol)</text>',
        f'<text x="460" y="510" text-anchor="middle">H12={summary["coupling_kcal_mol"]:g}; extra offset={summary["extra_product_offset_kcal_mol"]:g} kcal/mol. Gaps are not interpolated.</text>',
        '</g></svg>'])
    svg=''.join(elements);(out/'profile.svg').write_text(svg)
    page='<html><meta charset="utf-8"><title>Uncalibrated Kemp profile</title><body>'+svg+'<h2>Trial parameters, not a physical barrier</h2><pre>'+html.escape(json.dumps(summary,indent=2))+'</pre></body></html>'
    (out/'profile.html').write_text(page)


def run(args,out,seed):
    if args.coupling is None:raise ValueError('Specify --coupling in kcal/mol; no calibrated Kemp coupling is assumed. For illustration only, use --coupling 10 --offset 0.')
    raw=json.loads((Path(out)/f'replica_{seed}_raw.json').read_text())
    analysis,summary=reconstruct(raw,args.coupling,args.offset,args.bins,args.min_points)
    target=Path(out)/f'profile_H{args.coupling:g}_offset{args.offset:g}_bins{args.bins}_min{args.min_points}'
    write_outputs(analysis,summary,target)
    print(f'Uncalibrated trial profile: {target / "profile.html"}')
    print(f'Parameter-conditional barrier estimate: {summary["conditional_barrier_estimate_kcal_mol"]} kcal/mol; not a validated physical barrier.')
    if summary['internal_missing_bins']:print('Warning: unresolved internal bins; barrier interpretation is unreliable.')
    if args.open:webbrowser.open((target/'profile.html').resolve().as_uri())
