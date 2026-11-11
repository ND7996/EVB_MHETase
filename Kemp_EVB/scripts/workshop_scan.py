"""Workshop-only parameter sensitivity and target matching on saved energies."""
import csv
import hashlib
import json
import math
from pathlib import Path
import webbrowser
from source_profile import read_qfep,reconstruct_source
from kemp_profile import write_outputs


def scan(raw,couplings,offsets,target=13.2,bins=18,min_points=20,skip=0,refine=True):
    if not math.isfinite(target) or target<=0:raise ValueError('Positive finite workshop target required.')
    hs=sorted(set(couplings));alphas=sorted(set(offsets))
    if not hs or not alphas or any(not math.isfinite(h) or h<=0 for h in hs) or any(not math.isfinite(a) for a in alphas):raise ValueError('Use finite positive couplings and finite offsets.')
    if len(hs)*len(alphas)>2500:raise ValueError('Limit a workshop grid to2500 combinations.')
    archived=read_qfep();cache={}
    def evaluate(h,a,kind='grid'):
        key=(float(h),float(a))
        if key not in cache:
            trial={**archived,'coupling_kcal_mol':float(h),'native_alpha_kcal_mol':float(a)}
            analysis,summary=reconstruct_source(raw,bins,min_points,skip,trial)
            is_archived=abs(h-archived['coupling_kcal_mol'])<1e-10 and abs(a-archived['native_alpha_kcal_mol'])<1e-10
            summary['native_qfep']=archived
            summary.update({'workshop_only':True,'candidate_is_archived':is_archived,
                'parameter_origin':'archived comparison' if is_archived else 'workshop candidate, not archived parameters',
                'plot_title':'Kemp EVB — WORKSHOP PARAMETER TRIAL; NOT A PREDICTION',
                'reference':'reactant' if analysis['thermochemistry']['reactant'] else 'minimum'})
            summary['warnings'][0]='Workshop sensitivity/target-matching exercise; candidate parameters are not independent physical calibration.'
            barrier=summary['conditional_barrier_estimate_kcal_mol'];dg=summary['conditional_reaction_free_energy_kcal_mol']
            curve=analysis['profile']['state_free_energies_kcal_mol']['evb_ground']
            reactant=analysis['thermochemistry']['reactant'];zero=reactant['free_energy_kcal_mol'] if reactant else min((v for v in curve if v is not None),default=0.)
            record={'id':f'candidate_{len(cache)}','kind':kind,'coupling_kcal_mol':float(h),'native_alpha_kcal_mol':float(a),
                'total_product_offset_kcal_mol':summary['total_product_offset_kcal_mol'],'barrier_kcal_mol':barrier,'reaction_dg_kcal_mol':dg,
                'target_error_kcal_mol':None if barrier is None else abs(barrier-target),'internal_missing_bins':summary['internal_missing_bins'],
                'candidate_is_archived':is_archived,'reference':summary['reference'],'x':[float(x)+summary['total_product_offset_kcal_mol'] for x in analysis['profile']['gap_centers_kcal_mol']],
                'y':[None if v is None else float(v-zero) for v in curve]}
            cache[key]=(record,analysis,summary)
        return cache[key]
    baseline=evaluate(archived['coupling_kcal_mol'],archived['native_alpha_kcal_mol'],'archived')[0]
    grid=[]
    for a in alphas:
        for h in hs:grid.append(evaluate(h,a)[0])
    matches=[]
    if refine:
        for a in alphas:
            found=[]
            for left,right in zip(hs,hs[1:]):
                l=evaluate(left,a)[0];r=evaluate(right,a)[0]
                if l['barrier_kcal_mol'] is None or r['barrier_kcal_mol'] is None:continue
                fl=l['barrier_kcal_mol']-target;fr=r['barrier_kcal_mol']-target
                if fl*fr>0:continue
                lo,hi=left,right
                for _ in range(45):
                    mid=(lo+hi)/2;row=evaluate(mid,a,'refinement')[0];value=row['barrier_kcal_mol']
                    if value is None:break
                    fm=value-target
                    if abs(fm)<1e-5:
                        if not any(abs(mid-h)<1e-5 for h in found):
                            row['kind']='target-matched';matches.append(row);found.append(mid)
                        break
                    if fl*fm<=0:hi=mid
                    else:lo=mid;fl=fm
    valid=[row for row in grid if row['barrier_kcal_mol'] is not None]
    if not valid:raise ValueError('No grid candidate has a resolved barrier. Retain gaps; no peak will be inserted. Inspect bin counts/sampling.')
    if matches:
        best=min(matches,key=lambda row:(abs(row['native_alpha_kcal_mol']-archived['native_alpha_kcal_mol']),abs(row['coupling_kcal_mol']-archived['coupling_kcal_mol']),row['target_error_kcal_mol']))
    else:best=min(valid,key=lambda row:row['target_error_kcal_mol'])
    record,analysis,summary=evaluate(best['coupling_kcal_mol'],best['native_alpha_kcal_mol'])
    summary.update({'workshop_target_kcal_mol':target,'target_matching_error_kcal_mol':best['target_error_kcal_mol'],
        'selection_policy':'Among target matches, prefer the scanned offset closest to the archived offset, then coupling closest to the archived coupling; otherwise choose closest grid barrier.',
        'fit_type':'coupling target-match at a fixed scanned offset' if best['kind']=='target-matched' else 'closest workshop grid candidate'})
    if best['kind']=='target-matched':
        summary['target_barrier_kcal_mol']=target
        summary['plot_title']='Kemp EVB — WORKSHOP TARGET MATCH; NOT A PREDICTION'
    displayed=grid+matches
    if baseline not in displayed:displayed.append(baseline)
    return {'workshop_only':True,'calibrated':False,'convergence_established':False,'physical_barrier_available':False,
        'target_barrier_kcal_mol':target,'bins':bins,'minimum_per_window_bin':min_points,'extra_skip_samples':skip,
        'archived_parameters':archived,'baseline':baseline,'grid_candidates':grid,'target_matches':matches,'displayed_candidates':displayed,
        'best':best,'numerical_evaluations':len(cache),'grid_couplings':hs,'grid_native_offsets':alphas,
        'warnings':['One barrier does not uniquely determine coupling and offset.','Target matches are workshop demonstrations, not independently predicted enzyme barriers.',
            'No new sampling, interpolation, synthetic peak or vertical energy rescaling is used.','Same short correlated trajectory and changed-model validation limits apply.']},analysis,summary


def write_scan(result,analysis,summary,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    (out/'scan.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    fields=['kind','coupling_kcal_mol','native_alpha_kcal_mol','total_product_offset_kcal_mol','barrier_kcal_mol','reaction_dg_kcal_mol','target_error_kcal_mol','candidate_is_archived']
    with (out/'combinations.csv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=fields,extrasaction='ignore');writer.writeheader()
        writer.writerows(sorted(result['displayed_candidates'],key=lambda r:float('inf') if r['target_error_kcal_mol'] is None else r['target_error_kcal_mol']))
    write_outputs(analysis,summary,out/'selected_example')
    payload=json.dumps(result,allow_nan=False).replace('<','\\u003c')
    page='''<!doctype html><meta charset="utf-8"><title>Kemp workshop parameter scan</title>
<style>body{font:16px sans-serif;max-width:1200px;margin:24px auto;padding:0 16px;color:#234}svg{width:100%;border:1px solid #ccd;background:white}select{max-width:100%;font-size:16px;padding:6px}table{border-collapse:collapse;width:100%;font-size:14px}td,th{border:1px solid #ccd;padding:6px;text-align:right}tr{cursor:pointer}tr:hover{background:#eef5ff}.warning{background:#fff0d6;padding:12px}#stats{padding:12px;background:#eef5ff}</style>
<h1>Kemp workshop: coupling/offset combinations</h1>
<p class="warning"><b>WORKSHOP SENSITIVITY / TARGET MATCHING — NOT A PREDICTION.</b> Curves reuse the saved energies. Matching one barrier does not identify both parameters or establish convergence. Reaction free energies are shown too.</p>
<label>Candidate: <select id="choice"></select></label> <label><input id="archive" type="checkbox" checked>Overlay archived-parameter baseline</label>
<p id="stats"></p><svg id="plot" viewBox="0 0 1100 560" role="img" aria-label="Workshop profile comparison"></svg>
<p>Blue: selected example. Grey: archived-parameter baseline. Red dashed: chosen forward-barrier target. Each curve uses its reactant minimum as zero where resolved; otherwise its global minimum is used and no barrier is assigned. The common raw-gap axis is not shifted to force the transition state to zero. Missing bins remain gaps.</p>
<h2>Grid and target-matched examples</h2><p>Click a row to select its curve. Every offset/coupling/energy below is in kcal/mol.</p><table><thead><tr><th>Type</th><th>H12</th><th>Native α</th><th>Total P offset</th><th>Forward barrier</th><th>Reaction ΔG</th><th>Target error</th></tr></thead><tbody id="rows"></tbody></table>
<script id="data" type="application/json">PAYLOAD</script><script>
const d=JSON.parse(document.getElementById('data').textContent), candidates=d.displayed_candidates;
const $=id=>document.getElementById(id),num=(v,n=4)=>v===null?'unresolved':Number(v).toFixed(n);
const sorted=[...candidates].sort((a,b)=>(a.target_error_kcal_mol??Infinity)-(b.target_error_kcal_mol??Infinity));
for(const r of sorted){const o=document.createElement('option');o.value=r.id;o.textContent=`${r.kind}: H12=${num(r.coupling_kcal_mol)}, α=${num(r.native_alpha_kcal_mol)}, barrier=${num(r.barrier_kcal_mol)}`;$('choice').appendChild(o);
const tr=document.createElement('tr');for(const v of [r.kind,...['coupling_kcal_mol','native_alpha_kcal_mol','total_product_offset_kcal_mol','barrier_kcal_mol','reaction_dg_kcal_mol','target_error_kcal_mol'].map(k=>num(r[k]))]){const td=document.createElement('td');td.textContent=v;tr.appendChild(td)}tr.onclick=()=>{$('choice').value=r.id;draw()};$('rows').appendChild(tr)}
$('choice').value=d.best.id;
function draw(){const selected=candidates.find(r=>r.id===$('choice').value),curves=$('archive').checked?[d.baseline,selected]:[selected];
$('stats').textContent=`Selected ${selected.kind}: H12=${num(selected.coupling_kcal_mol)}, native α=${num(selected.native_alpha_kcal_mol)}, total P offset=${num(selected.total_product_offset_kcal_mol)}; forward barrier=${num(selected.barrier_kcal_mol)}, reaction ΔG=${num(selected.reaction_dg_kcal_mol)}. Target=${num(d.target_barrier_kcal_mol)}; reference=${selected.reference}. No calibration claim.`;
const xs=curves.flatMap(r=>r.x),ys=curves.flatMap(r=>r.y.filter(v=>v!==null));ys.push(0,d.target_barrier_kcal_mol);let xmin=Math.min(...xs),xmax=Math.max(...xs),ymin=Math.min(...ys),ymax=Math.max(...ys),span=Math.max(ymax-ymin,1);ymin-=span*.05;ymax+=span*.12;
const x=v=>90+950*(v-xmin)/(xmax-xmin),y=v=>465-370*(v-ymin)/(ymax-ymin);let s='<rect width="1100" height="560" fill="white"/><g font-family="sans-serif" fill="#234"><text x="550" y="30" text-anchor="middle" font-size="21">WORKSHOP COMPARISON — TARGET MATCHES ARE NOT PREDICTIONS</text><path d="M90 80V465H1040" fill="none" stroke="#345"/>';
for(let i=0;i<6;i++){const xv=xmin+(xmax-xmin)*i/5,yv=ymin+(ymax-ymin)*i/5;s+=`<text x="${x(xv)}" y="490" text-anchor="middle">${num(xv,1)}</text><text x="80" y="${y(yv)+5}" text-anchor="end">${num(yv,1)}</text>`}
s+=`<path d="M90 ${y(d.target_barrier_kcal_mol)}H1040" stroke="#b44" stroke-dasharray="5 5"/><text x="550" y="${y(d.target_barrier_kcal_mol)-8}" fill="#a33">Chosen target=${num(d.target_barrier_kcal_mol)} kcal/mol</text>`;
curves.forEach((r,j)=>{const color=j===curves.length-1?'#1769aa':'#999';let points=[];const flush=()=>{if(points.length)s+=`<polyline points="${points.join(' ')}" fill="none" stroke="${color}" stroke-width="2"/>`;points=[]};r.x.forEach((v,i)=>{if(r.y[i]===null){flush();return}points.push(`${x(v)},${y(r.y[i])}`);s+=`<circle cx="${x(v)}" cy="${y(r.y[i])}" r="3" fill="${color}"/>`});flush()});
s+='<text x="550" y="535" text-anchor="middle">Common raw energy-gap coordinate (kcal/mol)</text><text transform="translate(23 280) rotate(-90)" text-anchor="middle">Free energy relative to reactant (kcal/mol)</text></g>';$('plot').innerHTML=s}
$('choice').onchange=draw;$('archive').onchange=draw;draw();
</script>'''.replace('PAYLOAD',payload)
    (out/'scan.html').write_text(page)


def run(args,out,seed):
    path=Path(out)/f'replica_{seed}_raw.json';raw=json.loads(path.read_text())
    target=13.2 if args.target_barrier is None else args.target_barrier
    result,analysis,summary=scan(raw,args.couplings,args.offsets,target,args.bins,args.min_points,args.skip_samples,not args.no_refine)
    result['raw_sha256']=hashlib.sha256(path.read_bytes()).hexdigest();summary['raw_sha256']=result['raw_sha256']
    folder=Path(out)/f'workshop_scan_target{target:g}_bins{args.bins}_min{args.min_points}'
    write_scan(result,analysis,summary,folder)
    print(f'Workshop scan: {folder/"scan.html"}')
    print(f'{len(result["grid_candidates"])} grid combinations; {len(result["target_matches"])} target-matched examples. No new dynamics.')
    b=result['best'];print(f'Selected workshop example: H12={b["coupling_kcal_mol"]:.6f}; alpha={b["native_alpha_kcal_mol"]:.6f}; barrier={b["barrier_kcal_mol"]:.6f}; reaction DG={b["reaction_dg_kcal_mol"]:.6f} kcal/mol. Target-matched, not independently predicted.')
    if args.open:webbrowser.open((folder/'scan.html').resolve().as_uri())
