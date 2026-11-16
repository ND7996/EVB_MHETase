"""Assemble portable offline viewers/data and an integrity manifest; no simulations."""
import html
import hashlib
import json
from pathlib import Path
import shutil

TOOLS=Path(__file__).resolve().parent
REPO=TOOLS.parents[1]
ROOT=REPO/'workshop/kemp_evb'
DATA=REPO/'Kemp_EVB/demo_results'


def package():
    viewers=ROOT/'viewers';viewers.mkdir(exist_ok=True)
    for source,destination in ((DATA/'evb_teaching/teaching_evb.html','evb_core.html'),
        (DATA/'source_parameter_comparison/profile.html','source_profile.html'),
        (DATA/'workshop_parameter_scan/scan.html','parameter_scan.html')):
        target=viewers/destination
        if destination=='source_profile.html' and target.is_file() and 'paper-reference-explanation' in target.read_text():continue
        shutil.copy2(source,target)
    inputs=ROOT/'data';inputs.mkdir(exist_ok=True)
    shutil.copy2(REPO/'Kemp_EVB/inputs/q6/Des27_7_IN/Des27_7_IN.fep',inputs/'des27_reaction.fep')
    shutil.copy2(REPO/'Kemp_EVB/inputs/protocol_reference/qfep.inp',inputs/'qfep_reference.inp')
    path=inputs/'short_run/replica_101_raw.json';raw=json.loads(path.read_text())
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    assert digest==json.loads((DATA/'source_parameter_comparison/summary.json').read_text())['raw_sha256'],'Bundled energies differ from the recorded source comparison.'
    assert len(raw['windows'])==21 and sum(len(w['samples']) for w in raw['windows'])==1050
    provenance={'origin':'User-supplied completed short OpenMM/EVBOpenMM adaptation; not native Q6 energy outputs or paper results.',
        'raw_sha256':digest,'case':raw['metadata']['case'],'particles':raw['metadata']['particles'],'windows':len(raw['windows']),
        'samples_per_window':[len(w['samples']) for w in raw['windows']],'recorded_openmm_version':raw['metadata']['openmm_version'],
        'calibrated':False,'convergence_established':False,'workshop_recomputation':'Saved-energy post-processing; no enzyme MD rerun required.',
        'source_profile_barrier_kcal_mol':9.572629012215984,'target_matched_examples_are_predictions':False}
    (inputs/'PROVENANCE.json').write_text(json.dumps(provenance,indent=2)+'\n')
    index=(TOOLS/'index_template.html').read_text()
    if not (ROOT/'index.html').exists():(ROOT/'index.html').write_text(index)
    slides=json.loads((TOOLS/'slides_content.json').read_text())
    sections=[]
    for i,slide in enumerate(slides,1):
        picture=('<img src="assets/'+html.escape(slide['image'])+'" alt="Teaching illustration">') if slide.get('image') else ''
        sections.append('<section><h1>'+html.escape(slide['title'])+'</h1><ul>'+''.join('<li>'+html.escape(b)+'</li>' for b in slide['bullets'])+'</ul>'+picture+'<footer>'+str(i)+' / '+str(len(slides))+' · '+html.escape(slide['section'])+'</footer></section>')
    if not (ROOT/'presentation.html').exists():(ROOT/'presentation.html').write_text('<!doctype html><meta charset="utf-8"><title>Kemp EVB presentation</title><style>body{margin:0;background:#f5f8fc;color:#14354e;font:24px sans-serif}section{display:none;padding:4vh 6vw;height:84vh;overflow:auto}section.active{display:block}h1{font-size:36px}li{margin:20px 0;line-height:1.35}img{max-height:38vh;max-width:90%}footer{font-size:14px;margin-top:20px}nav{position:fixed;bottom:0;background:#fff;width:100%;padding:12px}button{font-size:18px;margin-right:14px}</style>'+''.join(sections)+'<nav><button onclick="go(-1)">Previous</button><button onclick="go(1)">Next</button><span>Arrow keys navigate · F11 for full screen</span></nav><script>let n=0;const slides=[...document.querySelectorAll("section")];function go(d){n=Math.max(0,Math.min(slides.length-1,n+d));slides.forEach((s,i)=>s.classList.toggle("active",i===n));}document.addEventListener("keydown",e=>{if(e.key==="ArrowRight")go(1);if(e.key==="ArrowLeft")go(-1);});go(0);</script>')
    files={str(path.relative_to(ROOT)):hashlib.sha256(path.read_bytes()).hexdigest() for path in sorted(ROOT.rglob('*'))
        if path.is_file() and path.name!='workshop_manifest.json' and path.suffix not in ('.pyc','.pyo')
        and not any(part in ('outputs','__pycache__') for part in path.relative_to(ROOT).parts)}
    existing=json.loads((ROOT/'workshop_manifest.json').read_text()) if (ROOT/'workshop_manifest.json').is_file() else {}
    manifest={'scope':'Ready-to-teach browser and optional computation pack; not a physically validated Q6 reproduction.',
        'talk_minutes':30,'practical_minutes':30,'talk_slides':[1,13],'practical_slides':[14,15],
        'browser_only_needs':'Local HTML-capable browser. Python launcher optional. No OpenMM/plotting packages required.',
        'compute_needs':'Full repository, Python3.12, NumPy, OpenMM8.6.1 and tested EVBOpenMM API; see SETUP.md.',
        'files':files}
    manifest.update({k:v for k,v in existing.items() if k!='files'})
    manifest['files']=files
    (ROOT/'workshop_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Packaged offline viewers, supplied-energy sample and',len(files),'verified files.')

if __name__=='__main__':package()
