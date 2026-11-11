"""Assemble portable offline viewers/data and an integrity manifest; no simulations."""
import html
import hashlib
import json
from pathlib import Path
import shutil

ROOT=Path(__file__).resolve().parents[1]
REPO=ROOT.parents[1]
DATA=REPO/'Kemp_EVB/demo_results'


def package():
    viewers=ROOT/'viewers';viewers.mkdir(exist_ok=True)
    for source,destination in ((DATA/'evb_teaching/teaching_evb.html','evb_core.html'),
        (DATA/'source_parameter_comparison/profile.html','source_profile.html'),
        (DATA/'workshop_parameter_scan/scan.html','parameter_scan.html')):
        shutil.copy2(source,viewers/destination)
    inputs=ROOT/'data';inputs.mkdir(exist_ok=True)
    shutil.copy2(REPO/'Kemp_EVB/inputs/q6/Des27_7_IN/Des27_7_IN.fep',inputs/'des27_reaction.fep')
    shutil.copy2(REPO/'Kemp_EVB/inputs/protocol_reference/qfep.inp',inputs/'qfep_reference.inp')
    shutil.copy2(DATA/'source_parameter_comparison/profile.csv',inputs/'source_profile.csv')
    shutil.copy2(DATA/'workshop_parameter_scan/combinations.csv',inputs/'workshop_combinations.csv')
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
    index='''<!doctype html><meta charset="utf-8"><title>Kemp EVB workshop</title>
<style>body{font:18px sans-serif;max-width:1050px;margin:35px auto;padding:0 20px;color:#234;line-height:1.5}h1,h2{color:#173c59}.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(280px,1fr));gap:16px}.card{border:1px solid #ccd;border-radius:8px;padding:18px}a{color:#1769aa}.note{background:#fff2d8;padding:16px}img{max-width:100%}code{background:#eef4fa;padding:2px 6px}</style>
<h1>EVB with Kemp elimination</h1><p><b>30-minute talk +30-minute practical.</b> Learn the reaction model, compare Q6 and OpenMM, then explore coupling/offset combinations on saved energies.</p>
<p><a href="presentation.html" target="_blank" rel="noopener">Open presentation in a new window</a> · <a href="Kemp_EVB_workshop.pdf" target="_blank" rel="noopener">Talk PDF</a> · <a href="PARTICIPANT_HANDOUT.pdf">Participant handout PDF</a></p>
<img src="assets/kemp_states.png" alt="Kemp reactant and product state bookkeeping: proton abstraction by Asp162, N-O ring opening and conserved reactive-region charge">
<div class="cards">
<div class="card"><h2>1. EVB fundamentals</h2><p>Explore two diabatic states, coupling, offset and mixing using a five-atom potential model. It is a geometric teaching scan, not an enzyme free-energy barrier.</p><a href="viewers/evb_core.html">Open the interactive core</a></div>
<div class="card"><h2>2. Source-parameter comparison</h2><p>Inspect the short full-enzyme OpenMM dataset with archived QFEP parameters. Its coarse comparison is about9.57 kcal/mol; it does not reproduce the paper's13.2.</p><a href="viewers/source_profile.html">Open the saved profile</a></div>
<div class="card"><h2>3. Parameter combinations</h2><p>Compare25 pairs and five examples matching a chosen13.2 target. The grey curve is the archived baseline on the same energies; blue is the selected example.</p><a href="viewers/parameter_scan.html">Open the workshop scan</a></div>
<div class="card"><h2>4. Maximum and zero</h2><p>The diamond marks a binned maximum, not a validated molecular TS. The scan's centring checkbox changes only the displayed origin, equally for both curves.</p><a href="assets/workshop_axis_explanation.png">View the coordinate explanation</a></div>
</div>
<p><a href="PAPER_AND_METHOD.md">Paper, supporting information, Zenodo data and EVB method</a> · <a href="COMPARISON.md">Q6 versus OpenMM comparison</a></p>
<h2>30-minute practical</h2><ol><li>0–5: inspect the reaction and mapped states in <a href="data/des27_reaction.fep">the FEP input</a>.</li><li>5–10: explore the core sliders.</li><li>10–15: inspect the archived <a href="data/qfep_reference.inp">QFEP input</a> and source-based profile.</li><li>15–25: find two parameter pairs matching one barrier; compare their reaction free energies.</li><li>25–30: toggle the common display shift and explain why a maximum need not be at gap zero.</li></ol>
<p class="note"><b>Result labels matter.</b> The paper used Q6; this adaptation uses OpenMM through EVBOpenMM with a changed boundary/electrostatics model. The sample is short and unvalidated. Target-matched curves are workshop examples, not independent predictions. No long simulation or internet connection is required for these saved viewers.</p>
<h2>Recompute, if installed</h2><p>Activate kemp-openmm and follow SETUP.md before the session. From this folder run <code>python run_practical.py --step core</code>, then <code>--step profile</code> and <code>--step scan</code>. The bundled small energy file makes analysis work on a fresh checkout. Computation requires the full repository; this folder alone suffices for the saved-viewer route.</p>
<p>Instructor: INSTRUCTOR_GUIDE.md. Participants: HANDS_ON.md / the PDF above. Sources: SOURCES.md. Dataset provenance: <a href="data/PROVENANCE.json">PROVENANCE.json</a>.</p>'''
    (ROOT/'index.html').write_text(index)
    slides=json.loads((ROOT/'slides_content.json').read_text())
    sections=[]
    for i,slide in enumerate(slides,1):
        picture=('<img src="assets/'+html.escape(slide['image'])+'" alt="Teaching illustration">') if slide.get('image') else ''
        sections.append('<section><h1>'+html.escape(slide['title'])+'</h1><ul>'+''.join('<li>'+html.escape(b)+'</li>' for b in slide['bullets'])+'</ul>'+picture+'<footer>'+str(i)+' / '+str(len(slides))+' · '+html.escape(slide['section'])+'</footer></section>')
    (ROOT/'presentation.html').write_text('<!doctype html><meta charset="utf-8"><title>Kemp EVB presentation</title><style>body{margin:0;background:#f5f8fc;color:#14354e;font:24px sans-serif}section{display:none;padding:4vh 6vw;height:84vh;overflow:auto}section.active{display:block}h1{font-size:36px}li{margin:20px 0;line-height:1.35}img{max-height:38vh;max-width:90%}footer{font-size:14px;margin-top:20px}nav{position:fixed;bottom:0;background:#fff;width:100%;padding:12px}button{font-size:18px;margin-right:14px}</style>'+''.join(sections)+'<nav><button onclick="go(-1)">Previous</button><button onclick="go(1)">Next</button><span>Arrow keys navigate · F11 for full screen</span></nav><script>let n=0;const slides=[...document.querySelectorAll("section")];function go(d){n=Math.max(0,Math.min(slides.length-1,n+d));slides.forEach((s,i)=>s.classList.toggle("active",i===n));}document.addEventListener("keydown",e=>{if(e.key==="ArrowRight")go(1);if(e.key==="ArrowLeft")go(-1);});go(0);</script>')
    files={str(path.relative_to(ROOT)):hashlib.sha256(path.read_bytes()).hexdigest() for path in sorted(ROOT.rglob('*'))
        if path.is_file() and path.name!='workshop_manifest.json' and path.suffix not in ('.pyc','.pyo')
        and not any(part in ('outputs','__pycache__') for part in path.relative_to(ROOT).parts)}
    manifest={'scope':'Ready-to-teach browser and optional computation pack; not a physically validated Q6 reproduction.',
        'talk_minutes':30,'practical_minutes':30,'talk_slides':[1,13],'practical_slides':[14,15],
        'browser_only_needs':'Local HTML-capable browser. Python launcher optional. No OpenMM/plotting packages required.',
        'compute_needs':'Full repository, Python3.12, NumPy, OpenMM8.6.1 and tested EVBOpenMM API; see SETUP.md.',
        'files':files}
    (ROOT/'workshop_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Packaged offline viewers, supplied-energy sample and',len(files),'verified files.')

if __name__=='__main__':package()
