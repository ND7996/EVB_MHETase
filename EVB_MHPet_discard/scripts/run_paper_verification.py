#!/usr/bin/env python3
"""Re-run every paper-derived verification against the source PDFs you supply, and record the result with the PDFs' hashes.
  --main  the Pinto et al. article PDF      --si  its SI PDF      --esi (optional)  the Bauer et al. ESI PDF (c6ob00060f1.pdf)
Runs: verify_pinto_numbers.py (text claims), extract_pinto_si_curves.py (exact SI curves), digitise_pinto_fig8.py (raster cross-check), verify_literature_record.py [--esi].
Output: docs/paper_verification_summary.json (pass/fail per step, hash of each file and whether it equals the file used for the recorded reports). Publisher PDFs are not redistributed with this bundle."""
import argparse, json, subprocess, sys
from pathlib import Path
P = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(P / 'scripts'))
from pdf_provenance import provenance
ap = argparse.ArgumentParser(description=__doc__); ap.add_argument('--main', type=Path, required=True); ap.add_argument('--si', type=Path, required=True); ap.add_argument('--esi', type=Path); ap.add_argument('--out-dir', type=Path, default=P / 'runs/paper_verification')
a = ap.parse_args()
if a.out_dir.exists(): raise SystemExit(f'Preserving existing verification directory: {a.out_dir}')
a.out_dir.mkdir(parents=True, exist_ok=False); py = sys.executable; steps = {}
def run(name, cmd):
    r = subprocess.run(cmd, capture_output=True, text=True); steps[name] = {'returncode': r.returncode, 'passed': r.returncode == 0, 'tail': (r.stdout + r.stderr).strip().splitlines()[-3:]}; print(f"[{'ok' if r.returncode == 0 else 'FAIL'}] {name}")
run('text claims (25) in article+SI', [py, str(P / 'scripts/verify_pinto_numbers.py'), str(a.main), str(a.si), str(a.out_dir / 'pinto2021_verification.json')])
run('SI vector curves', [py, str(P / 'scripts/extract_pinto_si_curves.py'), str(a.si), str(a.out_dir / 'pinto2021_si_curves.json')])
run('Fig. 8 raster digitisation', [py, str(P / 'scripts/digitise_pinto_fig8.py'), str(a.main), str(a.out_dir / 'pinto2021_fig8_digitised.json')])
run('literature record vs ESI PDF' if a.esi else 'literature record vs typed transcription (no ESI PDF given)', [py, str(P / 'scripts/verify_literature_record.py')] + (['--esi', str(a.esi)] if a.esi else []))
# the SI curves must reproduce the text values
try:
    c = json.loads((a.out_dir / 'pinto2021_si_curves.json').read_text())['main_text_setting']; steps['SI curves reproduce the text values (19.35, -10.46)'] = {'passed': abs(c['TS3_apex_vs_AEI'] - 19.35) < 0.02 and abs(c['overall_dG1_plus_dG2'] + 10.46) < 0.02, 'values': {k: c[k] for k in ('TS3_apex_vs_AEI', 'dG1_TI2_vs_AEI', 'dG2_P_minus_TI2min', 'overall_dG1_plus_dG2')}}
except Exception as e: steps['SI curves reproduce the text values (19.35, -10.46)'] = {'passed': False, 'error': str(e)}
files = {'main': provenance(a.main, 'main'), 'si': provenance(a.si, 'si')}
if a.esi: files['esi'] = provenance(a.esi, 'esi')
res = {'files': files, 'steps': steps, 'all_passed': all(s['passed'] for s in steps.values()), 'note': 'matches_recorded_file=True proves the identical file; False/None only means a different download/copy (the checks read text content).'}
res['esi_pdf_checked']=bool(a.esi)
res['verification_scope']='Selected text/table/figure checks, not full semantic or physical-model validation. Missing ESI PDF means its source tables remain unverified.'
(a.out_dir / 'paper_verification_summary.json').write_text(json.dumps(res, indent=1)); print('ALL PASSED' if res['all_passed'] else 'SOME STEPS FAILED'); sys.exit(0 if res['all_passed'] else 1)
