#!/usr/bin/env python3
"""PROVISIONAL classical intermediate I from the unvalidated path snapshot, solvated with R's identical solvent/ions.
--microstate B (default): Pinto-matched TI2 = neutral HIE486 (water proton on N-epsilon) + protonated ASH450 (the His N-delta proton moves to Asp OD2; SI S31 / Table S3).
--microstate A: doubly protonated HIP486 + ASP450 (what the path snapshot carries; NOT Pinto's TI2 microstate; 3 reactive pairs per leg instead of 5).
Prerequisite: `two_step_protocol.py --mode prepare --run` (runs/classical). Steps: path -> R frame -> (B: proton move) -> dry I -> shared-solvent System + R->I / I->P maps -> consistency check.
Not a validated TI2; it only supplies a third classical state."""
import argparse, gzip, json, os, subprocess, sys
from pathlib import Path
P = Path(__file__).resolve().parents[1]; run = Path(os.environ['MHPET_RUN_DIR']) if os.environ.get('MHPET_RUN_DIR') else P / 'runs/classical'
ap = argparse.ArgumentParser(description=__doc__); ap.add_argument('--microstate', choices=['A', 'B'], default='B'); a = ap.parse_args()
if not (run / 'solvated/R/system.xml.gz').exists(): sys.exit('Run two_step_protocol.py --mode prepare --run first.')
if (run / 'solvated/I').exists() or (run / 'dry/I').exists(): sys.exit('runs/classical/solvated/I or dry/I exists; remove them (and the R_to_I / I_to_P maps) to rebuild.')
subprocess.check_call([sys.executable, str(P / 'scripts/make_I_in_R_frame.py')])
src = run / 'I_input/relay_path_R_frame.pdb'
if a.microstate == 'B':
    subprocess.check_call([sys.executable, str(P / 'scripts/make_I_optionB.py')]); src = run / 'I_input/relay_path_R_frame_optionB.pdb'
else:                                                          # make sure a stale option-B map cannot be picked up
    (run / 'I_input/path_to_I_indices.json').unlink(missing_ok=True)
os.environ['MHPET_I_SOURCE'] = str(src); sys.path.insert(0, str(P / 'classical/scripts')); sys.path.insert(0, str(P / 'scripts'))
import build_lab_amber_I as B, two_leg_inputs_check as chk, openmm as mm
r = B.build('I', run / 'templates', run / 'dry'); r['path_bond_patch'] = B.PATCH_REPORT; r['coordinate_source'] = str(src)
r['microstate'] = 'option B: HIE486 + ASH450 (Pinto TI2)' if a.microstate == 'B' else 'option A: HIP486 + ASP450'
asm = json.loads((run / 'dry/assembly_audit.json').read_text()); asm['I'] = r; (run / 'dry/assembly_audit.json').write_text(json.dumps(asm, indent=2))
subprocess.check_call([sys.executable, str(P / 'classical/scripts/solvate_I.py'), '--run-dir', str(run)])
S = run / 'solvated'; sy = {k: mm.XmlSerializer.deserialize(gzip.decompress((S / k / 'system.xml.gz').read_bytes()).decode()) for k in 'RIP'}
mp = {'R_to_I': [tuple(x) for x in json.load(gzip.open(S / 'R_to_I_indices.json.gz'))['pairs']], 'I_to_P': [tuple(x) for x in json.load(gzip.open(S / 'I_to_P_indices.json.gz'))['pairs']]}
problems, info = chk.consistency(sy, mp); (run / 'provisional_I_consistency.json').write_text(json.dumps({'microstate': r['microstate'], 'problems': problems, 'info': info}, indent=1))
if problems: raise SystemExit('Intermediate consistency failed: ' + '; '.join(problems))
print('microstate:', r['microstate']); print('problems:', problems); print({k: v for k, v in info.items() if 'indices' not in k})
