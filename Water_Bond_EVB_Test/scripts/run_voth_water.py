#!/usr/bin/env python3
"""Fast OpenMM-only demo of the already reference-calibrated Voth cluster model.

No C++ build, network, FEP records or barrier target is needed. To repeat the
native-reference calibration itself use calibrate_voth_water.py instead.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys
import webbrowser
import openmm
from voth_water_model import ROOT, PARAMETER_FILE, PARAMS, Evaluator, build_system
from voth_water_analysis import scan


def load_calibration(path):
    report=json.loads(path.read_text())
    if not report.get('reference_agreement_passed') or report.get('workflow_status')!='complete':
        raise RuntimeError('Calibration is incomplete or failed native-reference checks.')
    if report.get('model_id')!=PARAMS['model_id'] or report.get('parameters_sha256')!=hashlib.sha256(PARAMETER_FILE.read_bytes()).hexdigest():
        raise RuntimeError('Calibration belongs to different model parameters; repeat native calibration.')
    if report.get('model_driver_sha256')!=hashlib.sha256((ROOT/'scripts/voth_water_model.py').read_bytes()).hexdigest():
        raise RuntimeError('The OpenMM model changed since calibration; repeat native calibration.')
    amplitude=report.get('fitted_amplitude_kcal_mol')
    if not isinstance(amplitude,(float,int)) or not math.isfinite(amplitude) or amplitude>=0 or report.get('diabatic_state_offset_kcal_mol')!=0:
        raise RuntimeError('Invalid coupling amplitude or symmetry offset in calibration.')
    if abs(amplitude-PARAMS['coupling']['native_amplitude_kcal_mol'])>1e-6:
        raise RuntimeError('Fitted amplitude does not reproduce the pinned native model; repeat reference fitting instead of editing the barrier.')
    metrics=report['metrics']['held_out']
    if metrics['energy_max_abs_kcal_mol']>=1e-4 or metrics['force_max_abs_kcal_mol_angstrom']>=1e-3:
        raise RuntimeError('Calibration held-out errors exceed the reference-agreement limits.')
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--calibration',type=Path,default=ROOT/'docs/validation/voth_calibration/calibration.json')
    parser.add_argument('--config',type=Path,default=ROOT/'configs/voth_water_scan.json')
    parser.add_argument('--output-dir',type=Path)
    parser.add_argument('--open',action='store_true')
    args=parser.parse_args()
    report=load_calibration(args.calibration)
    destination=args.output_dir.resolve() if args.output_dir else ROOT/'outputs/voth_water'
    if args.output_dir:destination.mkdir(parents=True,exist_ok=False)
    else:
        base=destination;index=1
        while True:
            try:destination.mkdir(parents=True,exist_ok=False);break
            except FileExistsError:index+=1;destination=base.parent/f'{base.name}_{index:02d}'
    amplitude=report['fitted_amplitude_kcal_mol']
    summaries,_=scan(Evaluator(amplitude),amplitude,destination,json.loads(args.config.read_text()))
    (destination/'calibration.json').write_text(json.dumps(report,indent=2)+'\n')
    (destination/'voth_cluster_system.xml').write_text(openmm.XmlSerializer.serialize(build_system(amplitude)))
    print('Reference-calibrated Voth TWO-WATER restriction; no bulk-water or experimental PMF claim.')
    print(json.dumps(summaries,indent=2))
    print(f'View {destination}/proton_sharing.svg')
    if args.open:
        try:opened=webbrowser.open((destination/'proton_sharing.svg').resolve().as_uri())
        except webbrowser.Error:opened=False
        if not opened:print('No browser found; open the SVG on your desktop.')
    return 0


if __name__=='__main__':
    try:sys.exit(main())
    except (RuntimeError,ValueError,FileNotFoundError,FileExistsError,KeyError) as exc:
        print(f'Error: {exc}',file=sys.stderr);sys.exit(1)
