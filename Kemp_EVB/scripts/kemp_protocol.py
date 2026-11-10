#!/usr/bin/env python3
"""Paper-input audit and truthful OpenMM workshop exercises for Kemp eliminases."""
from pathlib import Path
import argparse,json
from kemp_inputs import ROOT,CASES,audit_all


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=('audit','evb-demo','reactive-demo','amber-build','amber-smoke'),default='audit')
    p.add_argument('--case',choices=CASES)
    p.add_argument('--config',type=Path,default=ROOT/'configs/amber_smoke.json')
    p.add_argument('--output-dir',type=Path)
    p.add_argument('--run',action='store_true')
    p.add_argument('--coupling',type=float,default=10.,help='Illustrative teaching coupling only, kcal/mol.')
    p.add_argument('--offset',type=float,default=0.,help='Illustrative extra product-state shift only, kcal/mol.')
    a=p.parse_args(argv);cfg=json.loads(a.config.read_text());case=a.case or cfg['case']
    if a.mode=='audit':print(json.dumps(audit_all(),indent=2));return 0
    if a.mode=='evb-demo':
        from evb_teaching import run
        run(case,(a.output_dir or ROOT/'runs'/case/'evb_teaching').resolve(),a.coupling,a.offset);return 0
    if a.mode=='reactive-demo':
        from openmm_components import run
        run(case,(a.output_dir or ROOT/'runs'/case/'morse_components').resolve());return 0
    if a.mode=='amber-build':
        from amber_openmm import build
        build(case,(a.output_dir or ROOT/'runs'/case/'amber_inputs').resolve());return 0
    if not a.run:raise ValueError('Pass --run to execute the classical compatibility smoke.')
    from amber_openmm import smoke,prepared_inputs
    cfg['case']=case
    input_dir=ROOT/'runs'/case/'amber_inputs'
    if not (input_dir/'system.prmtop').is_file() or not (input_dir/'system.inpcrd').is_file():
        input_dir=prepared_inputs(case,ROOT/'runs'/case/'prepared_amber_inputs')
    smoke(input_dir,(a.output_dir or ROOT/'runs'/case/'amber_smoke').resolve(),cfg)
    return 0


if __name__=='__main__':
    try:raise SystemExit(main())
    except (ValueError,RuntimeError,FileNotFoundError,FileExistsError,ImportError) as error:raise SystemExit(f'Error: {error}')
