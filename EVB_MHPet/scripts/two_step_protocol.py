#!/usr/bin/env python3
"""Scoped audit and classical preparation; two-step reactive FEP remains gated."""
import argparse
import json
from pathlib import Path
import sys
from audit_two_step import PROJECT,CLASSICAL,audit,geometry_audit
sys.path.insert(0,str(CLASSICAL/'scripts'))
from lab_gaussian_setup import isolated_templates
from build_lab_amber_candidate import build
from solvate_lab_candidates import prepare
from check_lab_solvated import check


def scoped(path):
    path=path.resolve()
    if not path.is_relative_to(PROJECT.resolve()):raise ValueError('All outputs must stay inside EVB_MHPet.')
    return path


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--mode',choices=['audit','prepare','relax','fep'],required=True);p.add_argument('--state',choices=['R','P','both'],default='both');p.add_argument('--leg',choices=['1','2','both'],default='both');p.add_argument('--run',action='store_true');p.add_argument('--output-dir',type=Path,default=PROJECT/'runs/classical');p.add_argument('--config',type=Path,default=PROJECT/'classical/templates/lab_amber_short.json');a=p.parse_args()
    if a.mode=='audit':print(json.dumps(audit(),indent=2,allow_nan=False));return 0
    if a.mode=='fep':
        report=audit()
        print('Two-step FEP is NOT READY and no mapping run was launched.',file=sys.stderr)
        for reason in report['missing_for_two_step_fep']:print('- '+reason,file=sys.stderr)
        print('Use build_provisional_I.py and run_leg_mapping_fep.py for the provisional diagnostic path in RUN_ON_GPU.md. This command remains the validated-production readiness gate.',file=sys.stderr)
        return 2
    if not a.run:raise ValueError('Use --run for preparation or bounded classical relaxation.')
    out=scoped(a.output_dir)
    if a.mode=='prepare':
        if out.exists():raise FileExistsError('Choose a new output directory; previous preparation is preserved.')
        report=audit();out.mkdir(parents=True);templates=out/'templates';templates.mkdir();report['template_checks']=isolated_templates(CLASSICAL,templates)
        dry=out/'dry';dry.mkdir();assembly={s:build(s,templates,dry) for s in ['R','P']};(dry/'assembly_audit.json').write_text(json.dumps(assembly,indent=2)+'\n')
        report['classical_solvation']=prepare(dry,templates,out/'solvated');report['classical_assembly']=assembly
        (out/'setup_audit.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
        print(f'Prepared classical R/P candidates: {out}. TI2 and two-step EVB/FEP are not prepared.');return 0
    folder=out/'solvated'
    if not (out/'setup_audit.json').is_file():raise ValueError('Complete --mode prepare first.')
    cfg=json.loads(a.config.read_text())
    if cfg.get('schema')!='mhetase_lab_classical_short_v1':raise ValueError('Wrong classical configuration schema.')
    for state in (['R','P'] if a.state=='both' else [a.state]):check(folder,state,int(cfg['steps']),int(cfg['minimize_max_iterations']),cfg)
    return 0


if __name__=='__main__':
    try:sys.exit(main())
    except (ValueError,FileNotFoundError,FileExistsError) as exc:print('Error: '+str(exc),file=sys.stderr);sys.exit(2)
