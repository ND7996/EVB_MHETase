#!/usr/bin/env python3
"""Single entry point for the new lab Gaussian/Amber classical endpoint route."""
import argparse
import json
from pathlib import Path
from lab_gaussian_setup import ROOT,audit,isolated_templates
from build_lab_amber_candidate import build
from solvate_lab_candidates import prepare
from check_lab_solvated import check
from audit_lab_structures import audit as structure_audit


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--mode',choices=['audit','prepare','check','run'],default='audit');p.add_argument('--output-dir',type=Path,default=ROOT/'runs/lab_gaussian_start');p.add_argument('--state',choices=['R','P','both'],default='both');p.add_argument('--config',type=Path,default=ROOT/'templates/lab_amber_short.json');a=p.parse_args()
    if a.mode=='audit':print(json.dumps({'parameters':audit(),'structures':structure_audit()},indent=2));return
    out=a.output_dir.resolve()
    if a.mode=='prepare':
        if out.exists():raise FileExistsError('Use a new output directory; prior preparation is preserved.')
        report=audit();report['structures']=structure_audit();out.mkdir(parents=True)
        print('Checking supplied lab residue templates...',flush=True);components=out/'templates';components.mkdir();report['isolated_template_checks']=isolated_templates(ROOT,components)
        print('Mapping and parameterizing both enzyme endpoints...',flush=True);dry=out/'dry';dry.mkdir();assembly={s:build(s,components,dry) for s in ('R','P')};(dry/'assembly_audit.json').write_text(json.dumps(assembly,indent=2)+'\n')
        print('Preparing shared neutral solvent...',flush=True);report['solvation']=prepare(dry,components,out/'solvated');report['assembly']=assembly;report['whole_enzyme_system_built_from_new_lab_files']=True;(out/'setup_audit.json').write_text(json.dumps(report,indent=2)+'\n');print(f'Prepared candidate endpoints: {out}')
    else:
        folder=out/'solvated' if (out/'solvated').is_dir() else out
        if not(folder/'solvation_audit.json').is_file():raise ValueError('Prepare the new lab route first; do not point this at the older Amber/OPLS endpoints.')
        cfg=json.loads(a.config.read_text()) if a.mode=='run' else None
        if cfg and cfg.get('schema')!='mhetase_lab_classical_short_v1':raise ValueError('Wrong config family.')
        for state in (['R','P'] if a.state=='both' else [a.state]):check(folder,state,int(cfg['steps']) if cfg else 20,int(cfg['minimize_max_iterations']) if cfg else 20,cfg)


if __name__=='__main__':main()
