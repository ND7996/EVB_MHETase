#!/usr/bin/env python3
"""Prepare a provenance-labelled native Q6 reconstruction attempt for Des27.7-IN.

Nonempty Des27 inputs are retained. Missing equilibration stages use a sibling
Des27 template, and the first stage is recovered from the related GNCA archive.
This makes a runnable reconstruction attempt, not the authors' exact scripts.
Outputs remain outside the tracked workshop delivery. --initial-check runs only
a shortened first stage; it cannot produce a barrier.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess

ROOT=Path(__file__).resolve().parents[1]
Q6_COMMIT='f04f99ed0722be0611f22dd963263bcc5bc78290'


def digest(b):return hashlib.sha256(b).hexdigest()


def prepare(out,seed=101,initial_check=False):
    out=Path(out)
    if out.exists():raise FileExistsError(f'Use a new output directory: {out}')
    if not 1<=seed<2147483647:raise ValueError('seed must be a positive 32-bit integer.')
    out.mkdir(parents=True)
    for ext in ('top','pdb'):
        source=ROOT/f'inputs/q6/Des27_7_IN/Des27_7_IN.{ext}.gz'
        (out/f'Des27_7_IN.{ext}').write_bytes(gzip.decompress(source.read_bytes()))
    (out/'Des27_7_IN.fep').write_bytes((ROOT/'inputs/q6/Des27_7_IN/Des27_7_IN.fep').read_bytes())
    # Actual PDB identities override stale prose comments in the FEP.
    substitutions={'SYSTEM_TOPOLOGY.top':'Des27_7_IN.top','SYSTEM_FEP.fep':'Des27_7_IN.fep',
        'BL.top':'Des27_7_IN.top','BL.fep':'Des27_7_IN.fep','@SEED':str(seed),
        'SUB_FIRST_ATOM':'4002','SUB_LAST_ATOM':'4017','SUB_CH':'4002',
        'ASP_162_CB':'2522','ASP_162_OD1':'2526','ASP_162_OD2':'2527'}
    def substitute(s):
        for a,b in substitutions.items():s=s.replace(a,b)
        return s
    steps=[]
    first=ROOT/'inputs/protocol_reference/1.dyn_min_wat_noshake_template'
    source=first.read_text();text=substitute(source).replace('1     3987','1     4017')
    if initial_check:
        text=re.sub(r'(?m)^steps\s+30000\s*$', 'steps                50',text)
        text=text.replace('output                   500','output                   10').replace('trajectory            500','trajectory            50')
    name='1.dyn_min_wat_noshake.inp';(out/name).write_text(text)
    steps.append({'input':name,'source':str(first.relative_to(ROOT)), 'source_sha256':digest(first.read_bytes()),
        'recovered_or_generated':True,'note':'GNCA first-stage recovery; Des27 restraint end4017; seed substituted.'})
    if not initial_check:
        eq=ROOT/'inputs/q6_templates/equilibration';sibling=eq/'10.dyn_eq300k_2.inp'
        for n in range(2,15):
            candidates=list(eq.glob(str(n)+'.*.inp'))
            if candidates:
                path=candidates[0];text=path.read_text();recovered=False
            elif n in (9,11,13,14):
                path=sibling;k=n-8;name=f'{n}.dyn_eq300k_{k}.inp';text=path.read_text()
                names={'dyn_eq300k_2':f'dyn_eq300k_{k}', 'dyn_eq300k_1':'dyn_warm300k' if k==1 else f'dyn_eq300k_{k-1}'}
                text=re.sub(r'dyn_eq300k_[12]',lambda m:names[m.group()],text)
                recovered=True
            else:raise ValueError(f'No documented recovery for equilibration stage {n}.')
            if candidates:name=path.name
            text=substitute(text);(out/name).write_text(text)
            steps.append({'input':name,'source':str(path.relative_to(ROOT)),'source_sha256':digest(path.read_bytes()),
                'recovered_or_generated':recovered,'note':'Sibling restart/final names changed for missing stage.' if recovered else 'Nonempty native template; placeholders substituted.'})
        prod=ROOT/'inputs/q6_templates/production';sibling=prod/'fep_098.inp'
        for n in range(100,-1,-2):
            name=f'fep_{n:03d}.inp';path=prod/name;recovered=not path.is_file()
            if recovered:
                path=sibling;text=path.read_text().replace('fep_100.re','dyn_eq300k_6.re' if n==100 else f'fep_{n+2:03d}.re')
                text=text.replace('fep_098',f'fep_{n:03d}')
                text=text.replace('0.98   0.02',f'{n/100:.2f}   {1-n/100:.2f}')
            else:text=path.read_text()
            text=substitute(text);(out/name).write_text(text)
            steps.append({'input':name,'source':str(path.relative_to(ROOT)),'source_sha256':digest(path.read_bytes()),
                'recovered_or_generated':recovered,'note':'Sibling lambda/restart/file names changed for empty production stage.' if recovered else 'Nonempty native template; placeholders substituted.'})
        (out/'qfep_related_protocol.inp').write_bytes((ROOT/'inputs/protocol_reference/qfep.inp').read_bytes())
    manifest={'case':'Des27_7_IN','required_Q6_revision':Q6_COMMIT,'seed':seed,
        'initial_execution_check_only':initial_check,'exact_original_run_scripts_recovered':False,
        'recovered_template_warning':'Not all missing Nature files are recovered byte-for-byte. Related/sibling templates are explicitly substituted; author confirmation is required for exact-protocol provenance.',
        'steps':steps,'input_sha256':{p.name:digest(p.read_bytes()) for p in out.iterdir() if p.is_file()},
        'physical_barrier_available':False}
    (out/'preparation.json').write_text(json.dumps(manifest,indent=2)+'\n')
    return manifest


def resume_manifest(out,seed,initial_check):
    out=Path(out);manifest=json.loads((out/'preparation.json').read_text())
    if manifest['seed']!=seed or manifest['initial_execution_check_only']!=initial_check:
        raise ValueError('Resume seed/mode differs from the prepared calculation.')
    for name,expected in manifest['input_sha256'].items():
        path=out/name
        if not path.is_file() or digest(path.read_bytes())!=expected:
            raise ValueError(f'Resume input changed or missing: {name}. Use a new run directory.')
    return manifest


def run(out,manifest,qdyn,resume=False):
    out=Path(out);executable=Path(qdyn).resolve();chain_valid=resume
    for stage in manifest['steps']:
        name=stage['input'];log=out/(name+'.log')
        text=(out/name).read_text()
        outputs=re.search(r'(?ms)^\[files\]\s*(.*?)(?=^\[|\Z)',text).group(1)
        finals=re.findall(r'(?m)^final\s+(\S+)',outputs)
        if len(finals)!=1:raise ValueError(f'Expected one final restart in {name}')
        final=out/finals[0]
        if chain_valid and log.is_file() and final.is_file() and final.stat().st_size and 'terminated normally' in log.read_text(errors='replace'):
            print(f'Resume: completed {name}',flush=True);continue
        chain_valid=False
        if log.exists():
            if not resume:raise FileExistsError(f'Existing run output: {log}; use --resume.')
            attempt=1
            while (out/(name+f'.previous_{attempt}.log')).exists():attempt+=1
            log.rename(out/(name+f'.previous_{attempt}.log'))
            for generated in re.findall(r'(?m)^(?:final|energy|trajectory)\s+(\S+)',outputs):
                path=out/generated
                if path.exists():path.rename(out/(generated+f'.previous_{attempt}'))
        print(f'Qdyn: {name}',flush=True)
        with log.open('w') as handle:
            completed=subprocess.run([str(executable),name],cwd=out,stdout=handle,stderr=subprocess.STDOUT)
        text=log.read_text(errors='replace')
        if completed.returncode or 'terminated normally' not in text or not final.is_file() or not final.stat().st_size:
            raise RuntimeError(f'Qdyn did not complete {name}; inspect {log}. No barrier is established.')
    if not manifest['initial_execution_check_only']:
        print('Native mapping completed. Analyse every replica with QFEP; this run alone is not the published replica mean.')
    else:print('Native Q6 first-stage execution check completed. No production/FEP barrier calculated.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,required=True);parser.add_argument('--seed',type=int,default=101)
    parser.add_argument('--initial-check',action='store_true');parser.add_argument('--run',action='store_true')
    parser.add_argument('--qdyn',type=Path)
    parser.add_argument('--resume',action='store_true',help='Resume verified inputs, skipping only completed restart stages.')
    args=parser.parse_args()
    if args.run and args.qdyn is None:parser.error('--run requires --qdyn /path/to/Qdyn6')
    out=args.output_dir.resolve()
    manifest=resume_manifest(out,args.seed,args.initial_check) if args.resume and out.exists() else prepare(out,args.seed,args.initial_check)
    print(f'Prepared {len(manifest["steps"])} stages in {args.output_dir}; see preparation.json for recovery provenance.')
    if args.run:run(out,manifest,args.qdyn,args.resume)
