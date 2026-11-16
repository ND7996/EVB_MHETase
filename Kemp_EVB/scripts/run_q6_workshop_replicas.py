#!/usr/bin/env python3
"""Run independent shortened native Q6 replicas, QFEP and sample SD/SEM."""
import argparse
import json
from pathlib import Path
import subprocess
from native_q6 import prepare,resume_manifest,run
from analyze_native_q6 import write_report
from summarize_q6_replicas import report


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--qdyn',type=Path,required=True);p.add_argument('--qfep',type=Path,required=True);p.add_argument('--seeds',type=int,nargs='+',default=[101,202]);p.add_argument('--output-dir',type=Path,default=Path(__file__).resolve().parents[1]/'runs/q6_workshop_replicas');p.add_argument('--run',action='store_true');a=p.parse_args()
    if len(a.seeds)<2 or len(set(a.seeds))!=len(a.seeds):raise ValueError('Provide at least two distinct seeds.')
    if not a.run:raise ValueError('Pass --run to execute the shortened replicas; each can take about an hour or more on CPU.')
    qdyn=a.qdyn.resolve();qfep=a.qfep.resolve()
    if not qdyn.is_file() or not qfep.is_file():raise ValueError('Build Q6 and provide paths to both executables.')
    root=a.output_dir.resolve();root.mkdir(parents=True,exist_ok=True);summaries=[]
    for seed in a.seeds:
        folder=root/f'seed_{seed}';manifest=resume_manifest(folder,seed,False,True) if folder.exists() else prepare(folder,seed,short_workshop=True)
        run(folder,manifest,qdyn,resume=True)
        with (folder/'qfep_related_protocol.inp').open() as inp,(folder/'qfep.out').open('w') as out:
            subprocess.run([str(qfep)],cwd=folder,stdin=inp,stdout=out,stderr=subprocess.STDOUT,check=True)
        write_report(folder/'qfep.out',folder/'analysis');summaries.append(folder/'analysis/summary.json')
    report(summaries,root/'comparison')
    print(f'Open {root/"comparison/replicas.html"}; two replicas do not establish convergence.')


if __name__=='__main__':main()
