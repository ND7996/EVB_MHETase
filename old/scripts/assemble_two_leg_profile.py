#!/usr/bin/env python3
"""Conditional level bookkeeping for two fitted legs, not a validated joint PMF.

A uniform shift of every leg-2 state cancels from its local barrier and reaction
free energy. It must NOT be added to either difference. A geometry-dependent
intermediate mismatch instead requires matched Hamiltonians or a sampled free-
energy correction; two endpoint energies cannot provide that correction.
"""
import argparse
import json
from pathlib import Path
import numpy as np


def leg_stats(path, expected_leg=None, diagnostic=False):
    d=json.loads(Path(path).read_text())
    if expected_leg is not None and str(d.get('leg'))!=str(expected_leg): raise ValueError('Wrong leg fit file.')
    if not diagnostic and (d.get('diagnostic') or not d.get('fit_checks_passed')): raise ValueError('Fits must pass their normal checks; use --diagnostic only for labelled bookkeeping.')
    fits=d.get('fits_per_replica',[])
    if not fits or (len(fits)<3 and not diagnostic): raise ValueError('Need three successful independent replica fits.')
    ids=[x.get('replica_dir') for x in fits]
    if None in ids or len(set(ids))!=len(ids): raise ValueError('Replica directories must be present and distinct.')
    b=np.asarray([x['fit']['best_dg_dagger_kcal_mol'] for x in fits],float)
    r=np.asarray([x['fit']['best_dg0_kcal_mol'] for x in fits],float)
    if not np.isfinite(b).all() or not np.isfinite(r).all(): raise ValueError('Missing or non-finite fitted barrier/reaction value.')
    sd=lambda a:float(np.std(a,ddof=1)) if len(a)>1 else None
    return {'barrier':(float(b.mean()),sd(b)),'reaction':(float(r.mean()),sd(r)),
            'n_replicas':len(fits),'model_fingerprint':d.get('model_fingerprint')}


def assemble(l1,l2,shared_offset=0.0,dispersion_diff=0.0):
    if not np.isfinite([shared_offset,dispersion_diff]).all() or shared_offset!=0 or dispersion_diff!=0:
        raise ValueError('Post-hoc offset corrections are unsupported: a uniform energy zero cancels, while physical corrections require validated reweighting.')
    def q(a,b):return None if a is None or b is None else float(np.hypot(a,b))
    def sem(sd,n):return None if sd is None else sd/np.sqrt(n)
    for leg in (l1,l2):
        if leg['n_replicas']<1 or not np.isfinite([leg['barrier'][0],leg['reaction'][0]]).all(): raise ValueError('Invalid leg statistics.')
    b1,sb1=l1['barrier'];g1,sg1=l1['reaction'];b2,sb2=l2['barrier'];g2,sg2=l2['reaction']
    means={'AEI':0.,'TS3':b1,'I':g1,'TS4':g1+b2,'P':g1+g2}
    sd={'AEI':0.,'TS3':sb1,'I':sg1,'TS4':q(sg1,sb2),'P':q(sg1,sg2)}
    se={'AEI':0.,'TS3':sem(sb1,l1['n_replicas']),'I':sem(sg1,l1['n_replicas']),
        'TS4':q(sem(sg1,l1['n_replicas']),sem(sb2,l2['n_replicas'])),
        'P':q(sem(sg1,l1['n_replicas']),sem(sg2,l2['n_replicas']))}
    apparent=max(b1,g1+b2-min(0.,g1))
    return {'levels_kcal_mol':{k:[v,sd[k]] for k,v in means.items()},'level_sem_kcal_mol':se,
            'n_replicas_per_leg':[l1['n_replicas'],l2['n_replicas']],
            'apparent_barrier_kcal_mol':apparent,'apparent_barrier_uncertainty':None,
            'overall_reaction_kcal_mol':[means['P'],sd['P']],
            'rate_limiting':'TS3' if b1>=g1+b2-min(0.,g1) else 'TS4',
            'validated_joint_profile':False,'independent_prediction':False,
            'uncertainty_note':'SD/SEM describe fitted-replica variation, assuming independent legs; they exclude target uncertainty, force-field error and covariance between legs. Apparent-barrier uncertainty requires joint resampling.',
            'shared_intermediate_note':'Conditional on consistent intermediate Hamiltonians. Uniform energy shifts cancel from within-leg free-energy differences; no post-hoc offset was applied.'}


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('leg1',type=Path);ap.add_argument('leg2',type=Path)
    ap.add_argument('--diagnostic',action='store_true')
    ap.add_argument('--acknowledge-shared-intermediate-consistency',action='store_true')
    ap.add_argument('--shared-offset-kcal',type=float,default=0.0)
    ap.add_argument('--dispersion-diff-kcal',type=float,default=0.0)
    ap.add_argument('--out',type=Path,default=Path('runs/two_leg_conditional_levels.json'));a=ap.parse_args()
    if not a.acknowledge_shared_intermediate_consistency: ap.error('Review the shared-I Hamiltonian mismatch first; acknowledge consistency only after validating it. Diagnostic arithmetic does not resolve the mismatch.')
    if a.out.exists():raise FileExistsError(f'Preserving output {a.out}')
    l1,l2=leg_stats(a.leg1,'1',a.diagnostic),leg_stats(a.leg2,'2',a.diagnostic)
    if not l1['model_fingerprint'] or l1['model_fingerprint']!=l2['model_fingerprint']:raise ValueError('Incompatible or unidentified model fingerprints.')
    out=assemble(l1,l2,a.shared_offset_kcal,a.dispersion_diff_kcal);out['diagnostic']=a.diagnostic
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(a.out)

if __name__=='__main__':
    try:main()
    except (ValueError,FileNotFoundError,FileExistsError) as e:raise SystemExit(str(e))
