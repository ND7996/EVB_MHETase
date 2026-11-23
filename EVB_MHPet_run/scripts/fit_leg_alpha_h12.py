#!/usr/bin/env python3
"""Per-replica enzyme-target EVB fits. These are target matches, not independent predictions.
Only load records.pkl produced locally: Python pickle is not an interchange format.
--diagnostic relaxes coverage/duration/replica-count gates, never identity or finite-data checks.
"""
import argparse
import json
import pickle
from pathlib import Path
import numpy as np
from evb_leg_common import build_leg, default_args, P
from protocol_checks import json_safe, model_fingerprint, validate_replicas, sha256, record_diagnostics, fitted_profile_issues


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('replica_dirs',nargs='+',type=Path)
    ap.add_argument('--leg',choices=['1','2'],required=True)
    ap.add_argument('--targets',type=Path,default=P/'reference/pinto2021_targets.json')
    ap.add_argument('--temperature',type=float,default=303.15)
    ap.add_argument('--alpha0',type=float,default=0)
    ap.add_argument('--h12-0',type=float,default=30)
    ap.add_argument('--alpha-bounds',type=float,nargs=2,default=[-500,500])
    ap.add_argument('--h12-bounds',type=float,nargs=2,default=[0,150])
    ap.add_argument('--n-gap-bins',type=int,default=40)
    ap.add_argument('--min-points-per-bin',type=int,default=20)
    ap.add_argument('--diagnostic',action='store_true')
    ap.add_argument('--acknowledge-enzyme-target-fit',action='store_true',help='Acknowledge this fits enzyme targets, including figure-derived values, and is not a prediction.')
    ap.add_argument('--run-dir',type=Path,default=P/'runs/classical')
    ap.add_argument('--out',type=Path)
    a=ap.parse_args()
    if not a.acknowledge_enzyme_target_fit: ap.error('Use --acknowledge-enzyme-target-fit after reviewing reference/pinto2021_targets.json and its source-verification limitation.')
    out=a.out or a.run_dir/f'leg{a.leg}_fit.json'
    if out.exists(): raise FileExistsError(f'Preserving previous fit: {out}')
    for bounds,x in ((a.alpha_bounds,a.alpha0),(a.h12_bounds,a.h12_0)):
        if not np.isfinite(bounds+[x]).all() or not bounds[0]<bounds[1] or not bounds[0]<=x<=bounds[1]: raise ValueError('Invalid bounds/initial guess.')
    if a.h12_bounds[0]<0 or a.n_gap_bins<3 or a.min_points_per_bin<1: raise ValueError('Invalid coupling/bin settings.')
    targets=json.loads(a.targets.read_text())
    leg=targets['deacylation'][{'1':'leg1_AEI_to_TI2','2':'leg2_TI2_to_P'}[a.leg]]
    dg_dag,dg0=leg['dG_barrier_kcal_mol']['value'],leg['dG_reaction_kcal_mol']['value']
    recs=[(d,pickle.loads((d/'records.pkl').read_bytes()),json.loads((d/'run_summary.json').read_text())) for d in a.replica_dirs]
    fingerprint=model_fingerprint(a.run_dir,P)
    validate_replicas(recs,a.leg,a.temperature,fingerprint,a.diagnostic)
    b=build_leg(default_args(a.leg,a.run_dir,write=False));evb,S1,S2=b['evb'],b['S1'],b['S2']
    fits=[];alphas=[];couplings=[];failures=[]
    for d,r,s in recs:
        res=evb.fit_evb_parameters(r,coupling_pattern=[(S1,S2)],diabatic_offset_pattern=[S2],target_dg_dagger_kcal_mol=dg_dag,target_dg0_kcal_mol=dg0,
              initial_couplings_kcal_mol={(S1,S2):a.h12_0},initial_offsets_kcal_mol={S2:a.alpha0},coupling_bounds_kcal_mol=tuple(a.h12_bounds),offset_bounds_kcal_mol=tuple(a.alpha_bounds),
              temperature=a.temperature,n_gap_bins=a.n_gap_bins,min_points_per_bin=a.min_points_per_bin,input_energy_unit='kJ/mol')
        pair=tuple(sorted((S1,S2)));alpha=float(res['best_offsets_kcal_mol'][S2]);h=float(res['best_couplings_kcal_mol'][pair])   # EVBOpenMM stores couplings under the alphabetically sorted pair, e.g. ('I','R')
        alphas.append(alpha);couplings.append(h)
        if not res['optimizer']['success']: failures.append(f'{d}: optimizer did not converge')
        for key,target in [('best_dg_dagger_kcal_mol',dg_dag),('best_dg0_kcal_mol',dg0)]:
            val=res.get(key)
            if val is None or not np.isfinite(val) or abs(val-target)>0.5: failures.append(f'{d}: target residual exceeds 0.5 kcal/mol or profile has no measurable extremum')
        # Inspect the native fitted profile as well as the raw-gap preflight.
        analysis=res.get('best_analysis',{})
        failures.extend(f'{d}: {issue}' for issue in fitted_profile_issues(analysis))
        fits.append({'replica_dir':str(d),'alpha_kcal_mol':alpha,'H12_kcal_mol':h,'sampling_diagnostics':record_diagnostics(r),'fit':json_safe(res)})
    spread={'alpha_range_kcal_mol':float(np.ptp(alphas)),'H12_range_kcal_mol':float(np.ptp(couplings))}
    if spread['alpha_range_kcal_mol']>2 or spread['H12_range_kcal_mol']>2: failures.append('Replica parameter range exceeds 2 kcal/mol; agreement not established.')
    report={'leg':a.leg,'states':[S1,S2],'model_fingerprint':fingerprint,'targets_sha256':sha256(a.targets),
            'targets_kcal_mol':{'barrier':dg_dag,'reaction':dg0},'diagnostic':a.diagnostic,'fit_checks_passed':not failures and not a.diagnostic,
            'independently_predictive':False,'production_ready':False,'failures':failures,'replica_parameter_spread':spread,'fits_per_replica':fits,
            'note':'Enzyme-target match; transferred parameters and intermediate remain unvalidated. Figure-derived leg free energies are correlated. Longer independent sampling and reference validation remain necessary.'}
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(json_safe(report),indent=2,allow_nan=False)+'\n')
    print(f'Wrote {out}; fit checks passed: {report["fit_checks_passed"]}')
    return 2 if failures else 0

if __name__=='__main__':
    try: raise SystemExit(main())
    except (ValueError,FileNotFoundError,FileExistsError) as e: raise SystemExit(str(e))
