"""Validation shared by the diagnostic MD drivers; duration gates are not convergence proofs."""
import dataclasses
from collections.abc import Mapping
import hashlib
import json
import math
from pathlib import Path
import numpy as np


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def model_fingerprint(run_dir, project):
    files = [Path(run_dir)/'solvated'/s/'system.xml.gz' for s in 'RIP']
    files += [Path(run_dir)/'solvated'/f'{m}_indices.json.gz' for m in ('R_to_I','I_to_P','R_to_P')]
    files += [Path(project)/'configs'/n for n in ('reactive_parameters_literature_v1.json','qm_region_P3_candidate.json')]
    return hashlib.sha256(''.join(sha256(p) for p in files).encode()).hexdigest()


def validate_schedule(schedule):
    x = np.asarray(schedule, dtype=float)
    if x.ndim != 1 or len(x)<2 or not np.isfinite(x).all() or np.any(x<0) or np.any(x>1):
        raise ValueError('Lambda schedule must contain at least two finite values in [0,1].')
    if abs(x[0]-1)>1e-8 or abs(x[-1])>1e-8 or not np.all(np.diff(x)<0):
        raise ValueError('Lambda schedule must decrease strictly from 1 to 0.')


def topology_signature(top):
    # PDB may rename HIE/HID to HIS and wrap residue ids; compare sequence,
    # atom names and elements in particle order without using wrapped ids.
    aliases={'HIE':'HIS','HID':'HIS','HIP':'HIS','ASH':'ASP','GLH':'GLU'}
    return [(r.index, aliases.get(r.name,r.name), a.name, a.element.symbol if a.element else None)
            for a in top.atoms() for r in [a.residue]]


def validate_start(top, expected_top, positions):
    if topology_signature(top)!=topology_signature(expected_top):
        raise ValueError('Starting geometry has different atom identities/order from the first state.')
    if not np.isfinite(np.asarray(positions)).all():
        raise ValueError('Starting coordinates contain non-finite values.')


def validate_equilibration(geometry, state, temperature, system_path):
    geometry=Path(geometry)
    report=json.loads((geometry.parent/'equilibration_summary.json').read_text())
    if report.get('smoke') or report.get('state')!=state or not report.get('complete'):
        raise ValueError('A completed, non-smoke equilibration of the correct state is required.')
    if report.get('system_sha256') != sha256(system_path):
        raise ValueError('Equilibration System does not match the sampled state.')
    if abs(report.get('temperature_K',-1)-temperature)>1e-6:
        raise ValueError('Equilibration temperature differs from sampling temperature.')
    if report.get('npt_ps',0)<200 or report.get('heat_ps_per_stage',0)<10:
        raise ValueError('Equilibration is shorter than the diagnostic duration gate.')
    if report.get('geometry_sha256',{}).get(geometry.name)!=sha256(geometry):
        raise ValueError('Starting geometry differs from the recorded equilibration output.')
    return report


def json_safe(obj):
    if dataclasses.is_dataclass(obj): return json_safe(dataclasses.asdict(obj))
    if isinstance(obj, Mapping):
        if any(not isinstance(k,str) for k in obj):
            return [{'key':json_safe(k),'value':json_safe(v)} for k,v in obj.items()]
        return {k:json_safe(v) for k,v in obj.items()}
    if isinstance(obj,(tuple,list,np.ndarray)): return [json_safe(v) for v in obj]
    if isinstance(obj,np.generic): return json_safe(obj.item())
    if isinstance(obj,float) and not math.isfinite(obj): return None
    return obj


def record_diagnostics(records):
    """Raw gap coverage and neighbour histogram overlap; correlated counts are not ESS."""
    gaps=[]; counts=[]
    for w in records:
        if len(w.lambda_values)!=2 or not w.samples: raise ValueError('Empty or non-two-state window.')
        arr=np.asarray([s.state_energies_kj_mol for s in w.samples],dtype=float)
        if arr.ndim!=2 or arr.shape[1]!=2 or not np.isfinite(arr).all(): raise ValueError('Non-finite or invalid diabatic energies.')
        gap=(arr[:,1]-arr[:,0])/4.184; gaps.append(gap); counts.append(len(gap))
    if len(gaps)<2: raise ValueError('Need two or more windows.')
    edges=np.linspace(min(x.min() for x in gaps),max(x.max() for x in gaps)+1e-9,41)
    hist=[np.histogram(x,edges)[0] for x in gaps]
    overlap=[float(np.minimum(a/a.sum(),b/b.sum()).sum()) for a,b in zip(hist,hist[1:])]
    total=np.sum(hist,axis=0); occupied=np.flatnonzero(total)
    missing=[int(i) for i in range(int(occupied[0]),int(occupied[-1])+1) if total[i]<20]
    return {'raw_counts_per_window':counts,'adjacent_gap_histogram_overlap':overlap,
            'internal_underpopulated_raw_bins':missing,'coverage_gate_passed':not missing and min(overlap)>=0.03,
            'note':'Heuristic 40-bin raw coverage and >=0.03 neighbour overlap; not effective sample size or proof of convergence.'}


def validate_replicas(items, leg, temperature, fingerprint, diagnostic=False):
    paths=[str(Path(d).resolve()) for d,_,_ in items]
    if len(set(paths))!=len(paths): raise ValueError('Duplicate replica directories do not provide independent replicas.')
    seeds=[s.get('seed') for _,_,s in items]
    eqseeds=[s.get('equilibration_seed') for _,_,s in items]
    starts=[s.get('start_geometry_sha256') for _,_,s in items]
    if len(set(seeds))!=len(seeds): raise ValueError('Independent replicas require different sampling seeds.')
    if not diagnostic and (len(items)<3 or len(set(eqseeds))!=len(items) or len(set(starts))!=len(items)):
        raise ValueError('Need >=3 distinct equilibration seeds and starting geometries.')
    for d,r,s in items:
        if s.get('smoke_only') or not s.get('complete'): raise ValueError(f'{d}: incomplete/smoke records cannot be fitted.')
        if s.get('leg')!=str(leg) or s.get('model_fingerprint')!=fingerprint or abs(s.get('temperature_K',-1)-temperature)>1e-6:
            raise ValueError(f'{d}: incompatible leg/model/temperature.')
        if len(r)!=len(s['windows']): raise ValueError(f'{d}: record/window mismatch.')
        validate_schedule(s['windows'])
        for w,lam in zip(r,s['windows']):
            if not np.allclose(w.lambda_values,[lam,1-lam]): raise ValueError(f'{d}: recorded lambdas differ from summary.')
            if len(w.samples)!=s['prod_steps']//s['sample_interval']: raise ValueError(f'{d}: truncated window.')
        if not diagnostic and (len(r)<41 or s.get('production_ps_per_window',0)<10): raise ValueError(f'{d}: insufficient protocol duration/windows.')
        diag=record_diagnostics(r)
        if not diagnostic and not diag['coverage_gate_passed']: raise ValueError(f'{d}: raw gap coverage/overlap gate failed; inspect sampling_diagnostics.json.')


def fitted_profile_issues(analysis):
    curves=analysis.get('profile',{}).get('state_free_energies_kcal_mol',{})
    issues=[]
    if not curves: return ['Native fit returned no state profiles.']
    lengths={len(v) for v in curves.values()}
    if len(lengths)!=1: return ['Native fitted profile lengths differ.']
    valid=[i for i in range(next(iter(lengths))) if all(v[i] is not None and np.isfinite(v[i]) for v in curves.values())]
    if len(valid)<3: issues.append('Fewer than three jointly resolved fitted-profile bins.')
    elif valid!=list(range(valid[0],valid[-1]+1)): issues.append('Internal unresolved fitted-profile bins.')
    coverage=analysis.get('gap_coverage') or {}
    if coverage.get('truncated_basins'): issues.append('Native fit flags a truncated reactant/product basin.')
    return issues
