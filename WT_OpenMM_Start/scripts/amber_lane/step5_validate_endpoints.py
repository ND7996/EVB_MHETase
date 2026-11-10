#!/usr/bin/env python3
"""Validate endpoint identities and compare cross-geometries with explicit mapping.

Standalone classical cross-state energies are diagnostic, not reaction free energies.
"""
from pathlib import Path
import argparse
import gzip
import io
import json
import sys
import numpy as np
import openmm as mm
from openmm import app,unit as u
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from run_wt_short import read_bytes,atom_keys,write_json,ROOT,audit_endpoint


def mapped_positions(positions, source_keys, target_keys, mapping):
    """Place each source atom at its mapped target index, never raw-index compare."""
    source={tuple(key):i for i,key in enumerate(source_keys)}
    target={tuple(key):i for i,key in enumerate(target_keys)}
    if len(source)!=len(source_keys) or len(target)!=len(target_keys):raise ValueError('Duplicate endpoint atom identities.')
    if len(mapping)!=len(source) or set(mapping)!=set(source) or set(mapping.values())!=set(target) or len(set(mapping.values()))!=len(mapping):
        raise ValueError('Cross-state coordinate map is not a full bijection.')
    xyz=np.asarray(positions,dtype=float)
    if xyz.shape!=(len(source),3) or not np.isfinite(xyz).all():raise ValueError('Invalid source coordinates.')
    out=np.empty((len(target),3))
    for a,b in mapping.items():out[target[b]]=xyz[source[a]]
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('r_pdb','p_pdb','r_system','p_system','mapping'):p.add_argument(key,type=Path)
    p.add_argument('--output',type=Path,default=ROOT/'runs/evb_endpoint_checks.json')
    args=p.parse_args()
    pdb={s:app.PDBFile(io.StringIO(read_bytes(getattr(args,s.lower()+'_pdb')).decode())) for s in 'RP'}
    systems={s:mm.XmlSerializer.deserialize(read_bytes(getattr(args,s.lower()+'_system')).decode()) for s in 'RP'}
    norm=lambda a:(str(a[0]),str(a[1]),str(a[2]),str(a[3]))
    pairs=json.loads(read_bytes(args.mapping))['pairs'];mapping={norm(a):norm(b) for a,b in pairs}
    if len(mapping)!=len(pairs):raise ValueError('Duplicate mapping sources.')
    keys={s:atom_keys(pdb[s],s) for s in 'RP'}
    xyz={s:np.asarray(pdb[s].positions.value_in_unit(u.nanometer)) for s in 'RP'}
    cross={('R','P'):mapped_positions(xyz['P'],keys['P'],keys['R'],{b:a for a,b in mapping.items()}),
           ('P','R'):mapped_positions(xyz['R'],keys['R'],keys['P'],mapping)}
    static={};masses={}
    for st in 'RP':static[st],masses[st],_=audit_endpoint(systems[st],pdb[st],st)
    lookups={st:{key:i for i,key in enumerate(keys[st])} for st in 'RP'}
    if any(abs(masses['R'][lookups['R'][a]]-masses['P'][lookups['P'][b]])>1e-6 for a,b in mapping.items()):
        raise ValueError('Mapped masses disagree.')
    if not np.allclose(static['R']['periodic_box_nm'],static['P']['periodic_box_nm']):raise ValueError('Endpoint boxes differ.')
    report={'static_audits':static,'mapped_masses_match':True,'schema':'mhetase_mapped_endpoint_comparison_v2','complete_bijection':True,'evaluations':{},
            'note':'Cross-geometries are explicitly reordered. Classical diagnostic energies are not EVB energies or reaction free energies.'}
    for s in 'RP':
        if systems[s].getNumParticles()!=len(keys[s]):raise ValueError('System/PDB particle mismatch.')
        for geometry in 'RP':
            integ=mm.VerletIntegrator(.00025)
            ctx=mm.Context(systems[s],integ,mm.Platform.getPlatformByName('CPU'),{'Threads':'2'})
            ctx.setPositions((xyz[s] if geometry==s else cross[s,geometry])*u.nanometer)
            state=ctx.getState(getEnergy=True,getForces=True)
            e=float(state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole))
            f=np.asarray(state.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole/u.nanometer))
            if not np.isfinite(e) or not np.isfinite(f).all():raise RuntimeError('Nonfinite mapped endpoint diagnostic.')
            report['evaluations'][f'{s}_at_{geometry}']={'energy_kj_mol':e,'max_force_kj_mol_nm':float(np.linalg.norm(f,axis=1).max())}
            del ctx,integ
    write_json(args.output,report)
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
