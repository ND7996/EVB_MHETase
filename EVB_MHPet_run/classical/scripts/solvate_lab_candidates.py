#!/usr/bin/env python3
"""Create common neutral TIP3P/Na solvent around audited lab Amber R/P states.

Uses supplied lab internal terms, Amber14SB protein/interface terms and Amber
TIP3P with Lorentz-Berthelot mixing. No old OPLS or Psi4 System is imported.
"""
import argparse
import gzip
import json
from pathlib import Path
import random

import numpy as np
import openmm as mm
from openmm import app,unit
from parmed.amber import AmberOFFLibrary
from build_lab_amber_candidate import ROOT,add_exact_local_forces


def reference_lookup(pdb,state):
    return {(state,a.residue.chain.id,int(a.residue.id),a.name):a.index for a in pdb.topology.atoms()}


def prepare(dry_dir,template_dir,out,seed=7001):
    if out.exists():raise FileExistsError('Use a new output directory.')
    out.mkdir(parents=True)
    pdb={s:app.PDBFile(str(dry_dir/s/'renamed_dry.pdb')) for s in ('R','P')}
    dry_report=json.loads((dry_dir/'assembly_audit.json').read_text());n=pdb['R'].topology.getNumAtoms()
    if n!=pdb['P'].topology.getNumAtoms():raise ValueError('Unequal R/P dry particle counts.')
    ff={s:app.ForceField(str(dry_dir/s/'lab_residue.ffxml'),'amber14/protein.ff14SB.xml','amber14/tip3p.xml',str(dry_dir/s/'backbone_interface.ffxml')) for s in ('R','P')}
    # The original atom names establish the pre-rename index mapping.
    originals={s:app.PDBFile(str(ROOT/'inputs/coordinates'/('mhetase_P3_reactant_endpoint.pdb' if s=='R' else 'mhetase_P3_product_endpoint_candidate.pdb'))) for s in ('R','P')}
    refs={s:reference_lookup(originals[s],s) for s in ('R','P')}
    raw=json.loads(gzip.decompress((ROOT/'inputs/coordinates/mhetase_P3_R_to_P_mapping.json.gz').read_bytes()))
    pairs=[(refs['R'][tuple(a)],refs['P'][tuple(b)]) for a,b in raw['pairs']]
    if len(pairs)!=n or len({i for i,j in pairs})!=n or len({j for i,j in pairs})!=n:raise ValueError('Dry map is not one-to-one and complete.')
    random.seed(seed);r=app.Modeller(pdb['R'].topology,pdb['R'].positions)
    box_record=json.loads((ROOT/'inputs/coordinates/box_vectors.json').read_text())
    box=tuple(mm.Vec3(*v) for v in box_record['vectors_nm'])*unit.nanometer
    r.addSolvent(ff['R'],model='tip3p',boxVectors=box,neutralize=True,ionicStrength=0*unit.molar)
    if not np.allclose(r.positions.value_in_unit(unit.nanometer)[:n],pdb['R'].positions.value_in_unit(unit.nanometer),atol=1e-10):raise ValueError('Solvation moved/replaced original mapped solute particles.')
    solvent=app.Modeller(r.topology,r.positions);solvent.delete(list(solvent.topology.atoms())[:n])
    p=app.Modeller(pdb['P'].topology,pdb['P'].positions);p.add(solvent.topology,solvent.positions);p.topology.setPeriodicBoxVectors(r.topology.getPeriodicBoxVectors())
    if r.topology.getNumAtoms()!=p.topology.getNumAtoms():raise ValueError('Unequal solvated particle counts.')
    total=r.topology.getNumAtoms();pairs.extend((i,i) for i in range(n,total))
    systems={};reports={};models={'R':r,'P':p}
    for state,name in [('R','STP'),('P','TPA')]:
        model=models[state];system=ff[state].createSystem(model.topology,nonbondedMethod=app.PME,nonbondedCutoff=1*unit.nanometer,constraints=None,rigidWater=False,removeCMMotion=False,ewaldErrorTolerance=1e-4)
        lib=AmberOFFLibrary.parse(str(ROOT/(name+'.lib')))[name];indices=[dry_report[state]['library_to_particle_index'][a.name] for a in lib.atoms]
        component=mm.XmlSerializer.deserialize((template_dir/name/'internal_template_system.xml').read_text())
        terms=add_exact_local_forces(system,component,indices);systems[state]=system
        nb=next(f for f in system.getForces() if isinstance(f,mm.NonbondedForce))
        q=sum(nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(total))
        if abs(q)>1e-4:raise ValueError(f'{state} not neutral: {q}')
        reports[state]={'particles':total,'charge_e':q,'local_terms':terms,'nonbonded_method':'PME','cutoff_nm':1.0,'constraints':0,'water':'flexible TIP3P; start with conservative timestep','ions':[res.name for res in model.topology.residues() if res.name in ('Na+','NA','CL','Cl-')]}
    mass_changes=[]
    atoms={s:list(models[s].topology.atoms()) for s in ('R','P')}
    for i,j in pairs:
        if atoms['R'][i].element!=atoms['P'][j].element:raise ValueError('Mapped element mismatch.')
        a=systems['R'].getParticleMass(i);b=systems['P'].getParticleMass(j);delta=abs((a-b).value_in_unit(unit.dalton))
        if delta>.01:raise ValueError('Mapped masses differ beyond source rounding.')
        if delta>1e-10:
            mass_changes.append({'R_index':i,'P_index':j,'original_R_mass_da':a.value_in_unit(unit.dalton),'original_P_mass_da':b.value_in_unit(unit.dalton)})
            systems['P'].setParticleMass(j,a)
    if not np.array_equal(r.positions.value_in_unit(unit.nanometer)[n:],p.positions.value_in_unit(unit.nanometer)[n:]):raise ValueError('Solvent coordinates not shared.')
    for state in ('R','P'):
        dest=out/state;dest.mkdir()
        (dest/'system.xml.gz').write_bytes(gzip.compress(mm.XmlSerializer.serialize(systems[state]).encode()))
        with (dest/'start.pdb').open('w') as handle:app.PDBFile.writeFile(models[state].topology,models[state].positions,handle,keepIds=True)
        with (dest/'start.cif').open('w') as handle:app.PDBxFile.writeFile(models[state].topology,models[state].positions,handle,keepIds=True)
    (out/'R_to_P_indices.json.gz').write_bytes(gzip.compress(json.dumps({'schema':'lab_R_to_P_particle_indices_v1','pairs':pairs}).encode()))
    report={'schema':'mhetase_lab_amber_shared_solvent_v1','source':'New lab Gaussian/Amber units + OpenMM Amber14SB/TIP3P','states':reports,'dry_particles':n,'mapped_pairs':len(pairs),'shared_solvent_coordinates':True,'mass_rounding_alignment_to_R':mass_changes,'seed':seed,'physical_EVB_ready':False,'limitations':['Classical endpoint candidates; no calibrated reactive EVB coupling or validated His-relay path.','Backbone interface uses explicit Amber14SB aliases; internal lab bonded/nonbonded terms retained.','No minimization/dynamics has been performed by this preparation script.']}
    (out/'solvation_audit.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--dry-dir',type=Path,required=True);p.add_argument('--template-dir',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True)
    a=p.parse_args();prepare(a.dry_dir,a.template_dir,a.output_dir)
