#!/usr/bin/env python3
"""Audit the newly supplied lab Gaussian/Amber inputs and test isolated templates.

These checks do not merge the lab parameters into the older OPLS/Psi4 systems,
fit an EVB barrier, or validate protein/ligand boundary interactions.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re

ROOT=Path(__file__).resolve().parents[1]
CASES={'STP':'01_STPA','STM':'02_STM','TPA':'03_TPA'}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(path):
    text=(gzip.decompress(path.read_bytes()).decode(errors='replace') if path.suffix=='.gz' else path.read_text(errors='replace'))
    counts=re.findall(r'NAtoms=\s*(\d+)',text)
    states=re.findall(r'Charge =\s*(-?\d+) Multiplicity =\s*(\d+)',text)
    blocks=list(re.finditer(r'(?ms)^\s*ESP charges:\s*\n(.*?)(?=^\s*Sum of ESP charges)',text))
    charges=[]
    if blocks:
        for row in blocks[-1].group(1).splitlines():
            m=re.match(r'^\s*(\d+)\s+([A-Z][a-z]?)\s+([-+\d.DEde]+)\s*$',row)
            if m:charges.append({'index':int(m[1]),'element':m[2],'charge_e':float(m[3].replace('D','E'))})
    route=re.search(r'(?s)#P.*?(?=\n\s*-{5})',text)
    return {'file':path.name,'sha256':sha(path),'normal_termination':'Normal termination of Gaussian' in text,
        'error_termination':'Error termination' in text,'optimization_completed':'Optimization completed.' in text,
        'atoms':int(counts[-1]) if counts else None,'charge_e':int(states[-1][0]) if states else None,
        'multiplicity':int(states[-1][1]) if states else None,'route':' '.join(route.group().split()) if route else None,
        'charge_method':'Gaussian Merz-Kollman ESP (Pop=MK)' if 'Pop=MK' in text else 'not identified',
        'ESP_atom_count':len(charges),'ESP_sum_e':sum(q['charge_e'] for q in charges) if charges else None,
        'RESP_fit_provenance_present':False}


def audit(root=ROOT):
    from parmed.amber import AmberOFFLibrary,AmberParameterSet
    report={'schema':'mhetase_lab_gaussian_amber_audit_v1','scope':'New lab files only; old OPLS/Psi4 endpoints are separate parameter sets.',
        'states':{},'source_hashes':{},'chemical_state_notes':[
            'STP25atoms charge−1 matches an acyl-enzyme residue candidate, plus a separate attacking water.',
            'STM27atoms charge−2 has tetrahedral connectivity. An intermediate needs a charge-balanced His/Asp proton microstate; HIP is one candidate, while Pinto SI also describes Asp protonation. No full I state is validated.',
            'TPA17atoms charge−1 is a monoanionic product candidate; the regenerated Ser must also be represented.',
            'The PDB acyl residue is named SMT but has25atoms; the newly supplied SMT.lib unit has27atoms and must not be substituted by name alone.',
            'Local Ser183/His486/Asp450 correspond to paper Ser225/His528/Asp492.'],
        'limitations':[
            'Pop=MK logs prove ESP fitting, not a documented subsequent RESP fit. Supplied .lib charges are retained as supplied.',
            'STP/STM are peptide-linked library units. Isolated template checks omit external peptide partners and are not complete capped-molecule simulations.',
            'Uppercase atom-type labels overlap standard protein Amber types; loading frcmod globally can change protein terms. Full enzyme assembly must namespace or otherwise scope the custom terms.',
            'TPA.lib has head/tail connection markers despite being a standalone ligand; those must not create peptide links.',
            'No reference-calibrated EVB coupling/offset or validated reaction-path model follows from these endpoint files.']}
    for state,stem in CASES.items():
        lib_path=root/(state+'.lib');param_path=root/(state+'.frcmod')
        lib=AmberOFFLibrary.parse(str(lib_path));res=lib[state];params=AmberParameterSet(str(param_path))
        q=sum(a.charge for a in res.atoms)
        opt=gaussian(root/(stem+'.log.gz'));esp=gaussian(root/(stem+'.charges.log.gz'))
        xyz=root/(stem+'.opt.xyz');nxyz=int(xyz.read_text().splitlines()[0])
        report['states'][state]={'library':lib_path.name,'frcmod':param_path.name,'atoms':len(res.atoms),'bonds':len(res.bonds),
            'charge_e':q,'atom_names':[a.name for a in res.atoms],'atom_types':sorted({a.type for a in res.atoms}),
            'head':res.head.name if res.head else None,'tail':res.tail.name if res.tail else None,
            'optimization':opt,'charge_job':esp,'xtb_xyz_atoms':nxyz,'xtb_xyz_header':xyz.read_text().splitlines()[1],
            'quantum_library_count_difference':opt['atoms']-len(res.atoms),'atom_type_parameter_count':len(params.atom_types),
            'bond_parameter_entries':len(params.bond_types),'periodic_torsion_entries':len(params.dihedral_types),
            'periodic_improper_entries':len(params.improper_periodic_types),
            'Gaussian_and_xyz_same_atom_count':nxyz==opt['atoms']}
        if not(opt['normal_termination'] and opt['optimization_completed'] and esp['normal_termination']):
            raise ValueError(f'{state}: unsuccessful Gaussian optimization/charge job.')
        if esp['ESP_atom_count']!=esp['atoms'] or abs(esp['ESP_sum_e']-esp['charge_e'])>1e-3:
            raise ValueError(f'{state}: Gaussian ESP counts/charge mismatch.')
        if abs(q-round(q))>1e-4:raise ValueError(f'{state}: noninteger library charge.')
        for path in [lib_path,param_path,root/(stem+'.log.gz'),root/(stem+'.charges.log.gz'),xyz]:
            report['source_hashes'][path.name]=sha(path)
    report['quantum_jobs_passed']=True
    report['whole_enzyme_system_built_from_new_lab_files']=False
    report['physical_EVB_model_validated']=False
    return report


def isolated_templates(root,out):
    import numpy as np
    import openmm as mm
    from openmm import app,unit
    from parmed.amber import AmberOFFLibrary,AmberParameterSet
    from parmed.openmm import OpenMMParameterSet
    report={}
    for state in CASES:
        dest=out/state;dest.mkdir(parents=True)
        residue=AmberOFFLibrary.parse(str(root/(state+'.lib')))[state]
        # Static internal-term test only: no peptide partners or new cap charges invented.
        residue.head=None;residue.tail=None
        params=AmberParameterSet(str(root/(state+'.frcmod')));params.residues[state]=residue
        converted=OpenMMParameterSet.from_parameterset(params)
        xml=dest/'lab_template.ffxml';converted.write(str(xml))
        structure=residue.to_structure();pdb=dest/'library_coordinates.pdb'
        with pdb.open('w') as handle:app.PDBFile.writeFile(structure.topology,structure.positions,handle)
        ff=app.ForceField(str(xml));coords=app.PDBFile(str(pdb))
        system=ff.createSystem(coords.topology,nonbondedMethod=app.NoCutoff,constraints=None,rigidWater=False,removeCMMotion=False)
        integrator=mm.VerletIntegrator(.0001);context=mm.Context(system,integrator,mm.Platform.getPlatformByName('Reference'))
        context.setPositions(coords.positions);result=context.getState(getEnergy=True,getForces=True)
        energy=result.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        forces=np.asarray(result.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole/unit.nanometer))
        if not np.isfinite(energy) or not np.isfinite(forces).all():raise ValueError(f'{state}: nonfinite static check.')
        (dest/'internal_template_system.xml').write_text(mm.XmlSerializer.serialize(system))
        report[state]={'particles':system.getNumParticles(),'potential_energy_kj_mol':energy,
            'max_force_kj_mol_nm':float(np.linalg.norm(forces,axis=1).max()),'finite':True,
            'scope':'Internal isolated-library parameter coverage/energy check; external peptide terms absent; no MD or physical validation.'}
        del context,integrator
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=['audit','templates'],default='audit')
    p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--output-dir',type=Path,default=ROOT/'runs/lab_gaussian_setup')
    args=p.parse_args();data=audit(args.root)
    if args.mode=='templates':
        if args.output_dir.exists():raise FileExistsError('Use a new output directory; existing outputs are preserved.')
        args.output_dir.mkdir(parents=True)
        data['isolated_template_checks']=isolated_templates(args.root,args.output_dir)
        (args.output_dir/'lab_setup_audit.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps(data,indent=2))
