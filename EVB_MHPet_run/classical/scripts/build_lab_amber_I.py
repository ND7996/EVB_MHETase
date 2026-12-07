#!/usr/bin/env python3
"""PROVISIONAL INTERMEDIATE (I) variant of build_lab_amber_candidate.py: builds state I from STM.lib + relay_path_candidate.pdb (option A: HIP486).
The original is untouched. Not a validated TI2.

Embed supplied lab residue terms in a separate Amber14SB endpoint candidate.

No OPLS/Psi4 endpoint System is reused. Custom types are per-atom namespaced.
Internal lab bonded forces are copied from audited component Systems exactly;
peptide-crossing terms use Amber14SB backbone classes and are reported separately.
This builds classical candidates, not a calibrated EVB model.
"""
import argparse
import os
import copy
import itertools
import io
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import networkx as nx
import numpy as np
import openmm as mm
from openmm import app,unit
from parmed.amber import AmberOFFLibrary

ROOT=Path(__file__).resolve().parents[1]
INPUTS=Path(os.environ['MHPET_INPUT_DIR']) if os.environ.get('MHPET_INPUT_DIR') else ROOT/'inputs/coordinates'   # per-structure override (Pedro variants): MHPET_INPUT_DIR
ANCHORS={'N','H','CA','HA','CB','HB2','HB3','C','O'}
STM_ROLE={'C5':'CB','H10':'HB2','H11':'HB3'}   # the STM library names the Ser side-chain carbon/hydrogens C5/H10/H11; Amber backbone classes call them CB/HB2/HB3


def role(name,unit_name):
    """Name of the Ser template atom a library atom plays in the backbone interface, or None for purely lab atoms."""
    if unit_name=='STP':return name if name in ANCHORS else None
    if unit_name=='STM':
        r=STM_ROLE.get(name,name);return r if r in ANCHORS else None
    return None


def mapped_topology(pdb,residue,unit_name):
    template_graph=nx.Graph()
    for atom in residue.atoms:
        template_graph.add_node(atom.name,element=atom.atomic_number,anchor=role(atom.name,unit_name))
    template_graph.add_edges_from((b.atom1.name,b.atom2.name) for b in residue.bonds)
    choices=[r for r in pdb.topology.residues() if (r.id=='183' and r.name=='SMT') or (unit_name=='TPA' and r.name=='TPA')]
    if unit_name=='TPA':choices=[r for r in choices if r.name=='TPA']
    if len(choices)!=1:raise ValueError(f'Expected one target {unit_name} residue, found {len(choices)}.')
    target=choices[0];atoms=list(target.atoms());ids={a.index for a in atoms};graph=nx.Graph()
    for a in atoms:graph.add_node(a.index,element=a.element.atomic_number,anchor=a.name if unit_name in ('STP','STM') and a.name in ANCHORS else None)
    for a,b in pdb.topology.bonds():
        if a.index in ids and b.index in ids:graph.add_edge(a.index,b.index)
    matcher=nx.algorithms.isomorphism.GraphMatcher(graph,template_graph,node_match=lambda a,b:a==b)
    matches=list(matcher.isomorphisms_iter())
    if not matches:raise ValueError('Structure/library atom graph does not match; no coordinate or charge patch guessed.')
    properties={a.name:(a.type,round(a.charge,6)) for a in residue.atoms}
    assignment=[properties[matches[0][i]] for i in sorted(ids)]
    if any([properties[m[i]] for i in sorted(ids)]!=assignment for m in matches[1:]):
        raise ValueError('Multiple graph maps assign different charges/types; explicit chemical atom map required.')
    names=matches[0];top=app.Topology();lookup={}
    for chain in pdb.topology.chains():
        new_chain=top.addChain(chain.id)
        for res in chain.residues():
            nr=top.addResidue(unit_name if res==target else res.name,new_chain,res.id,res.insertionCode)
            for atom in res.atoms():lookup[atom.index]=top.addAtom(names.get(atom.index,atom.name),atom.element,nr,atom.id)
    for a,b in pdb.topology.bonds():top.addBond(lookup[a.index],lookup[b.index])
    if pdb.topology.getPeriodicBoxVectors() is not None:top.setPeriodicBoxVectors(pdb.topology.getPeriodicBoxVectors())
    return top,{name:index for index,name in names.items()},len(matches)


def custom_xml(component_xml,component_system,residue,unit_name):
    source=ET.parse(component_xml).getroot();root=ET.Element('ForceField');types=ET.SubElement(root,'AtomTypes')
    template=ET.SubElement(ET.SubElement(root,'Residues'),'Residue',name=unit_name)
    base=app.ForceField('amber14/protein.ff14SB.xml');ser={a.name:a for a in base._templates['SER'].atoms}
    names=[]
    rawtypes={t.attrib['name']:t.attrib for t in source.find('AtomTypes')}
    for a in residue.atoms:
        typ=f'lab_{unit_name}_{a.name}';names.append(typ);raw=rawtypes[a.type]
        cls=base._atomTypes[ser[role(a.name,unit_name)].type].atomClass if role(a.name,unit_name) else typ
        ET.SubElement(types,'Type',name=typ,**{'class':cls,'mass':raw['mass'],'element':raw['element']})
        ET.SubElement(template,'Atom',name=a.name,type=typ,charge=str(a.charge))
    for bond in residue.bonds:ET.SubElement(template,'Bond',atomName1=bond.atom1.name,atomName2=bond.atom2.name)
    if unit_name in ('STP','STM'):
        for name in ('N','C'):ET.SubElement(template,'ExternalBond',atomName=name)
    bonds=ET.SubElement(root,'HarmonicBondForce');angles=ET.SubElement(root,'HarmonicAngleForce')
    for force in component_system.getForces():
        if isinstance(force,mm.HarmonicBondForce):
            for i in range(force.getNumBonds()):
                a,b,length,k=force.getBondParameters(i)
                ET.SubElement(bonds,'Bond',type1=names[a],type2=names[b],length=str(length.value_in_unit(unit.nanometer)),k='0')
        elif isinstance(force,mm.HarmonicAngleForce):
            for i in range(force.getNumAngles()):
                a,b,c,theta,k=force.getAngleParameters(i)
                ET.SubElement(angles,'Angle',type1=names[a],type2=names[b],type3=names[c],angle=str(theta.value_in_unit(unit.radian)),k='0')
    rawnb=source.find('NonbondedForce');nb=ET.SubElement(root,'NonbondedForce',**rawnb.attrib);ET.SubElement(nb,'UseAttributeFromResidue',name='charge')
    rawparams={a.attrib.get('type',a.attrib.get('class')):a.attrib for a in rawnb.findall('Atom')}
    for a,typ in zip(residue.atoms,names):
        v=rawparams[a.type];ET.SubElement(nb,'Atom',type=typ,sigma=v['sigma'],epsilon=v['epsilon'])
    return ET.tostring(root,encoding='unicode')


def interface_xml(residue,unit_name):
    root=ET.Element('ForceField')
    if unit_name not in ('STP','STM'):return ET.tostring(root,encoding='unicode'),{}
    base=app.ForceField('amber14/protein.ff14SB.xml');ser={a.name:a for a in base._templates['SER'].atoms}
    aliases={}
    for atom in residue.atoms:
        if role(atom.name,unit_name):aliases.setdefault(ser[role(atom.name,unit_name)].type,[]).append(f'lab_{unit_name}_{atom.name}')
    path=Path(app.__file__).parent/'data/amber14/protein.ff14SB.xml';source=ET.parse(path).getroot();counts={}
    # Amber14 uses explicit type labels, not only classes. Expand those exact
    # definitions for the backbone aliases; never change normal protein types.
    for tag in ('HarmonicBondForce','HarmonicAngleForce','PeriodicTorsionForce'):
        parent=source.find(tag);dest=ET.SubElement(root,tag,**parent.attrib);count=0
        for term in parent:
            keys=sorted((k for k in term.attrib if k.startswith('type')),key=lambda k:int(k[4:]))
            original=tuple(term.attrib[k] for k in keys)
            for values in itertools.product(*([t]+aliases.get(t,[]) for t in original)):
                if values==original:continue
                new=copy.deepcopy(term)
                for k,v in zip(keys,values):new.set(k,v)
                dest.append(new);count+=1
        counts[tag]=count
    return ET.tostring(root,encoding='unicode'),{'source':'OpenMM amber14/protein.ff14SB.xml','alias_atom_roles':sorted(ANCHORS),'expanded_definitions':counts}


def add_exact_local_forces(system,component,indices):
    local=set(indices);zeroed={};copied={}
    for force in system.getForces():
        count=0
        if isinstance(force,mm.HarmonicBondForce):
            for n in range(force.getNumBonds()):
                a,b,r,k=force.getBondParameters(n)
                if {a,b}<=local:force.setBondParameters(n,a,b,r,0*k);count+=1
        elif isinstance(force,mm.HarmonicAngleForce):
            for n in range(force.getNumAngles()):
                a,b,c,t,k=force.getAngleParameters(n)
                if {a,b,c}<=local:force.setAngleParameters(n,a,b,c,t,0*k);count+=1
        elif isinstance(force,mm.PeriodicTorsionForce):
            for n in range(force.getNumTorsions()):
                a,b,c,d,period,phase,k=force.getTorsionParameters(n)
                if {a,b,c,d}<=local:force.setTorsionParameters(n,a,b,c,d,period,phase,0*k);count+=1
        if count:zeroed[type(force).__name__]=count
    for force in component.getForces():
        if isinstance(force,mm.HarmonicBondForce):
            f=mm.HarmonicBondForce()
            for n in range(force.getNumBonds()):
                a,b,r,k=force.getBondParameters(n);f.addBond(indices[a],indices[b],r,k)
            count=f.getNumBonds()
        elif isinstance(force,mm.HarmonicAngleForce):
            f=mm.HarmonicAngleForce()
            for n in range(force.getNumAngles()):
                a,b,c,t,k=force.getAngleParameters(n);f.addAngle(indices[a],indices[b],indices[c],t,k)
            count=f.getNumAngles()
        elif isinstance(force,mm.PeriodicTorsionForce):
            f=mm.PeriodicTorsionForce()
            for n in range(force.getNumTorsions()):
                a,b,c,d,period,phase,k=force.getTorsionParameters(n);f.addTorsion(indices[a],indices[b],indices[c],indices[d],period,phase,k)
            count=f.getNumTorsions()
        elif isinstance(force,mm.NonbondedForce):continue
        else:raise ValueError('Unhandled component force: '+type(force).__name__)
        f.setName('Supplied_lab_internal_'+type(force).__name__);system.addForce(f);copied[type(force).__name__]=count
    return {'zeroed_preliminary_internal_terms':zeroed,'copied_exact_lab_terms':copied}


PATCH_REPORT={}


def patch_path_bonds(pdb):
    """relay_path_candidate.pdb has NO intra-residue bonds for residue 183. Take R's SMT183 bonds by atom name (same names) and add the two bonds
    that define the tetrahedral intermediate: C1-OH and OH-HH (the former water oxygen/hydrogen carried as OH/HH in the path file)."""
    R=app.PDBFile(str(INPUTS/'mhetase_P3_reactant_endpoint.pdb'))
    rres=[r for r in R.topology.residues() if r.id=='183' and r.name=='SMT'][0];rids={a.index for a in rres.atoms()}
    rb={frozenset((a.name,b.name)) for a,b in R.topology.bonds() if a.index in rids and b.index in rids}
    pres=[r for r in pdb.topology.residues() if r.id=='183' and r.name=='SMT'][0];byname={a.name:a for a in pres.atoms()}
    existing={frozenset((a.name,b.name)) for a,b in pdb.topology.bonds() if a.residue is pres and b.residue is pres}
    add=(rb|{frozenset(('C1','OH')),frozenset(('OH','HH'))})-existing
    for pair in add:
        a,b=tuple(pair);pdb.topology.addBond(byname[a],byname[b])
    # missing peptide bonds (previous C -> next N, < 0.2 nm) anywhere in the chain, e.g. around the non-standard residue
    pos=np.array(pdb.positions.value_in_unit(unit.nanometer));have={frozenset((a.index,b.index)) for a,b in pdb.topology.bonds()};peptide=[]
    for chain in pdb.topology.chains():
        rs=list(chain.residues())
        for p,q in zip(rs[:-1],rs[1:]):
            C=[a for a in p.atoms() if a.name=='C'];N=[a for a in q.atoms() if a.name=='N']
            if C and N and frozenset((C[0].index,N[0].index)) not in have and np.linalg.norm(pos[C[0].index]-pos[N[0].index])<0.25:
                pdb.topology.addBond(C[0],N[0]);peptide.append((p.name+p.id,q.name+q.id))
    PATCH_REPORT['added_peptide_bonds']=peptide;PATCH_REPORT['added_residue183_bonds']=sorted(tuple(sorted(x)) for x in add)
    return len(add)


def build(state,template_dir,out):
    name={'R':'STP','I':'STM','P':'TPA'}[state];lib=AmberOFFLibrary.parse(str(ROOT/(name+'.lib')))[name]
    source=INPUTS/{'R':'mhetase_P3_reactant_endpoint.pdb','I':'relay_path_candidate.pdb','P':'mhetase_P3_product_endpoint_candidate.pdb'}[state]
    if state=='I' and os.environ.get('MHPET_I_SOURCE'):source=Path(os.environ['MHPET_I_SOURCE'])   # path snapshot re-expressed in R's frame (scripts/make_I_in_R_frame.py)
    pdb=app.PDBFile(str(source))
    if state=='I':patch_path_bonds(pdb)
    top,mapping,symmetries=mapped_topology(pdb,lib,name)
    component=mm.XmlSerializer.deserialize((template_dir/name/'internal_template_system.xml').read_text())
    text=custom_xml(template_dir/name/'lab_template.ffxml',component,lib,name)
    interface,interface_report=interface_xml(lib,name)
    ff=app.ForceField(io.StringIO(text),'amber14/protein.ff14SB.xml','amber14/tip3p.xml',io.StringIO(interface))
    system=ff.createSystem(top,nonbondedMethod=app.NoCutoff,constraints=None,rigidWater=False,removeCMMotion=False)
    indices=[mapping[a.name] for a in lib.atoms];terms=add_exact_local_forces(system,component,indices)
    nb=next(f for f in system.getForces() if isinstance(f,mm.NonbondedForce));localnb=next(f for f in component.getForces() if isinstance(f,mm.NonbondedForce))
    for i,g in enumerate(indices):
        actual=nb.getParticleParameters(g);expected=localnb.getParticleParameters(i)
        if not np.allclose([v._value for v in actual],[v._value for v in expected],atol=1e-12,rtol=0):raise ValueError('Embedded nonbonded parameter mismatch.')
    expected={tuple(sorted((indices[a],indices[b]))):[v._value for v in (q,s,e)] for a,b,q,s,e in (localnb.getExceptionParameters(i) for i in range(localnb.getNumExceptions()))}
    actual={tuple(sorted((a,b))):[v._value for v in (q,s,e)] for a,b,q,s,e in (nb.getExceptionParameters(i) for i in range(nb.getNumExceptions())) if a in set(indices) and b in set(indices)}
    if expected.keys()!=actual.keys() or any(not np.allclose(expected[k],actual[k],atol=1e-12,rtol=0) for k in expected):raise ValueError('Internal exclusions/1-4 terms differ.')
    dest=out/state;dest.mkdir(parents=True);(dest/'lab_residue.ffxml').write_text(text);(dest/'backbone_interface.ffxml').write_text(interface)
    with (dest/'renamed_dry.pdb').open('w') as handle:app.PDBFile.writeFile(top,pdb.positions,handle,keepIds=True)
    (dest/'dry_system.xml').write_text(mm.XmlSerializer.serialize(system))
    q=sum(nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(system.getNumParticles()))
    cross=[]
    for f in system.getForces():
        if isinstance(f,mm.HarmonicBondForce):
            for i in range(f.getNumBonds()):
                a,b,length,k=f.getBondParameters(i)
                if (a in set(indices)) != (b in set(indices)):cross.append({'indices':[a,b],'length_nm':length.value_in_unit(unit.nanometer),'k_kj_mol_nm2':k.value_in_unit(unit.kilojoule_per_mole/unit.nanometer**2)})
    expected_cross=sum(1 for a,b in top.bonds() if (a.index in set(indices))!=(b.index in set(indices)))
    if len(cross)!=expected_cross or any(b['k_kj_mol_nm2']<=0 for b in cross):raise ValueError('Missing or zero peptide boundary bond forces.')
    graph_bonds={tuple(sorted((a.index,b.index))) for a,b in top.bonds()}
    active_bonds=[tuple(sorted((a,b))) for f in system.getForces() if isinstance(f,mm.HarmonicBondForce) for a,b,r,k in (f.getBondParameters(i) for i in range(f.getNumBonds())) if k._value!=0]
    if len(active_bonds)!=len(graph_bonds) or set(active_bonds)!=graph_bonds:raise ValueError('Active bond forces do not match every structure bond exactly once.')
    all_bonds=len(active_bonds)
    neighbors={a.index:set() for a in top.atoms()}
    for a,b in graph_bonds:neighbors[a].add(b);neighbors[b].add(a)
    graph_angles={(i,j,k) for j,ns in neighbors.items() for i,k in itertools.combinations(sorted(ns),2)}
    active_angles=[(min(a,c),b,max(a,c)) for f in system.getForces() if isinstance(f,mm.HarmonicAngleForce) for a,b,c,t,k in (f.getAngleParameters(i) for i in range(f.getNumAngles())) if k._value!=0]
    if len(active_angles)!=len(graph_angles) or set(active_angles)!=graph_angles:raise ValueError('Active angle forces do not match every structure angle exactly once.')
    return {'state':state,'particles':system.getNumParticles(),'dry_charge_e':q,'custom_residue':name,
        'library_to_particle_index':mapping,'equivalent_graph_maps':symmetries,'internal_nonbonded_and_14_verified':True,
        'lab_internal_terms':terms,'peptide_boundary_bonds':cross,'interface_parameters':interface_report,'bond_force_count':all_bonds,'angle_force_count':len(active_angles),
        'scope':'Classical dry Amber14SB + supplied lab internal-term candidate. Interface, solvation, forces and EVB still require validation.'}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--template-dir',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True)
    args=p.parse_args()
    if args.output_dir.exists():raise FileExistsError('Use a new output directory.')
    args.output_dir.mkdir(parents=True)
    data={s:build(s,args.template_dir,args.output_dir) for s in ('I',)}
    (args.output_dir/'assembly_audit.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))
