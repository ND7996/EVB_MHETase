"""Static audit of mapped TPA input geometry; never invokes QM or OpenMM forces."""
from pathlib import Path
import json, math
import openmm
from openmm import app, unit
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT=Path(r'D:\MHETase')
DATA=ROOT/'mhetase_openmm_inputs'
MAP=DATA/'tpa_product_parameterization_input.json'
GJF=DATA/'TPA_parameterization_P3_geometry'/'TPA_product_P3_geometry_RHF_RESP.gjf'
SDFS=[DATA/'tpa_product_O3_negative_3D.sdf',DATA/'tpa_product_O4_negative_3D.sdf']
P3=ROOT/'mhetase_P3_product_endpoint_candidate.pdb'
FULL=ROOT/'mhetase_product_geometry_candidate.pdb'
OUT=DATA/'tpa_resp_geometry_mapping_audit.json'

def centroid(points):
    return tuple(sum(p[k] for p in points)/len(points) for k in range(3))
def aligned_delta(a,b):
    ca,cb=centroid(a),centroid(b)
    ds=[math.sqrt(sum(((x[k]-ca[k])-(y[k]-cb[k]))**2 for k in range(3))) for x,y in zip(a,b)]
    return math.sqrt(sum(d*d for d in ds)/len(ds)),max(ds)
def pdb_fragment(path,names):
    pdb=app.PDBFile(str(path)); found={}
    for atom in pdb.topology.atoms():
        if str(atom.residue.chain.id)=='Z' and int(atom.residue.id)==1:
            name=atom.name.strip()
            if name in found: raise ValueError(f'Duplicate atom {name} in {path}')
            found[name]=tuple(float(v) for v in pdb.positions[atom.index].value_in_unit(unit.angstrom))
    if set(found)!=set(names): raise ValueError(f'{path}: mapped residue atom names differ')
    return [found[n] for n in names]
def read_gjf():
    lines=GJF.read_text(encoding='utf-8').splitlines()
    if '--Link1--' not in lines or sum(x.strip()=='-1 1' for x in lines)!=1: raise ValueError('GJF Link1/charge record incomplete')
    i=next(i for i,x in enumerate(lines) if x.strip()=='-1 1')+1
    elems=[]; xyz=[]
    for line in lines[i:]:
        parts=line.split()
        if len(parts)!=4: break
        elems.append(parts[0].title()); xyz.append(tuple(float(v) for v in parts[1:]))
    text='\n'.join(lines)
    if '#p B3LYP/6-31+G(d) Opt=' not in text or '#p HF/6-31G(d,p) Geom=AllCheck Guess=Read Pop=MK' not in text:
        raise ValueError('GJF does not contain the declared geometry/ESP route')
    return elems,xyz
def audit_sdf(path, form, atom_records, expected_bonds):
    mol=Chem.SDMolSupplier(str(path),removeHs=False)[0]
    if mol is None: raise ValueError(f'RDKit could not parse {path}')
    names=[a['name'] for a in atom_records]
    if mol.GetNumAtoms()!=17 or [a.GetSymbol() for a in mol.GetAtoms()]!=[a['element'] for a in atom_records]:
        raise ValueError(f'{path}: atom count or element order mismatch')
    if Chem.GetFormalCharge(mol)!=-1: raise ValueError(f'{path}: formal charge is not -1')
    actual={tuple(sorted((names[b.GetBeginAtomIdx()],names[b.GetEndAtomIdx()]))):b for b in mol.GetBonds()}
    expected={tuple(sorted(row['atoms'])) for row in expected_bonds}
    if set(actual)!=expected: raise ValueError(f'{path}: connectivity differs from mapped input')
    for row in expected_bonds:
        pair=tuple(sorted(row['atoms'])); bond=actual[pair]; order=row['order']; value=bond.GetBondTypeAsDouble()
        if order=='aromatic' and not bond.GetIsAromatic(): raise ValueError(f'{path}: expected aromatic {pair}')
        if order=='carbonyl double' and abs(value-2)>1e-6: raise ValueError(f'{path}: expected double {pair}')
        if order in ('single','acid single') and abs(value-1)>1e-6: raise ValueError(f'{path}: expected single {pair}')
    o3=actual[tuple(sorted(('C8','O3')))].GetBondTypeAsDouble()
    o4=actual[tuple(sorted(('C8','O4')))].GetBondTypeAsDouble()
    if (o3,o4)!=((1.0,2.0) if form=='O3' else (2.0,1.0)):
        raise ValueError(f'{path}: incorrect localized resonance form')
    xyz=[tuple(float(v) for v in mol.GetConformer().GetAtomPosition(i)) for i in range(17)]
    return {'file':str(path),'atom_count':17,'formula':rdMolDescriptors.CalcMolFormula(mol),'formal_charge_e':-1,'atom_order_matches_map':True,'graph_matches_map':True,'C8_O3_O4_orders':[o3,o4],'xyz':xyz}

def main():
    source=json.loads(MAP.read_text(encoding='utf-8')); atoms=source['atoms']; names=[a['name'] for a in atoms]
    expected_elements=[a['element'] for a in atoms]
    elements,gjf_xyz=read_gjf()
    if elements!=expected_elements: raise ValueError('GJF elements do not match mapped order')
    p3_xyz=pdb_fragment(P3,names); full_xyz=pdb_fragment(FULL,names)
    p3_rms,p3_max=aligned_delta(gjf_xyz,p3_xyz); full_rms,full_max=aligned_delta(gjf_xyz,full_xyz)
    if p3_max>1e-6 or full_max>0.002: raise ValueError(f'PDB/GJF geometry mismatch: P3 {p3_max} A; full {full_max} A')
    sdfs=[]
    for path,form in zip(SDFS,('O3','O4')):
        rec=audit_sdf(path,form,atoms,source['bonds_by_atom_name'])
        xyz=rec.pop('xyz'); rms,maxd=aligned_delta(xyz,gjf_xyz)
        if maxd>0.002: raise ValueError(f'SDF/GJF geometry mismatch for {path}: {maxd} A')
        rec.update({'translation_aligned_rms_to_gjf_A':rms,'translation_aligned_max_to_gjf_A':maxd})
        sdfs.append(rec)
    result={'schema':'mhetase_tpa_resp_input_geometry_map_audit_v1','status':'PASS','scope':'Static molecular graph, atom mapping and coordinate comparisons only; no QM, RESP, force-field assignment, OpenMM System, Context or energy calculation.','atom_names_in_order':names,'sdf_candidates':sdfs,'gjf_vs_p3_endpoint':{'rms_A':p3_rms,'max_A':p3_max},'gjf_vs_full_P_candidate':{'rms_A':full_rms,'max_A':full_max,'tolerance_A':0.002}}
    OUT.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))
if __name__=='__main__': main()
