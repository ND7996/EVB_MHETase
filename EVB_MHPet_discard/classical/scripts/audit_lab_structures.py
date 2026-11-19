#!/usr/bin/env python3
"""Check lab endpoint sequences, catalytic numbering and structural-ion omissions."""
import hashlib
import itertools
import json
from pathlib import Path
from Bio.Align import PairwiseAligner
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
AA=dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),'ARNDCQEGHILKMFPSTWYV'));AA.update(SMT='S',STP='S',CYX='C',HID='H',HIE='H',HIP='H')


def residues(path):
    result={}
    for line in path.read_text().splitlines():
        if not line.startswith(('ATOM  ','HETATM')):continue
        key=(line[21],int(line[22:26]),line[26]);r=result.setdefault(key,{'chain':key[0],'id':key[1],'insertion':key[2],'name':line[17:20].strip(),'atoms':{}})
        if line[16] not in (' ','A'):continue
        r['atoms'][line[12:16].strip()]=[float(line[i:i+8]) for i in (30,38,46)]
    return list(result.values())


def audit():
    refpath=ROOT/'inputs/coordinates/6QZ4_reference.pdb';reference=residues(refpath);ref=[r for r in reference if r['chain']=='A' and r['name'] in AA];refseq=''.join(AA[r['name']] for r in ref)
    report={'reference':'6QZ4 chain A','reference_calcium_residues':[{'chain':r['chain'],'id':r['id']} for r in reference if r['name'] in ['CA','CAL']],'states':{},'source_sha256':{refpath.name:hashlib.sha256(refpath.read_bytes()).hexdigest()},'calcium_treatment_review_required':True,'physical_model_validated':False}
    aligner=PairwiseAligner(mode='global',match_score=2,mismatch_score=-2,open_gap_score=-5,extend_gap_score=-.5)
    for state,file in [('R','mhetase_P3_reactant_endpoint.pdb'),('P','mhetase_P3_product_endpoint_candidate.pdb')]:
        path=ROOT/'inputs/coordinates'/file;allres=residues(path);protein=[r for r in allres if r['name'] in AA];seq=''.join(AA[r['name']] for r in protein);alignment=aligner.align(refseq,seq)[0];mapping={}
        for (r0,r1),(p0,p1) in zip(*alignment.aligned):
            for ri,pi in zip(range(r0,r1),range(p0,p1)):mapping[pi]=ri
        mismatches=[{'local':protein[p]['id'],'reference':ref[r]['id'],'local_aa':seq[p],'reference_aa':refseq[r]} for p,r in mapping.items() if seq[p]!=refseq[r]]
        sites=[]
        for pi,ri in mapping.items():
            if ref[ri]['id'] in [225,528,492]:sites.append({'local_id':protein[pi]['id'],'reference_id':ref[ri]['id'],'residue':protein[pi]['name'],'hydrogen_names':[a for a in protein[pi]['atoms'] if a.startswith('H')]})
        sulfur=[r for r in protein if 'SG' in r['atoms']];ss=[]
        for a,b in itertools.combinations(sulfur,2):
            distance=float(np.linalg.norm(np.array(a['atoms']['SG'])-np.array(b['atoms']['SG'])))
            if distance<2.3:ss.append({'residue_ids':[a['id'],b['id']],'distance_angstrom':distance})
        report['states'][state]={'protein_residues':len(protein),'reference_residues':len(ref),'aligned_residues':len(mapping),'amino_acid_substitutions':mismatches,'unaligned_reference_ids':[r['id'] for i,r in enumerate(ref) if i not in mapping.values()],'unaligned_local_ids':[r['id'] for i,r in enumerate(protein) if i not in mapping],'catalytic_numbering':sites,'short_SG_distance_pairs':ss,'calcium_residues':[r['id'] for r in allres if r['name'] in ['CA','CAL']]}
        report['source_sha256'][file]=hashlib.sha256(path.read_bytes()).hexdigest()
    return report


if __name__=='__main__':print(json.dumps(audit(),indent=2))
