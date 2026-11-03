"""Read-only match of product SER183 to the bundled Amber19/ff19SB residue template."""
from pathlib import Path
import json
import openmm
from openmm.app import PDBFile, Modeller, ForceField
ROOT=Path(__file__).resolve().parents[1]
PDB_PATH=ROOT/'mhetase_product_geometry_candidate.pdb'
DATA=Path(openmm.__file__).parent/'app'/'data'
PROTEIN_XML=DATA/'amber19'/'protein.ff19SB.xml'
if not PROTEIN_XML.is_file(): raise SystemExit(f'Missing bundled ff19SB XML: {PROTEIN_XML}')
pdb=PDBFile(str(PDB_PATH))
target=next((r for r in pdb.topology.residues() if r.chain.id=='1' and r.id=='183' and r.name=='SER'),None)
if target is None: raise SystemExit('P candidate SER183 not found')
expected={'N':'N','H':'H','CA':'C','HA':'H','CB':'C','HB2':'H','HB3':'H','OG':'O','HG':'H','C':'C','O':'O'}
observed={a.name:a.element.symbol for a in target.atoms()}
if observed!=expected: raise SystemExit(f'SER183 inventory mismatch: {observed!r}')
model=Modeller(pdb.topology,pdb.positions)
model.delete([r for r in list(model.topology.residues()) if not (r.chain.id=='1' and r.id=='183' and r.name=='SER')])
ff=ForceField('amber19-all.xml','amber19/tip3p.xml')
templates=ff.getMatchingTemplates(model.topology,ignoreExternalBonds=True)
if len(templates)!=1 or templates[0].name!='SER': raise SystemExit(f'Expected one SER template, got {[t.name for t in templates]}')
template=templates[0]
result={
 'status':'template_match_only_not_system_build',
 'openmm_version':openmm.version.version,
 'protein_forcefield_xml':str(PROTEIN_XML),
 'protein_forcefield_xml_source':PROTEIN_XML.read_text(encoding='utf-8').split('<Source ',1)[1].split('>',1)[0] if '<Source ' in PROTEIN_XML.read_text(encoding='utf-8') else 'source metadata not parsed',
 'product_candidate_residue':{'state':'P','chain':'1','residue_id':183,'residue_name':'SER','atom_count':len(observed),'atom_elements':observed},
 'matched_template':template.name,
 'matched_template_atom_names':[a.name for a in template.atoms],
 'ignored_external_bonds':True,
 'limitations':['Other residues were deleted before matching; peptide-boundary bonds, angles, torsions and CMAP were not checked.','This matched only the standard Ser residue template; it did not create a full product System or assign TPA parameters.','No Context, force evaluation, energy calculation, or simulation was performed.']
}
out=ROOT/'mhetase_openmm_inputs'/'ff19sb_ser_template_match.json'
out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
print('PASS: P SER183 matched bundled Amber19/ff19SB template SER')
print('Atom inventory:',observed)
print('Template atoms:',result['matched_template_atom_names'])
print('WROTE',out)
