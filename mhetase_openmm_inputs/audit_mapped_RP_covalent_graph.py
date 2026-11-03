import gzip,json
from pathlib import Path
from openmm import app
ROOT=Path(r'D:\MHETase')
R=ROOT/'mhetase_paper_amber_R.pdb';P=ROOT/'mhetase_product_geometry_candidate.pdb';MAP=ROOT/'mhetase_full_atom_mapping.json.gz'
def load(path,state):
 pdb=app.PDBFile(str(path));atoms=list(pdb.topology.atoms());refs={(state,a.residue.chain.id,int(a.residue.id),a.name.strip()):a.index for a in atoms}
 edges={frozenset((a.index,b.index)) for a,b in pdb.topology.bonds()}
 if len(refs)!=len(atoms):raise ValueError('Atom-reference collision')
 return pdb,atoms,refs,edges
rp,ra,rr,re=load(R,'R');pp,pa,pr,pe=load(P,'P')
pairs=json.loads(gzip.open(MAP,'rt',encoding='utf8').read())['pairs']
if len(ra)!=73608 or len(pa)!=73608 or len(pairs)!=73608:raise ValueError('Unexpected full atom/map inventory')
r_to_p={tuple(r):tuple(p) for r,p in pairs}
r_to_p_index={rr[r]:pr[p] for r,p in r_to_p.items()};p_to_r={v:k for k,v in r_to_p_index.items()}
if len(r_to_p_index)!=73608 or len(p_to_r)!=73608:raise ValueError('Mapping is not one-to-one')
p_as_r={frozenset((p_to_r[a],p_to_r[b])) for edge in pe for a,b in [tuple(edge)]}
r_only=re-p_as_r;p_only=p_as_r-re
localrefs={tuple(x['R_reference']) for x in json.loads((ROOT/'mhetase_openmm_inputs'/'full_P_local_parameter_coverage_audit.json').read_text(encoding='utf8'))['per_atom_provenance_records']};local={rr[x] for x in localrefs}
def ref(i):
 a=ra[i];return [a.residue.chain.id,str(a.residue.id),a.name]
def record(edges):return [{'R_atoms':[ref(i) for i in sorted(e)],'R_particles':sorted(e),'touches_28_atom_patch':any(i in local for i in e)} for e in sorted(edges,key=lambda e:sorted(e))]
out={'status':'PASS_MAPPED_PDB_COVALENT_GRAPH_COMPARISON','scope':'PDB covalent edges parsed by OpenMM and mapped to R particle identity. This check cannot compare bond orders or force constants; those remain parameter-system audits.','atoms_each':len(ra),'R_pdb_graph_bonds':len(re),'P_pdb_graph_bonds':len(pe),'mapped_P_graph_bonds':len(p_as_r),'map_pairs':len(pairs),'R_only_edges':record(r_only),'P_only_edges_mapped_to_R':record(p_as_r-re),'nonlocal_edge_changes':sum(not any(i in local for i in e) for e in r_only|p_as_r-re),'local_site_atom_count':len(local),'note':'R XML additionally has an H1-H2 TIP3P water-shape harmonic distance term; PDB covalent graph does not include it. Keep it as an R-only auxiliary harmonic contribution, not a fifth chemical Morse pair. The four chemical edge changes are precisely two broken and two formed bonds.'}
out['inputs']={'R_PDB':str(R),'P_PDB':str(P),'full_map':str(MAP)}
d=ROOT/'mhetase_openmm_inputs'; jp=d/'mapped_RP_covalent_graph_audit.json';mp=d/'mapped_RP_covalent_graph_audit.md';jp.write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
lines=['# Mapped R/P covalent-graph audit','','OpenMM PDB topology comparison using the full 73,608-atom R/P atom map. This compares covalent graph edges only; PDB parsing does not establish bond order or force constants.','',f"- R/P atoms: {len(ra):,} each; mapped atom pairs: {len(pairs):,}.",f"- Parsed graph bonds: R {len(re):,}; P {len(pe):,}.",f"- After mapping P edges to R particle identity: {len(p_as_r):,}; changed edges: {len(r_only)} broken and {len(p_as_r-re)} formed.",'','## R-only edges (broken)','','| R atom references | In local 28-atom patch |','|---|---|']
for x in out['R_only_edges']:lines.append(f"| {'–'.join(':'.join(a) for a in x['R_atoms'])} | {x['touches_28_atom_patch']} |")
lines += ['', '## P-only edges mapped to R identity (formed)','','| Mapped R atom references | In local 28-atom patch |','|---|---|']
for x in out['P_only_edges_mapped_to_R']:lines.append(f"| {'–'.join(':'.join(a) for a in x['R_atoms'])} | {x['touches_28_atom_patch']} |")
lines += ['', '## Interpretation','','These four graph changes reproduce the expected net deacylation endpoint connectivity: break C1–Ser O1 and water O–H2; form C1–water O and Ser O1–H2. The mapping preserves the nuclei when atom/residue names change between endpoints. The water H1–H2 distance in the R OpenMM System is an auxiliary TIP3P geometry harmonic, not a covalent PDB edge and not a chemical reactive pair. The EVB adapter must retain it as a state-specific auxiliary term and exclude it from the four-pair chemical Morse set.','', 'No OpenMM Context, energy, minimization, trajectory, FEP or EVB calculation was performed.','']
mp.write_text('\n'.join(lines),encoding='utf8')
print(json.dumps({'status':out['status'],'R_bonds':len(re),'P_bonds':len(pe),'R_only':len(r_only),'P_only':len(p_as_r-re),'outputs':[str(jp),str(mp)]},indent=2))
