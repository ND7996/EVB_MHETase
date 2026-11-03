import gzip,json
from collections import deque
from pathlib import Path
from openmm import app
ROOT=Path(r'D:\MHETase');D=ROOT/'mhetase_openmm_inputs'
def read(path,state):
 p=app.PDBFile(str(path));atoms=list(p.topology.atoms());refs={(state,a.residue.chain.id,int(a.residue.id),a.name.strip()):a.index for a in atoms};edges={frozenset((a.index,b.index)) for a,b in p.topology.bonds()};return atoms,refs,edges
ra,rr,re=read(ROOT/'mhetase_paper_amber_R.pdb','R');pa,pr,pe=read(ROOT/'mhetase_product_geometry_candidate.pdb','P')
pairs=json.loads(gzip.open(ROOT/'mhetase_full_atom_mapping.json.gz','rt',encoding='utf8').read())['pairs'];r_to_p={tuple(r):tuple(p) for r,p in pairs};ridx_to_pidx={rr[r]:pr[p] for r,p in r_to_p.items()};pidx_to_ridx={v:k for k,v in ridx_to_pidx.items()}
local_refs={tuple(x['R_reference']) for x in json.loads((D/'full_P_local_parameter_coverage_audit.json').read_text(encoding='utf8'))['per_atom_provenance_records']};local={rr[x] for x in local_refs}
padj={pidx_to_ridx[i]:set() for i in range(len(pa))}
for e in pe:
 a,b=tuple(e);a=pidx_to_ridx[a];b=pidx_to_ridx[b];padj[a].add(b);padj[b].add(a)
def atomref(i):
 a=ra[i];return [a.residue.chain.id,str(a.residue.id),a.name]
P_exc={}; distances={}
for root in local:
 q=deque([(root,0)]);seen={root:0}
 while q:
  x,d=q.popleft()
  if 1<=d<=3:
   pair=tuple(sorted((root,x)))
   if root!=x:
    old=distances.get(pair,99);distances[pair]=min(old,d)
  if d==3:continue
  for y in padj[x]:
   if y not in seen:seen[y]=d+1;q.append((y,d+1))
for pair,d in distances.items():P_exc[pair]=d
patch=json.loads((D/'paper_R_local_site_patch_boundary_audit.json').read_text(encoding='utf8'));Rrows=patch['records']['nonbonded_exceptions'];R_exc={tuple(sorted(map(int,row['particles']))):row for row in Rrows}
Rkeys=set(R_exc);Pkeys=set(P_exc);common=Rkeys&Pkeys;r_only=Rkeys-Pkeys;p_only=Pkeys-Rkeys
summary={}
for label,keys,distmap in [('R',Rkeys,{k:next((v for cat in ('1-2','1-3','1-4') for v in []),None) for k in []}),('P',Pkeys,P_exc)]:
 pass
Pcounts={f'1-{d+1}':sum(x==d for x in P_exc.values()) for d in (1,2,3)}
Pinternal={f'1-{d+1}':sum(x==d and a in local and b in local for (a,b),x in P_exc.items()) for d in (1,2,3)}
RtoP=lambda keys:[{'R_atoms':[atomref(i) for i in pair],'R_particles':list(pair),'P_graph_distance':P_exc.get(pair),'touches_site_boundary':not(all(i in local for i in pair))} for pair in sorted(keys)]
out={'schema':'mhetase_R_P_local_exception_connectivity_diff_v1','status':'P_GRAPH_EXCEPTION_PAIR_SET_DERIVED__PARAMETERS_NOT_ASSIGNED','scope':'R nonbonded exceptions are read from the audited R force inventory; expected P exception pairs are derived from shortest P covalent paths of 1-3 bonds for pairs touching the mapped 28-atom patch. This determines pair presence/class only, not charge products, LJ values, or 1-4 scaling.','local_patch_atom_count':len(local),'R_exception_pairs_touching_patch':len(Rkeys),'P_graph_exception_pairs_touching_patch':len(Pkeys),'pair_overlap':len(common),'R_exception_pairs_absent_from_P_graph':len(r_only),'P_graph_pairs_not_in_R_exception_list':len(p_only),'P_exception_path_counts':Pcounts,'P_exception_internal_counts':Pinternal,'retained_pairs':RtoP(common),'R_only_pairs_to_remove_or_reclassify':RtoP(r_only),'P_only_pairs_to_add':RtoP(p_only),'input_notes':['P paths use PDB graph mapped back to R particle identity.','Water H1-H2 is an R-only auxiliary harmonic pair and is not a covalent edge in the product P graph.','The new graph pair list must be converted into a product NonbondedForce exception list using reviewed P partial charges, LJ parameters and Amber 1-4 scaling.']}
(D/'paper_R_P_exception_connectivity_diff.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
lines=['# Local R/P nonbonded-exception connectivity difference','','This audit compares the R exception pair list with P exceptions implied by the mapped P covalent graph. It only determines which pairs are 1–2, 1–3 or 1–4 candidates; it does not assign P charge products, LJ terms or Amber scaling.','','| Metric | Count |','|---|---:|',f"| R exception pairs touching local patch | {len(Rkeys)} |",f"| P graph-derived exception pairs touching local patch | {len(Pkeys)} |",f"| Shared pair identities | {len(common)} |",f"| R-only pairs to remove/reclassify | {len(r_only)} |",f"| P-only pairs to add | {len(p_only)} |",'', '## P graph-derived path counts','', '| Path class | Total | Within local patch |','|---|---:|---:|']
for d in (1,2,3):lines.append(f'| 1-{d+1} | {Pcounts[f"1-{d+1}"]} | {Pinternal[f"1-{d+1}"]} |')
lines += ['', 'The JSON gives all retained, removed/reclassified and newly added pairs as mapped R references. Treat it as a topology input contract only; numerical parameters require approved P charges/LJ values and the compatible Amber 1-4 convention.','']
(D/'paper_R_P_exception_connectivity_diff.md').write_text('\n'.join(lines),encoding='utf8')
print(json.dumps({'R':len(Rkeys),'P':len(Pkeys),'shared':len(common),'R_only':len(r_only),'P_only':len(p_only),'P_path_counts':Pcounts,'outputs':[str(D/'paper_R_P_exception_connectivity_diff.json'),str(D/'paper_R_P_exception_connectivity_diff.md')]},indent=2))
