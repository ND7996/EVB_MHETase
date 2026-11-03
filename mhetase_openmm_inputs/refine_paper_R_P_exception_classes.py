import json
from pathlib import Path
D=Path(r'D:\MHETase\mhetase_openmm_inputs')
out=json.loads((D/'paper_R_P_exception_connectivity_diff.json').read_text(encoding='utf8'))
rdata=json.loads((D/'paper_R_local_exception_path_classification.json').read_text(encoding='utf8'))
rclass={}
for cls,rows in rdata['records'].items():
 for row in rows:rclass[tuple(sorted(map(int,row['particles'])))]=cls
pclass=lambda d:f'1-{int(d)+1}'
retained=out['retained_pairs']; reclassified=[]; same=0
for row in retained:
 pair=tuple(sorted(map(int,row['R_particles'])));rc=rclass[pair];pc=pclass(row['P_graph_distance']);row['R_path_class']=rc;row['P_path_class']=pc;row['path_class_changed']=rc!=pc
 if rc!=pc:reclassified.append(row)
 else:same+=1
for row in out['R_only_pairs_to_remove_or_reclassify']:
 row['R_path_class']=rclass[tuple(sorted(map(int,row['R_particles'])))]
for row in out['P_only_pairs_to_add']:
 row['P_path_class']=pclass(row['P_graph_distance'])
removed_counts={}
for row in out['R_only_pairs_to_remove_or_reclassify']:
 removed_counts[row['R_path_class']]=removed_counts.get(row['R_path_class'],0)+1
added_counts={}
for row in out['P_only_pairs_to_add']:
 added_counts[row['P_path_class']]=added_counts.get(row['P_path_class'],0)+1
counts={}
for row in reclassified:
 key=f"{row['R_path_class']} to {row['P_path_class']}";counts[key]=counts.get(key,0)+1
out['same_pair_path_class_counts']={'same_class':same,'reclassified':len(reclassified),'by_transition':counts}
out['removed_pair_classes']=removed_counts;out['added_pair_classes']=added_counts
out['retained_pairs_reclassified']=reclassified
out['status']='P_GRAPH_EXCEPTION_PAIR_AND_PATH_CLASS_DIFF__PARAMETERS_NOT_ASSIGNED'
(D/'paper_R_P_exception_connectivity_diff.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
lines=['# Local R/P nonbonded-exception connectivity difference','','The R exception pair set is compared against the classes implied by mapped P covalent paths. This identifies pair removals/additions and pairs whose 1–2/1–3/1–4 class changes. It does not assign P charge products, LJ terms or numerical Amber scaling.','','| Metric | Count |','|---|---:|',f"| R exception pairs touching local patch | {out['R_exception_pairs_touching_patch']} |",f"| P graph-derived exception pairs touching local patch | {out['P_graph_exception_pairs_touching_patch']} |",f"| Pair identities shared | {out['pair_overlap']} |",f"| R-only pairs to remove/reclassify | {out['R_exception_pairs_absent_from_P_graph']} |",f"| P-only pairs to add | {out['P_graph_pairs_not_in_R_exception_list']} |",f"| Shared pairs retaining the same path class | {same} |",f"| Shared pairs changing path class | {len(reclassified)} |",'', '## Pair removals and additions by graph class','', '| Class | R-only pairs removed/reclassified | P-only pairs added |','|---|---:|---:|']
for cls in ('1-2','1-3','1-4'):lines.append(f"| {cls} | {removed_counts.get(cls,0)} | {added_counts.get(cls,0)} |")
lines += ['', '## P graph-derived exception counts','', '| Path class | Total | Within local patch |','|---|---:|---:|']
for key,val in out['P_exception_path_counts'].items():lines.append(f"| {key} | {val} | {out['P_exception_internal_counts'][key]} |")
lines += ['', '## Shared pairs with changed path class','', '| R atom references | R class | P class |','|---|---|---|']
for row in reclassified:lines.append(f"| {'–'.join(':'.join(a) for a in row['R_atoms'])} | {row['R_path_class']} | {row['P_path_class']} |")
lines += ['', 'The JSON includes every retained, reclassified, removed and added pair with mapped atom references. Rebuild each P exception parameter using product charges/LJ values and the compatible Amber 1–4 convention.','']
(D/'paper_R_P_exception_connectivity_diff.md').write_text('\n'.join(lines),encoding='utf8')
print(json.dumps({'same_class':same,'reclassified':len(reclassified),'by_transition':counts,'markdown':str(D/'paper_R_P_exception_connectivity_diff.md')},indent=2))
