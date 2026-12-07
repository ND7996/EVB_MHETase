#!/usr/bin/env python3
"""Pinto-matched intermediate microstate ("option B"): His486 neutral with the WATER proton on N-epsilon (HIE) and Asp450 PROTONATED (ASH):
the N-delta proton (R's HD1) moves to the Asp OD2 that it hydrogen-bonds to. Pinto et al. (SI S31, Table S3; main text pp. 10423, 10425): at TI2 Asp492 (ours Asp450) is protonated.
Input : runs/classical/I_input/relay_path_R_frame.pdb (path snapshot in R's frame; HIP486 + ASP450; see make_I_in_R_frame.py)
Output: runs/classical/I_input/relay_path_R_frame_optionB.pdb and path_to_I_indices.json (path atom index -> option-B atom index; the path His HD1 maps to the new Asp ASH proton,
        i.e. the SAME nucleus as R's HD1). Total nuclei and charge are conserved (active group -2 in R, I and P)."""
import json, os
from pathlib import Path
import numpy as np, openmm as mm, openmm.app as app, openmm.unit as u
P = Path(__file__).resolve().parents[1]; RUN = Path(os.environ['MHPET_RUN_DIR']) if os.environ.get('MHPET_RUN_DIR') else P / 'runs/classical'; src = RUN / 'I_input/relay_path_R_frame.pdb'
pf = app.PDBFile(str(src)); top = pf.topology; pos = np.array(pf.positions.value_in_unit(u.nanometer))
atoms = list(top.atoms())
his = [r for r in top.residues() if r.id == '486' and r.name == 'HIS'][0]; asp = [r for r in top.residues() if r.id == '450' and r.name == 'ASP'][0]
hd1 = [a for a in his.atoms() if a.name == 'HD1'][0]; assert any(a.name == 'HE2' for a in his.atoms()), 'path His must carry HE2 (water proton)'
ods = [a for a in asp.atoms() if a.name in ('OD1', 'OD2')]
d = {a.name: float(np.linalg.norm(pos[a.index] - pos[hd1.index])) for a in ods}; o = min(ods, key=lambda a: np.linalg.norm(pos[a.index] - pos[hd1.index]))
if o.name != 'OD2': raise ValueError('Closest Asp oxygen is not OD2: review atom naming before assigning the ASH HD2 proton.')
v = pos[hd1.index] - pos[o.index];
if np.linalg.norm(v) < 1e-8: raise ValueError('Degenerate proton placement.')
new_pos = pos[o.index] + 0.0980 * v / np.linalg.norm(v)        # O-H 0.98 A toward the old HD1 position
nt = app.Topology(); nt.setPeriodicBoxVectors(top.getPeriodicBoxVectors()); newxyz = []; idxmap = {}; chains = {}
for ch in top.chains():
    nc = nt.addChain(ch.id)
    for r in ch.residues():
        name = {id(asp): 'ASH', id(his): 'HIE'}.get(id(r), r.name)
        nr = nt.addResidue(name, nc, r.id, r.insertionCode)
        for a in r.atoms():
            if a.index == hd1.index: continue                                   # His loses HD1
            na = nt.addAtom(a.name, a.element, nr, a.id); idxmap[a.index] = na.index; newxyz.append(pos[a.index])
            if a.index == o.index:                                                # Asp gains HD2 right after its protonated oxygen
                nh = nt.addAtom('HD2', app.Element.getBySymbol('H'), nr); idxmap[hd1.index] = nh.index; newxyz.append(new_pos)
_na = list(nt.atoms())
for _a, _b in top.bonds():                                                      # keep the disulfides: they are not re-detected when the S-S distance is > 3 A (Pedro's mutant snapshots)
    if _a.name == 'SG' and _b.name == 'SG': nt.addBond(_na[idxmap[_a.index]], _na[idxmap[_b.index]])
with (RUN / 'I_input/relay_path_R_frame_optionB.pdb').open('w') as h: app.PDBFile.writeFile(nt, np.array(newxyz) * u.nanometer, h, keepIds=True)
assert len(idxmap) == len(atoms), 'every path atom must map to exactly one option-B atom'
(RUN / 'I_input/path_to_I_indices.json').write_text(json.dumps({'schema': 'path_to_I_optionB_indices_v1', 'note': 'path His486 HD1 -> new Asp450 HD2 (same nucleus as R HD1)', 'pairs': sorted([k, v_] for k, v_ in idxmap.items())}))
rep = {'protonated_asp_oxygen': o.name, 'hd1_to_oxygen_distances_A': {k: round(x * 10, 3) for k, x in d.items()}, 'new_asp_O-H_A': 0.98, 'atoms': len(newxyz), 'moved_nucleus': 'His486 HD1 -> Asp450 HD2'}
(RUN / 'I_input/optionB_report.json').write_text(json.dumps(rep, indent=1)); print(json.dumps(rep, indent=1))
