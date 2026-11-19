#!/usr/bin/env python3
"""Quantify how far relay_path_candidate.pdb is from a TI2-like tetrahedral geometry, using the candidate identity map. Does NOT validate or relabel the path.
Pinto SI reference (cited in the handoff): optimized TI2 incoming C-O ~1.47 A. Output: docs/path_candidate_metrics.json"""
import gzip, json
from pathlib import Path
import numpy as np, openmm.app as app, openmm.unit as u
P = Path(__file__).resolve().parents[1]; C = P / 'classical/inputs/coordinates'
m = json.load(gzip.open(P / 'docs/candidate_R_path_P_map.json.gz'))
S = {'R': app.PDBFile(str(C / 'mhetase_P3_reactant_endpoint.pdb')), 'path': app.PDBFile(str(C / 'relay_path_candidate.pdb')), 'P': app.PDBFile(str(C / 'mhetase_P3_product_endpoint_candidate.pdb'))}
X = {k: np.array(v.positions.value_in_unit(u.angstrom)) for k, v in S.items()}
idx = {(a.residue.id, a.residue.name, a.name): a.index for a in S['R'].topology.atoms()}
n = {'C1': ('183', 'SMT', 'C1'), 'O1': ('183', 'SMT', 'O1'), 'O2': ('183', 'SMT', 'O2'), 'Ow': ('562', 'HOH', 'O'), 'Hw1': ('562', 'HOH', 'H1'), 'Hw2': ('562', 'HOH', 'H2'),
     'NE2': ('486', 'HIS', 'NE2'), 'HD1': ('486', 'HIS', 'HD1'), 'OD1': ('450', 'ASP', 'OD1'), 'OD2': ('450', 'ASP', 'OD2')}
mp = {'path': dict(m['R_to_path_indices']), 'P': dict(m['R_to_P_indices'])}
def pos(s, k):
    i = idx[n[k]]; return X['R'][i] if s == 'R' else X[s][mp[s][i]]
pairs = [('C1', 'Ow'), ('C1', 'O1'), ('C1', 'O2'), ('Ow', 'Hw1'), ('Ow', 'Hw2'), ('Hw2', 'NE2'), ('Hw2', 'O1'), ('Ow', 'NE2'), ('HD1', 'OD2')]
out = {s: {f'{a}-{b}_A': round(float(np.linalg.norm(pos(s, a) - pos(s, b))), 3) for a, b in pairs} for s in ('R', 'path', 'P')}
out['reading'] = {'path_C1-Ow_A': out['path']['C1-Ow_A'], 'pinto_TI2_incoming_C-O_A': 1.47, 'path_C1=O2_A': out['path']['C1-O2_A'],
                  'conclusion': 'Mobile proton already on His NE2 (Hw2-NE2 ~1.0 A) but C-Ow 1.87 A, Ser ester C-O1 1.75 A and C=O 1.225 A: an intermediate mid-path snapshot, not a TI2 minimum. Not validated.'}
(P / 'docs/path_candidate_metrics.json').write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
