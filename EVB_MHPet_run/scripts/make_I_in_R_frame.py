#!/usr/bin/env python3
"""relay_path_candidate.pdb is in a different coordinate frame from R (centroid ~4.7 A away, 30.8 A RMS) and is a separately relaxed protein (1.35 A RMS after a rigid fit),
so R's solvent cannot be placed around it. Build a PROVISIONAL I coordinate file in R's frame:
  1. Kabsch-fit path -> R on all mapped atoms within --shell-nm (default 1.0 nm) of the acyl carbon (excluding the three reacting residues);
  2. atoms of the reacting residues (ligand unit 183 [incl. former water O/H], His486, Asp450) take the fitted PATH coordinates;
  3. every other atom takes R's coordinates.
Same atom order as relay_path_candidate.pdb (so the candidate maps still apply). Not a validated TI2. Output: runs/classical/I_input/relay_path_R_frame.pdb"""
import argparse, gzip, json, os
from pathlib import Path
import numpy as np, openmm.app as app, openmm.unit as u
P = Path(__file__).resolve().parents[1]; C = Path(os.environ['MHPET_INPUT_DIR']) if os.environ.get('MHPET_INPUT_DIR') else P / 'classical/inputs/coordinates'; RUN = Path(os.environ['MHPET_RUN_DIR']) if os.environ.get('MHPET_RUN_DIR') else P / 'runs/classical'
ap = argparse.ArgumentParser(); ap.add_argument('--shell-nm', type=float, default=1.0); ap.add_argument('--out', type=Path, default=RUN / 'I_input/relay_path_R_frame.pdb'); a = ap.parse_args()
R = app.PDBFile(str(C / 'mhetase_P3_reactant_endpoint.pdb')); Pa = app.PDBFile(str(C / 'relay_path_candidate.pdb'))
m = json.load(gzip.open(Path(os.environ['MHPET_DOCS_MAP']) if os.environ.get('MHPET_DOCS_MAP') else P / 'docs/candidate_R_path_P_map.json.gz')); rp = {int(i): int(j) for i, j in m['R_to_path_indices']}
xr = np.array(R.positions.value_in_unit(u.angstrom)); xa = np.array(Pa.positions.value_in_unit(u.angstrom))
Ratoms = list(R.topology.atoms()); Patoms = list(Pa.topology.atoms())
c1 = [x.index for x in Ratoms if x.residue.id == '183' and x.name == 'C1'][0]
react_path = {x.index for x in Patoms if x.residue.id in ('183', '486', '450')}                      # reacting residues in the path file
react_R = {i for i, j in rp.items() if j in react_path}
shell = [i for i in rp if i not in react_R and np.linalg.norm(xr[i] - xr[c1]) < a.shell_nm * 10 and Ratoms[i].residue.name != 'HOH']
A = xa[[rp[i] for i in shell]]; B = xr[shell]
Ac, Bc = A.mean(0), B.mean(0); H = (A - Ac).T @ (B - Bc); U, S, Vt = np.linalg.svd(H); d = np.sign(np.linalg.det(Vt.T @ U.T)); Rm = Vt.T @ np.diag([1, 1, d]) @ U.T
T = lambda x: (Rm @ (x - Ac).T).T + Bc
fit_rms = float(np.sqrt(((T(A) - B) ** 2).sum(1).mean()))
new = np.zeros_like(xa)
for i, j in rp.items(): new[j] = xr[i]                                                                # R coordinates everywhere ...
loc = sorted(react_path); new[loc] = T(xa[loc])                                                       # ... except the reacting residues
rep = dict(shell_atoms=len(shell), shell_fit_rms_A=round(fit_rms, 3), reacting_residue_atoms_from_path=len(loc),
           moved_vs_R_for_reacting_atoms_rms_A=round(float(np.sqrt(((new[[rp[i] for i in sorted(react_R)]] - xr[sorted(react_R)]) ** 2).sum(1).mean())), 3))
a.out.parent.mkdir(parents=True, exist_ok=True)
with a.out.open('w') as h: app.PDBFile.writeFile(Pa.topology, new * u.angstrom, h, keepIds=True)
Pa2 = Pa  # box vectors for the dry file come from the solvated R in later steps
(a.out.parent / 'relay_path_R_frame_report.json').write_text(json.dumps(rep, indent=1)); print(json.dumps(rep, indent=1))
