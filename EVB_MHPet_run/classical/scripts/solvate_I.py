#!/usr/bin/env python3
"""PROVISIONAL: attach the IDENTICAL shared solvent/ions (taken from the existing solvated R) to the dry intermediate I built by build_lab_amber_I.py,
create the PME System exactly as solvate_lab_candidates.py does for R/P, and write R->I and I->P particle maps composed from the candidate identity map.
Not a validated TI2; the original solvate script is untouched. Usage: solvate_I.py --run-dir runs/classical"""
import argparse, gzip, json, os
from pathlib import Path
import numpy as np, openmm as mm
from openmm import app, unit
from parmed.amber import AmberOFFLibrary
from build_lab_amber_candidate import ROOT,INPUTS
from build_lab_amber_I import add_exact_local_forces

ap = argparse.ArgumentParser(); ap.add_argument('--run-dir', type=Path, required=True); a = ap.parse_args()
run = a.run_dir.resolve(); dry = run / 'dry'; solv = run / 'solvated'; templates = run / 'templates'
rep_dry = json.loads((dry / 'assembly_audit.json').read_text())
Rs = app.PDBxFile(str(solv / 'R/start.cif')); n = rep_dry['R']['particles']   # CIF keeps residue numbers unique (PDB wraps at 9999)
dI = app.PDBFile(str(dry / 'I/renamed_dry.pdb'))
if dI.topology.getNumAtoms() != n: raise ValueError('dry I atom count differs from R')
for _c in dI.topology.chains():
    if not str(_c.id).strip(): _c.id = '1'   # path file has a blank chain id (breaks CIF); R's protein chain is '1'
sol = app.Modeller(Rs.topology, Rs.positions); sol.delete(list(sol.topology.atoms())[:n])
m = app.Modeller(dI.topology, dI.positions); m.add(sol.topology, sol.positions); m.topology.setPeriodicBoxVectors(Rs.topology.getPeriodicBoxVectors())
total = m.topology.getNumAtoms()
if total != Rs.topology.getNumAtoms(): raise ValueError('solvated particle counts differ')
if not np.array_equal(np.array(m.positions.value_in_unit(unit.nanometer))[n:], np.array(Rs.positions.value_in_unit(unit.nanometer))[n:]): raise ValueError('solvent coordinates not identical to R')
ff = app.ForceField(str(dry / 'I/lab_residue.ffxml'), 'amber14/protein.ff14SB.xml', 'amber14/tip3p.xml', str(dry / 'I/backbone_interface.ffxml'))
system = ff.createSystem(m.topology, nonbondedMethod=app.PME, nonbondedCutoff=1 * unit.nanometer, constraints=None, rigidWater=False, removeCMMotion=False, ewaldErrorTolerance=1e-4)
lib = AmberOFFLibrary.parse(str(ROOT / 'STM.lib'))['STM']; idx = [rep_dry['I']['library_to_particle_index'][x.name] for x in lib.atoms]
terms = add_exact_local_forces(system, mm.XmlSerializer.deserialize((templates / 'STM/internal_template_system.xml').read_text()), idx)
nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce)); q = sum(nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(total))
if abs(q) > 1e-4: raise ValueError(f'I not neutral: {q}')
# maps: original-file indices are preserved by the builders (atom order unchanged)
cm = json.loads(gzip.decompress((ROOT / 'inputs/coordinates/../../../docs/candidate_R_path_P_map.json.gz').read_bytes())) if False else json.load(gzip.open(Path(os.environ['MHPET_DOCS_MAP']) if os.environ.get('MHPET_DOCS_MAP') else ROOT.parent / 'docs/candidate_R_path_P_map.json.gz'))
R_to_I = [(int(i), int(j)) for i, j in cm['R_to_path_indices']]
_p2i = run / 'I_input/path_to_I_indices.json'
if _p2i.exists() and os.environ.get('MHPET_I_SOURCE', '').endswith('optionB.pdb'):   # option B (HIE486 + ASH450): compose through the proton move (path His HD1 -> Asp HD2)
    _m = {int(i): int(j) for i, j in json.load(open(_p2i))['pairs']}; R_to_I = [(i, _m[j]) for i, j in R_to_I]
solvR_P = json.load(gzip.open(solv / 'R_to_P_indices.json.gz'))['pairs']; R2P = {int(i): int(j) for i, j in solvR_P}
R_to_I += [(i, i) for i in range(n, total)]
if sorted(i for i, j in R_to_I) != list(range(total)) or sorted(j for i, j in R_to_I) != list(range(total)): raise ValueError('R->I map not a bijection')
I2R = {j: i for i, j in R_to_I}; I_to_P = [(j, R2P[I2R[j]]) for j in range(total)]
# masses: align I to R like the original script aligns P to R (rounding only)
Rsys = mm.XmlSerializer.deserialize(gzip.decompress((solv / 'R/system.xml.gz').read_bytes()).decode()); changes = []
atomsR = list(Rs.topology.atoms()); atomsI = list(m.topology.atoms())
for i, j in R_to_I:
    if atomsR[i].element != atomsI[j].element: raise ValueError(f'mapped element mismatch R{i} I{j}')
    ma = Rsys.getParticleMass(i); mb = system.getParticleMass(j); d = abs((ma - mb).value_in_unit(unit.dalton))
    if d > .01: raise ValueError('mapped masses differ beyond rounding')
    if d > 1e-10: changes.append({'R_index': i, 'I_index': j, 'I_original_mass_da': mb.value_in_unit(unit.dalton), 'set_to_R_mass_da': ma.value_in_unit(unit.dalton)}); system.setParticleMass(j, ma)
dest = solv / 'I'; dest.mkdir()
(dest / 'system.xml.gz').write_bytes(gzip.compress(mm.XmlSerializer.serialize(system).encode()))
with (dest / 'start.pdb').open('w') as h: app.PDBFile.writeFile(m.topology, m.positions, h, keepIds=True)
with (dest / 'start.cif').open('w') as h: app.PDBxFile.writeFile(m.topology, m.positions, h, keepIds=True)   # CIF keeps residue numbers > 9999 unique (PDB wraps); EVBOpenMM atom references need that
(solv / 'R_to_I_indices.json.gz').write_bytes(gzip.compress(json.dumps({'schema': 'lab_R_to_I_particle_indices_v1', 'validated_TI2': False, 'pairs': R_to_I}).encode()))
(solv / 'I_to_P_indices.json.gz').write_bytes(gzip.compress(json.dumps({'schema': 'lab_I_to_P_particle_indices_v1', 'validated_TI2': False, 'pairs': I_to_P}).encode()))
rep = {'schema': 'mhetase_provisional_I_v2', 'status': 'PROVISIONAL classical intermediate; NOT a validated TI2', 'microstate': rep_dry['I']['microstate'], 'particles': total, 'charge_e': q,
       'local_terms': terms, 'ions': [r.name for r in m.topology.residues() if r.name in ('Na+', 'NA')], 'mass_alignment_to_R': changes, 'shared_solvent_identical_to_R': True, 'nonbonded': 'PME 1.0 nm, flexible TIP3P, Lorentz-Berthelot (Amber14SB)'}
(solv / 'I_provisional_audit.json').write_text(json.dumps(rep, indent=2) + '\n'); print(json.dumps({k: rep[k] for k in ('particles', 'charge_e', 'ions', 'mass_alignment_to_R')}, indent=1)[:900])
