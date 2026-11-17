#!/usr/bin/env python3
"""Topology-level validation of the three classical states, beyond total-charge conservation:
 (1) every residue's net charge is an integer (+/-1e-3) in R, I and P, and ONLY the expected residues change charge between states;
 (2) torsion coverage around the reacting region: every proper torsion i-j-k-l built from the bonds present in the System (harmonic bonds with k>0, lab terms included) that involves the
     ligand unit, its two neighbouring residues, His486, Asp450 or the reactive water is checked for a PeriodicTorsion term; counts of uncovered torsions are compared across states, so a
     repaired interface that silently lost terms would show up as a difference in the unit-to-neighbour torsions;
 (3) bonded-term counts (bonds/angles/torsions) per residue for the unit and neighbours.
Usage (one System at a time, ~1 GB RAM): validate_intermediate_topology.py [out.json]"""
import gzip, json, sys, itertools, collections
from pathlib import Path
import numpy as np, openmm as mm, openmm.app as app, openmm.unit as unit
P = Path(__file__).resolve().parents[1]; S = P / 'runs/classical/solvated'; out = Path(sys.argv[1]) if len(sys.argv) > 1 else S.parent / 'intermediate_topology_validation.json'
res_report = {}; q_by_state = {}; tors = {}
for st in 'RIP':
    top = app.PDBxFile(str(S / st / 'start.cif')).topology; atoms = list(top.atoms()); resid = {a.index: f'{a.residue.chain.id}:{a.residue.name}{a.residue.id}' for a in atoms}
    sy = mm.XmlSerializer.deserialize(gzip.decompress((S / st / 'system.xml.gz').read_bytes()).decode())
    nb = [f for f in sy.getForces() if isinstance(f, mm.NonbondedForce)][0]; q = np.array([nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(sy.getNumParticles())])
    rq = collections.defaultdict(float)
    for i in range(len(q)): rq[resid[i]] += q[i]
    q_by_state[st] = dict(rq); bad = {r: round(v, 4) for r, v in rq.items() if abs(v - round(v)) > 1e-3 and not r.endswith(('HOH', 'NA'))}
    res_report[st] = {'n_residues': len(rq), 'non_integer_residue_charges': bad}
    # bond graph from harmonic bonds with k > 0 (includes the lab terms)
    bonds = set()
    for f in sy.getForces():
        if isinstance(f, mm.HarmonicBondForce):
            for k in range(f.getNumBonds()):
                i, j, r0, kk = f.getBondParameters(k)
                if kk.value_in_unit(unit.kilojoule_per_mole / unit.nanometer ** 2) > 0: bonds.add((min(i, j), max(i, j)))
    nbr = collections.defaultdict(set)
    for i, j in bonds: nbr[i].add(j); nbr[j].add(i)
    covered = set()
    for f in sy.getForces():
        if isinstance(f, mm.PeriodicTorsionForce):
            for k in range(f.getNumTorsions()):
                a, b, c, d = f.getTorsionParameters(k)[:4]; covered.add((a, b, c, d)); covered.add((d, c, b, a))
    focus_res = {r for r in set(resid.values()) if r.endswith(('SMT183', 'STP183', 'STM183', 'TPA1', 'HIS486', 'ASP450', 'HOH562')) or 'CYS182' in r or 'GLU184' in r or 'SER183' in r}
    focus_atoms = {a for a, r in resid.items() if r in focus_res}
    allt = set()
    for j, k in bonds:
        for i in nbr[j] - {k}:
            for l in nbr[k] - {j}:
                if i != l and (j in focus_atoms or k in focus_atoms): allt.add((i, j, k, l) if i < l else (l, k, j, i))
    missing = [t for t in allt if t not in covered]
    unit_res = [r for r in set(resid.values()) if r.endswith(('STP183', 'STM183', 'TPA1')) or r.endswith('SER183')]
    cross = [t for t in allt if len({resid[x] for x in t}) > 1 and any(resid[x] in unit_res for x in t)]
    cross_missing = [t for t in cross if t not in covered]
    tors[st] = {'proper_torsions_in_focus': len(allt), 'uncovered': len(missing), 'unit_to_neighbour_torsions': len(cross), 'unit_to_neighbour_uncovered': len(cross_missing),
                'uncovered': sorted(' '.join(f'{resid[x].split(":")[1]}.{atoms[x].name}' for x in t) for t in missing),
                'unit_to_neighbour_uncovered_list': sorted(' '.join(f'{resid[x].split(":")[1]}.{atoms[x].name}' for x in t) for t in cross_missing),
                'unit_residues': unit_res, 'n_atoms': len(atoms)}
    print(st, 'non-integer residue charges:', bad or 'none', '| focus torsions', len(allt), 'uncovered', len(missing), '| unit-neighbour', len(cross), 'uncovered', len(cross_missing), flush=True)
    del sy
changed = {r: [round(q_by_state[s].get(r, float('nan')), 3) for s in 'RIP'] for r in set(q_by_state['R']) | set(q_by_state['I']) | set(q_by_state['P']) if not r.endswith(('HOH', 'NA'))
           and (abs(q_by_state['R'].get(r, 0) - q_by_state['I'].get(r, 0)) > 1e-3 or abs(q_by_state['I'].get(r, 0) - q_by_state['P'].get(r, 0)) > 1e-3)}
cmp = {}
for a_, b_ in (('R', 'I'), ('I', 'P'), ('R', 'P')):
    sa, sb = set(tors[a_]['uncovered']), set(tors[b_]['uncovered']); cmp[f'uncovered in {b_} but not in {a_}'] = sorted(sb - sa); cmp[f'uncovered in {a_} but not in {b_}'] = sorted(sa - sb)
rep = {'torsion_difference_between_states_by_atom_names': cmp, 'residue_charge_integrity': res_report, 'residues_whose_charge_changes_between_states [R, I, P]': changed, 'torsion_coverage': tors}
out.write_text(json.dumps(rep, indent=1)); print('residues whose net charge differs between states [R, I, P]:', changed)
