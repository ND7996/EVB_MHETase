"""Restore state-specific bonded terms lost by shared-only constraint handling.

Native Amber force-field bonds/angles are recovered from unconstrained Systems;
no guessed bond stiffness is inserted. Common equal constraints remain rigid.
"""
from pathlib import Path
import math
import hashlib
import openmm as mm
from openmm import app, unit as u


def restore_unshared_constraints(systems, paths, mapping, ffxml):
    pdbs = {s: app.PDBFile(str(paths[s])) for s in ('R', 'P')}
    refs = {s: {(s, a.residue.chain.id, int(a.residue.id), a.name): a.index
                for a in pdbs[s].topology.atoms()} for s in ('R', 'P')}
    r2p = {refs['R'][a]: refs['P'][b] for a, b in mapping.items()}
    p2r = {v: k for k, v in r2p.items()}
    def canonical(s, i, j):
        return tuple(sorted((i, j) if s == 'R' else (p2r[i], p2r[j])))
    constraints = {s: {} for s in ('R', 'P')}
    for s in ('R', 'P'):
        for k in range(systems[s].getNumConstraints()):
            i, j, r = systems[s].getConstraintParameters(k)
            constraints[s][canonical(s, int(i), int(j))] = r.value_in_unit(u.nanometer)
    shared = {pair for pair in constraints['R'].keys() & constraints['P'].keys()
              if abs(constraints['R'][pair] - constraints['P'][pair]) <= 1e-6}
    ff = app.ForceField('amber14/protein.ff14SB.xml', 'amber14/tip3p.xml', str(ffxml))
    report = {}
    for s in ('R', 'P'):
        system = systems[s]
        remove = [(k, system.getConstraintParameters(k)) for k in range(system.getNumConstraints())
                  if canonical(s, *map(int, system.getConstraintParameters(k)[:2])) not in shared]
        if not remove:
            report[s] = [];continue
        native = ff.createSystem(pdbs[s].topology, nonbondedMethod=app.PME, nonbondedCutoff=1*u.nanometer,
                                 constraints=None, rigidWater=False, removeCMMotion=True)
        nb_native = next(f for f in native.getForces() if isinstance(f, mm.NonbondedForce))
        nb_input = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
        # Ensure harvesting comes from the same assignment as the uploaded System.
        for i in range(system.getNumParticles()):
            a = [v.value_in_unit_system(u.md_unit_system) for v in nb_native.getParticleParameters(i)]
            b = [v.value_in_unit_system(u.md_unit_system) for v in nb_input.getParticleParameters(i)]
            if any(not math.isclose(x, y, abs_tol=1e-8, rel_tol=1e-8) for x, y in zip(a, b)):
                raise ValueError(f'{s}: native reference nonbonded assignment differs at particle {i}; cannot repair constraints.')
        bonds = {}
        angles = {}
        for f in native.getForces():
            if isinstance(f, mm.HarmonicBondForce):
                for k in range(f.getNumBonds()):
                    i, j, r, stiffness = f.getBondParameters(k)
                    bonds[tuple(sorted((int(i), int(j))))] = (r, stiffness)
            if isinstance(f, mm.HarmonicAngleForce):
                for k in range(f.getNumAngles()):
                    i, j, l, theta, stiffness = f.getAngleParameters(k)
                    angles[(int(i), int(j), int(l))] = (theta, stiffness)
        bf = next(f for f in system.getForces() if isinstance(f, mm.HarmonicBondForce))
        af = next(f for f in system.getForces() if isinstance(f, mm.HarmonicAngleForce))
        existing_bonds = {tuple(sorted(map(int, bf.getBondParameters(k)[:2]))) for k in range(bf.getNumBonds())}
        existing_angles = {tuple(map(int, af.getAngleParameters(k)[:3])) for k in range(af.getNumAngles())}
        entries = []
        for k, (i, j, constrained_r) in reversed(remove):
            i, j = int(i), int(j);pair = tuple(sorted((i, j)))
            if pair in bonds:
                if pair in existing_bonds:raise ValueError(f'{s}: constrained pair already has a harmonic bond: {pair}')
                r, stiffness = bonds[pair];bf.addBond(i, j, r, stiffness)
                entries.append({'kind': 'native_harmonic_bond', 'particles': [i,j],
                                'constrained_r_nm': constrained_r.value_in_unit(u.nanometer),
                                'r0_nm': r.value_in_unit(u.nanometer),
                                'k_kj_mol_nm2': stiffness.value_in_unit(u.kilojoule_per_mole/u.nanometer**2)})
            else:
                candidates = [(key, value) for key, value in angles.items() if {key[0], key[2]} == {i,j}]
                if len(candidates) != 1:raise ValueError(f'{s}: cannot restore non-bond distance constraint {pair}')
                key, (theta, stiffness) = candidates[0]
                atoms = list(pdbs[s].topology.atoms())
                if atoms[i].residue is not atoms[j].residue or atoms[i].residue.name != 'HOH':
                    raise ValueError('Only an identified reactive-water H-H constraint may become an angle.')
                if key not in existing_angles and key[::-1] not in existing_angles:
                    af.addAngle(*key, theta, stiffness)
                entries.append({'kind':'native_water_angle','particles':list(key),
                                'theta_rad':theta.value_in_unit(u.radian),
                                'k_kj_mol_rad2':stiffness.value_in_unit(u.kilojoule_per_mole/u.radian**2)})
            system.removeConstraint(k)
        report[s] = entries
    return {'force_field_xml_sha256':hashlib.sha256(Path(ffxml).read_bytes()).hexdigest(), 'source': 'unconstrained Amber ff14SB/TIP3P plus supplied v2 GAFF2 XML; nonbonded assignments checked',
            'shared_equal_constraints_retained':len(shared),'restored_terms':report}
