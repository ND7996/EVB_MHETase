#!/usr/bin/env python3
"""Readiness CHECKER for a filled two-leg (R/I, I/P) input file. It does NOT run FEP and does not create I.
Passes only when every required item is non-null and the supplied states are mutually consistent
(particle counts, bijective maps, charge conservation, masses, which atoms differ in nonbonded parameters).
Exit 0 = inputs complete and self-consistent (still NOT physical validation); exit 2 = problems listed."""
import argparse, gzip, json, sys
from pathlib import Path


def _walk_null(obj, path=''):
    if obj is None:
        yield path
    elif isinstance(obj, dict):
        for k, v in obj.items():
            if k in ('note', 'format'):
                continue
            yield from _walk_null(v, f'{path}.{k}' if path else k)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _walk_null(v, f'{path}[{i}]')


def _load_map(path):
    p = Path(path)
    data = json.load(gzip.open(p, 'rt') if p.suffix == '.gz' else open(p))
    return [tuple(x) for x in data['pairs']]


def _nonbonded(system):
    import openmm as mm
    nb = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)][0]
    return [tuple(x.value_in_unit_system(__import__('openmm.unit', fromlist=['md_unit_system']).md_unit_system) for x in nb.getParticleParameters(i)) for i in range(nb.getNumParticles())]


def consistency(systems, maps, base=None):
    """systems: {'R':System,'I':System,'P':System}; maps: {'R_to_I': pairs, 'I_to_P': pairs}. Returns list of problems and info."""
    problems, info = [], {}
    names = list(systems)
    n = {k: s.getNumParticles() for k, s in systems.items()}
    if len(set(n.values())) != 1:
        problems.append(f'particle counts differ: {n}')
        return problems, info
    N = next(iter(n.values()))
    for mname, pairs in maps.items():
        a = sorted(p[0] for p in pairs); b = sorted(p[1] for p in pairs)
        if a != list(range(N)) or b != list(range(N)):
            problems.append(f'map {mname} is not a bijection over all {N} particles')
    if problems:
        return problems, info
    nbp = {k: _nonbonded(s) for k, s in systems.items()}
    q = {k: sum(p[0] for p in v) for k, v in nbp.items()}
    info['net_charge_e'] = q
    ref = next(iter(q.values()))
    if any(abs(v - ref) > 1e-3 for v in q.values()):
        problems.append(f'net charge not conserved across states: {q}')
    if any(abs(v - round(v)) > 1e-3 for v in q.values()):
        problems.append(f'non-integer net charge: {q}')
    pairs_to_check = [('R', 'I', maps.get('R_to_I')), ('I', 'P', maps.get('I_to_P'))]
    for a, b, pm in pairs_to_check:
        if a not in systems or b not in systems or pm is None:
            continue
        diff, badmass = [], []
        for i, j in pm:
            if abs(systems[a].getParticleMass(i)._value - systems[b].getParticleMass(j)._value) > 1e-6:
                badmass.append((i, j))
            if any(abs(x - y) > 1e-9 for x, y in zip(nbp[a][i], nbp[b][j])):
                diff.append(i)
        info[f'{a}->{b}_atoms_with_different_nonbonded'] = len(diff)
        info[f'{a}->{b}_atoms_with_different_nonbonded_indices'] = diff
        if badmass:
            problems.append(f'{a}->{b}: {len(badmass)} mapped atoms have different masses (EVB needs identical masses)')
    return problems, info


def check(config_path):
    cfg = json.loads(Path(config_path).read_text())
    problems = [f'missing: {p}' for p in _walk_null(cfg)]
    if problems:
        return problems, {}
    import openmm as mm
    root = Path(config_path).resolve().parent
    systems = {}
    for k in 'RIP':
        f = root / cfg['states'][k]['system_xml']
        xml = gzip.decompress(f.read_bytes()).decode() if f.suffix == '.gz' else f.read_text()
        systems[k] = mm.XmlSerializer.deserialize(xml)
    maps = {k: _load_map(root / cfg['maps'][k]) for k in ('R_to_I', 'I_to_P')}
    probs, info = consistency(systems, maps)
    for leg in ('1', '2'):
        L = cfg['legs'][leg]
        declared = set(L['reactive_atom_indices'])
        a, b = L['states']
        key = f'{a}->{b}_atoms_with_different_nonbonded_indices'
        found = set(info.get(key, []))
        if found - declared:
            probs.append(f'leg {leg}: atoms differ in nonbonded parameters but are not declared reactive: {sorted(found - declared)[:20]}')
    return probs, info


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('config', type=Path, nargs='?', default=Path(__file__).resolve().parents[1] / 'configs/two_leg_inputs.template.json')
    a = ap.parse_args()
    problems, info = check(a.config)
    if problems:
        print('TWO-LEG INPUTS NOT READY:', file=sys.stderr)
        for p in problems:
            print('- ' + p, file=sys.stderr)
        return 2
    print(json.dumps(info, indent=1))
    print('Inputs complete and mutually consistent. This is a bookkeeping check, not physical validation of I, TS or any parameter.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
