"""Convert a complete OPLS FFLD log to an OpenMM System after strict audits.

This is a static System serializer, not an energy calculation or simulation.
It uses EVBOpenMM's parser and the OPLS/Desmond unit conventions. It refuses to
write an XML unless PDB atom order/elements and the complete FFLD/PDB bond graph
agree exactly.
"""
from __future__ import annotations
import argparse, json, math, os, re, sys
from collections import defaultdict
from pathlib import Path

import openmm
from openmm import app, unit


def _import_evb():
    src = Path(os.environ.get('EVBOPENMM_SRC', r'D:\EVBOpenMM\src')).resolve()
    package_init = (src / 'evbopenmm' / '__init__.py').resolve()
    if not package_init.is_file():
        raise ImportError(f'EVBOpenMM source checkout not found: {src}')
    sys.path[:] = [entry for entry in sys.path if Path(entry or '.').resolve() != src]
    sys.path.insert(0, str(src))
    import evbopenmm
    if Path(evbopenmm.__file__).resolve() != package_init:
        raise ImportError(
            f'Imported EVBOpenMM from {evbopenmm.__file__}, expected checkout {package_init}.'
        )
    from evbopenmm.parameterizer.opls import parse_ffld
    return parse_ffld


def build(pdb_path: Path, ffld_path: Path, xml_path: Path, report_path: Path,
          periodic_cutoff_nm: float | None = None):
    parse_ffld = _import_evb()
    source_text = ffld_path.read_text(encoding='utf-8', errors='replace')
    version_match = re.search(r'^\s*FFLD_VERSION\s+(\S+)', source_text, re.MULTILINE)
    ffld_version = version_match.group(1) if version_match else None
    pdb = app.PDBFile(str(pdb_path))
    ff = parse_ffld(ffld_path)
    atoms = list(pdb.topology.atoms())
    if len(atoms) != len(ff.atoms):
        raise ValueError(f'Particle mismatch: PDB={len(atoms)}, FFLD={len(ff.atoms)}.')
    mismatches = []
    for i, (atom, row) in enumerate(zip(atoms, ff.atoms)):
        expected = row.vdw_symbol[:1].upper()
        actual = atom.element.symbol.upper() if atom.element else None
        serial_match = re.fullmatch(r"([A-Za-z]+)(\d+)", row.name)
        pdb_serial = int(atom.id) if str(atom.id).isdigit() else None
        encoded_serial = int(serial_match.group(2)) if serial_match else None
        encoded_element = serial_match.group(1)[0].upper() if serial_match else None
        if (expected != actual or pdb_serial is None or encoded_serial != pdb_serial
                or encoded_element != actual):
            mismatches.append((i, atom.id, atom.name, actual, row.name, row.vdw_symbol))
    if mismatches:
        raise ValueError(
            'FFLD/PDB row identity mismatch (expected element-prefixed FFLD names to encode '
            f'the corresponding PDB serial), first entries: {mismatches[:10]!r}'
        )

    atom_index = ff.index_of()
    ff_bonds = {tuple(sorted((atom_index[x], atom_index[y]))) for x, y, _, _ in ff.stretch}
    pdb_bonds = {tuple(sorted((bond[0].index, bond[1].index))) for bond in pdb.topology.bonds()}
    if ff_bonds != pdb_bonds:
        missing = sorted(pdb_bonds - ff_bonds)
        extra = sorted(ff_bonds - pdb_bonds)
        def describe(pair):
            i, j = pair
            return f'{atoms[i].residue.name}{atoms[i].residue.id}:{atoms[i].name}--{atoms[j].residue.name}{atoms[j].residue.id}:{atoms[j].name}'
        raise ValueError(
            'FFLD and PDB bond graphs differ; no System written. '
            f'PDB-only={len(missing)} {list(map(describe, missing[:12]))}; '
            f'FFLD-only={len(extra)} {list(map(describe, extra[:12]))}. '
            'Reconcile chemistry and parameters before retrying.'
        )
    if len(ff.stretch) != len(ff_bonds):
        raise ValueError('FFLD log contains duplicate bond terms; investigate before conversion.')
    if len({a.name for a in ff.atoms}) != len(ff.atoms):
        raise ValueError('FFLD atom names are not unique; atom-index mapping would be ambiguous.')
    charge_sum = sum(a.charge for a in ff.atoms)
    if abs(charge_sum - ff.total_charge) > 0.02:
        raise ValueError(f'FFLD charge sum {charge_sum:.6f} differs materially from report {ff.total_charge:.6f}.')

    n = len(atoms)
    system = openmm.System()
    for atom in atoms:
        if atom.element is None:
            raise ValueError(f'PDB atom lacks element: {atom!r}')
        system.addParticle(atom.element.mass)
    box = pdb.topology.getPeriodicBoxVectors()
    if box is not None:
        system.setDefaultPeriodicBoxVectors(*box)

    nb = openmm.NonbondedForce()
    nb.setName('FFLD-derived OPLS electrostatics and scaled 1-4 exceptions')
    if periodic_cutoff_nm is None:
        nb.setNonbondedMethod(openmm.NonbondedForce.NoCutoff)
    else:
        cutoff_nm = float(periodic_cutoff_nm)
        if not math.isfinite(cutoff_nm) or cutoff_nm <= 0:
            raise ValueError('Periodic cutoff must be finite and positive.')
        box_vectors = pdb.topology.getPeriodicBoxVectors()
        if box_vectors is None:
            raise ValueError('A periodic cutoff was requested, but the input PDB has no periodic box.')
        box_lengths_nm = [math.sqrt(sum(float(x) ** 2 for x in vec.value_in_unit(unit.nanometer)))
                          for vec in box_vectors]
        half_minimum_box_nm = 0.5 * min(box_lengths_nm)
        if cutoff_nm > half_minimum_box_nm:
            raise ValueError(
                f'Periodic cutoff {cutoff_nm:g} nm exceeds half the shortest input box vector '
                f'({half_minimum_box_nm:g} nm).'
            )
        nb.setNonbondedMethod(openmm.NonbondedForce.PME)
        nb.setCutoffDistance(cutoff_nm * unit.nanometer)
    lj = openmm.CustomNonbondedForce(
        '4*epsilon*((sigma/r)^12-(sigma/r)^6); '
        'sigma=sqrt(sigma1*sigma2); epsilon=sqrt(epsilon1*epsilon2)')
    lj.setName('FFLD-derived OPLS geometric-combination Lennard-Jones')
    lj.addPerParticleParameter('sigma')
    lj.addPerParticleParameter('epsilon')
    if periodic_cutoff_nm is None:
        lj.setNonbondedMethod(openmm.CustomNonbondedForce.NoCutoff)
    else:
        lj.setNonbondedMethod(openmm.CustomNonbondedForce.CutoffPeriodic)
        lj.setCutoffDistance(float(periodic_cutoff_nm) * unit.nanometer)
    sigmas, epsilons, charges = [], [], []
    for row in ff.atoms:
        q = row.charge
        sigma = row.sigma * 0.1
        eps = row.epsilon * 4.184
        if not all(math.isfinite(x) for x in (q, sigma, eps)) or sigma < 0 or eps < 0:
            raise ValueError(f'Invalid OPLS atom parameters: {row!r}')
        charges.append(q); sigmas.append(sigma); epsilons.append(eps)
        nb.addParticle(q * unit.elementary_charge,
                       sigma * unit.nanometer,
                       0.0 * unit.kilojoule_per_mole)
        lj.addParticle([sigma, eps])

    # Explicit 1-2/1-3 exclusions and OPLS-scaled 1-4 terms. The FFLD proper
    # torsion list defines which terminal pairs receive 1-4 scaling.
    adjacency = defaultdict(set)
    for i, j in ff_bonds:
        adjacency[i].add(j); adjacency[j].add(i)
    exclude12_13 = set()
    for i in range(n):
        frontier = {i}
        visited = {i}
        for _depth in (1, 2):
            frontier = {j for k in frontier for j in adjacency[k]} - visited
            visited.update(frontier)
            for j in frontier:
                exclude12_13.add(tuple(sorted((i, j))))
    proper14 = set()
    for a, _b, _c, d, *_terms in ff.proper:
        i, j = atom_index[a], atom_index[d]
        if i != j and tuple(sorted((i, j))) not in exclude12_13:
            proper14.add(tuple(sorted((i, j))))
    exceptions = exclude12_13 | proper14
    for i, j in sorted(exceptions):
        lj.addExclusion(i, j)
        if (i, j) in proper14:
            cp = 0.5 * charges[i] * charges[j]
            sigma14 = math.sqrt(sigmas[i] * sigmas[j])
            epsilon14 = 0.5 * math.sqrt(epsilons[i] * epsilons[j])
        else:
            cp = sigma14 = epsilon14 = 0.0
        nb.addException(i, j, cp * unit.elementary_charge ** 2,
                        sigma14 * unit.nanometer,
                        epsilon14 * unit.kilojoule_per_mole)
    system.addForce(nb)
    system.addForce(lj)

    bonds = openmm.HarmonicBondForce(); bonds.setName('FFLD-derived OPLS harmonic bonds')
    for a, b, k, r0 in ff.stretch:
        bonds.addBond(atom_index[a], atom_index[b],
                      r0 * 0.1 * unit.nanometer,
                      k * 836.8 * unit.kilojoule_per_mole / unit.nanometer**2)
    system.addForce(bonds)

    angles = openmm.HarmonicAngleForce(); angles.setName('FFLD-derived OPLS harmonic angles')
    for a, b, c, k, theta in ff.bending:
        angles.addAngle(atom_index[a], atom_index[b], atom_index[c],
                        math.radians(theta) * unit.radian,
                        k * 8.368 * unit.kilojoule_per_mole / unit.radian**2)
    system.addForce(angles)

    torsions = openmm.PeriodicTorsionForce(); torsions.setName('FFLD-derived OPLS proper/improper torsions')
    for a, b, c, d, v1, v2, v3, v4 in ff.proper:
        for periodicity, value, phase in ((1, v1, 0.0), (2, v2, math.pi),
                                         (3, v3, 0.0), (4, v4, math.pi)):
            if abs(value) > 1e-12:
                torsions.addTorsion(atom_index[a], atom_index[b], atom_index[c], atom_index[d],
                                    periodicity, phase * unit.radian,
                                    value / 2 * 4.184 * unit.kilojoule_per_mole)
    for a, b, c, d, v2 in ff.improper:
        if abs(v2) > 1e-12:
            torsions.addTorsion(atom_index[a], atom_index[b], atom_index[c], atom_index[d],
                                2, math.pi * unit.radian,
                                v2 / 2 * 4.184 * unit.kilojoule_per_mole)
    system.addForce(torsions)

    xml_path.parent.mkdir(parents=True, exist_ok=True)
    xml_path.write_text(openmm.XmlSerializer.serialize(system), encoding='utf-8')
    report = {
        'status': 'serialized_static_ffld_system_unvalidated_for_EVB', 'pdb': str(pdb_path), 'ffld_log': str(ffld_path),
        'system_xml': str(xml_path),
        'parameter_source': 'Schrodinger FFLD OPLSAA output',
        'ffld_version_declared_in_input': ffld_version,
        'opls_aam_compatibility': 'not established; do not treat source as EVBOpenMM OPLS-AA/M without reconciliation',
        'lj_combining_rule': 'geometric',
        'electrostatics_method': ('PME' if periodic_cutoff_nm is not None else 'NoCutoff'),
        'lj_method': ('CutoffPeriodic' if periodic_cutoff_nm is not None else 'NoCutoff'),
        'nonbonded_cutoff_nm': periodic_cutoff_nm,
        'particle_count': n, 'charge_sum_e': charge_sum,
        'bond_count': bonds.getNumBonds(), 'angle_count': angles.getNumAngles(),
        'proper_count': len(ff.proper), 'improper_count': len(ff.improper),
        'exception_count': nb.getNumExceptions(), 'scaled_14_pair_count': len(proper14),
        'topology_match': True,
        'limitations': ['No OpenMM Context or energy evaluation was created.',
                        'This conversion uses EVBOpenMM/Desmond OPLS unit and geometric-LJ conventions; exact FFLD-to-OPLS-AA/M parameter equivalence is not established.',
                        'Validate this converter and endpoint system against an independent OPLS reference before EVB use.',
                        'Only serialize after the input bond graph and parameter provenance pass review.']
    }
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--pdb', type=Path, required=True)
    p.add_argument('--ffld-log', type=Path, required=True)
    p.add_argument('--system-xml', type=Path, required=True)
    p.add_argument('--report', type=Path, required=True)
    p.add_argument('--periodic-cutoff-nm', type=float, default=None,
                   help='Explicitly select PME electrostatics and periodic geometric LJ. No default is imposed; the cutoff must fit the input box and the later shared-solvent box.')
    a = p.parse_args()
    result = build(a.pdb, a.ffld_log, a.system_xml, a.report, a.periodic_cutoff_nm)
    print(json.dumps(result, indent=2))

if __name__ == '__main__': main()
