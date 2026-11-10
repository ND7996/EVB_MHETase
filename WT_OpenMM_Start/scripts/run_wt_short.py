#!/usr/bin/env python3
"""Audit and run restrained classical MHETase WT endpoint smoke simulations."""
from __future__ import annotations
import argparse
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import time

import numpy as np
import openmm as mm
from openmm import app, unit as u

ROOT = Path(__file__).resolve().parents[1]
WATER = {'HOH', 'WAT', 'SOL', 'TIP3', 'TIP3P'}
IONS = {'NA', 'Na+', 'CL', 'Cl-'}


def write_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    data = json.dumps(payload, indent=2, allow_nan=False) + '\n'
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(data)
    tmp.replace(path)


def read_bytes(path):
    data = path.read_bytes()
    return gzip.decompress(data) if path.suffix == '.gz' else data


def resolve(base, path):
    p = Path(path).expanduser()
    return p.resolve() if p.is_absolute() else (base / p).resolve()


def load_config(path):
    cfg = json.loads(path.read_text())
    if cfg.get('schema') != 'mhetase_wt_classical_smoke_v1':
        raise ValueError('Use the classical WT short-run config, not an EVB/FEP config.')
    for key in ('steps', 'report_interval', 'checkpoint_interval', 'minimize_max_iterations', 'cpu_threads', 'seed'):
        if type(cfg.get(key)) is not int or cfg[key] <= 0:
            raise ValueError(f'{key} must be a positive integer; zero minimizer iterations means unlimited in OpenMM.')
    for key in ('temperature_kelvin', 'timestep_fs', 'friction_per_ps', 'minimize_tolerance_kj_mol_nm', 'restraint_k_kj_mol_nm2'):
        if not isinstance(cfg.get(key), (int, float)) or not math.isfinite(cfg[key]) or cfg[key] <= 0:
            raise ValueError(f'{key} must be finite and positive.')
    if cfg['timestep_fs'] > .5:
        raise ValueError('This initial short test permits at most 0.5 fs; validate larger timesteps separately.')
    if set(cfg.get('states', {})) != {'R', 'P'}:
        raise ValueError('Both mapped endpoints R and P are required.')
    return cfg


def load_endpoint(base, spec):
    xml_path, pdb_path = (resolve(base, spec[k]) for k in ('system', 'pdb'))
    raw = read_bytes(xml_path)
    system = mm.XmlSerializer.deserialize(raw.decode())
    pdb = app.PDBFile(io.StringIO(read_bytes(pdb_path).decode()))
    return system, pdb, {'system': str(xml_path), 'system_xml_sha256': hashlib.sha256(raw).hexdigest(),
                        'pdb': str(pdb_path), 'pdb_sha256': hashlib.sha256(read_bytes(pdb_path)).hexdigest()}


def atom_keys(pdb, state):
    keys = [(state, a.residue.chain.id, str(a.residue.id), a.name) for a in pdb.topology.atoms()]
    if len(keys) != len(set(keys)):
        raise ValueError(f'{state}: duplicate atom identities in PDB.')
    return keys


def audit_endpoint(system, pdb, state):
    atoms = list(pdb.topology.atoms())
    n = system.getNumParticles()
    if len(atoms) != n or n == 0:
        raise ValueError(f'{state}: PDB/System particle count mismatch.')
    xyz = np.asarray(pdb.positions.value_in_unit(u.nanometer))
    if xyz.shape != (n, 3) or not np.isfinite(xyz).all():
        raise ValueError(f'{state}: invalid coordinates.')
    masses = np.array([system.getParticleMass(i).value_in_unit(u.dalton) for i in range(n)])
    if not np.isfinite(masses).all() or (masses <= 0).any():
        raise ValueError(f'{state}: invalid masses or unsupported frozen/virtual particles.')
    nbs = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)]
    if len(nbs) != 1 or nbs[0].getNumParticles() != n:
        raise ValueError(f'{state}: expected one complete NonbondedForce.')
    nb = nbs[0]
    if nb.getNonbondedMethod() != mm.NonbondedForce.PME:
        raise ValueError(f'{state}: this explicit-water test requires the supplied PME Hamiltonian.')
    box = np.asarray([v.value_in_unit(u.nanometer) for v in system.getDefaultPeriodicBoxVectors()])
    pdb_box = pdb.topology.getPeriodicBoxVectors()
    if pdb_box is None or not np.allclose(box, np.asarray(pdb_box.value_in_unit(u.nanometer)), atol=1e-5):
        raise ValueError(f'{state}: PDB/System periodic box mismatch.')
    if not np.isfinite(box).all() or np.linalg.det(box) <= 0:
        raise ValueError(f'{state}: invalid periodic box.')
    parameters = np.array([[x.value_in_unit_system(u.md_unit_system) for x in nb.getParticleParameters(i)] for i in range(n)])
    if not np.isfinite(parameters).all():
        raise ValueError(f'{state}: nonfinite charge/Lennard-Jones parameters.')
    if abs(parameters[:, 0].sum()) > 1e-6:
        raise ValueError(f'{state}: expected a neutral endpoint with explicit ions.')
    counts = {}
    for residue in pdb.topology.residues():
        counts[residue.name] = counts.get(residue.name, 0) + 1
    if sum(counts.get(w, 0) for w in WATER) < 100 or sum(counts.get(w, 0) for w in IONS) == 0:
        raise ValueError(f'{state}: explicit bulk solvent and ions are required.')
    # Spot malformed/scaled coordinates before Context construction. A nearest-image
    # bond test supports atoms straddling the orthorhombic supplied box.
    if not np.allclose(box, np.diag(np.diag(box))):
        raise ValueError('This input geometry audit currently supports orthorhombic boxes.')
    bonds = []
    for f in system.getForces():
        if isinstance(f, mm.HarmonicBondForce):
            for i in range(f.getNumBonds()):
                a, b, length, _ = f.getBondParameters(i)
                bonds.append((int(a), int(b), length.value_in_unit(u.nanometer)))
    for i in range(system.getNumConstraints()):
        a, b, length = system.getConstraintParameters(i)
        bonds.append((int(a), int(b), length.value_in_unit(u.nanometer)))
    idx = np.asarray([(a, b) for a, b, _ in bonds], dtype=int)
    lengths = np.asarray([r for _, _, r in bonds])
    dx = xyz[idx[:, 0]] - xyz[idx[:, 1]]
    dx -= np.rint(dx / np.diag(box)) * np.diag(box)
    ratio = np.linalg.norm(dx, axis=1) / lengths
    if not np.isfinite(ratio).all() or ratio.min() < .5 or ratio.max() > 1.8:
        raise ValueError(f'{state}: severely stretched/scaled bond coordinates (ratio {ratio.min():.3g}–{ratio.max():.3g}).')
    return {'particles': n, 'net_charge_e': float(parameters[:, 0].sum()), 'residue_counts': counts,
            'periodic_box_nm': box.tolist(), 'cutoff_nm': nb.getCutoffDistance().value_in_unit(u.nanometer),
            'constraints': system.getNumConstraints(), 'force_classes': [type(f).__name__ for f in system.getForces()],
            'bond_length_ratio_min_max': [float(ratio.min()), float(ratio.max())]}, masses, parameters


def audit(cfg, base):
    loaded = {s: load_endpoint(base, cfg['states'][s]) for s in ('R', 'P')}
    reports, mass, params, keys = {}, {}, {}, {}
    for s, (system, pdb, provenance) in loaded.items():
        reports[s], mass[s], params[s] = audit_endpoint(system, pdb, s)
        reports[s]['provenance'] = provenance
        keys[s] = atom_keys(pdb, s)
    mapping_path = resolve(base, cfg['atom_map'])
    pairs = json.loads(read_bytes(mapping_path))['pairs']
    norm = lambda ref: (str(ref[0]), str(ref[1]), str(ref[2]), str(ref[3]))
    mapped_r, mapped_p = [norm(a) for a, _ in pairs], [norm(b) for _, b in pairs]
    if (len(pairs) != len(keys['R']) or len(pairs) != len(keys['P']) or
        len(set(mapped_r)) != len(pairs) or len(set(mapped_p)) != len(pairs) or
        set(mapped_r) != set(keys['R']) or set(mapped_p) != set(keys['P'])):
        raise ValueError('R-to-P map is not a complete atom-identity bijection.')
    lookup = {s: {key: i for i, key in enumerate(keys[s])} for s in ('R', 'P')}
    ri, pi = [lookup['R'][a] for a in mapped_r], [lookup['P'][b] for b in mapped_p]
    if not np.allclose(mass['R'][ri], mass['P'][pi], atol=1e-6, rtol=0):
        raise ValueError('Mapped R/P masses disagree.')
    if not np.allclose(reports['R']['periodic_box_nm'], reports['P']['periodic_box_nm']):
        raise ValueError('R/P periodic boxes disagree.')
    for key in ('net_charge_e', 'residue_counts'):
        if key == 'net_charge_e' and abs(reports['R'][key] - reports['P'][key]) > 1e-6:
            raise ValueError('Endpoint charges disagree.')
    # Use a linear pass rather than repeatedly traversing the topology.
    def ion_data(s):
        return {tuple(k[1:]): (params[s][i], np.asarray(loaded[s][1].positions[i].value_in_unit(u.nanometer)))
                for i, (k, a) in enumerate(zip(keys[s], loaded[s][1].topology.atoms())) if a.residue.name in IONS}
    ir, ip = ion_data('R'), ion_data('P')
    if set(ir) != set(ip) or any(not np.allclose(ir[k][0], ip[k][0]) for k in ir):
        raise ValueError('Mapped common ions differ between states.')
    report = {'schema': 'mhetase_wt_endpoint_audit_v1', 'openmm_version': mm.__version__,
              'classical_endpoint_inputs_passed': True, 'evb_ready': False, 'states': reports,
              'mapping': {'pairs': len(pairs), 'complete_bijection': True, 'mapped_masses_match': True,
                          'particle_index_order_identical': ri == pi, 'common_ions': len(ir)},
              'scope': 'Static input audit only. No energies, force checks, dynamics, or reaction validation.'}
    return report, loaded


def choose_platform(name, threads):
    if name == 'auto':
        available = {mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())}
        name = next((s for s in ('CUDA', 'OpenCL', 'CPU', 'Reference') if s in available), None)
    platform = mm.Platform.getPlatformByName(name)
    props = {'Threads': str(threads)} if name == 'CPU' else ({'Precision': 'mixed'} if name in ('CUDA', 'OpenCL') else {})
    return platform, props


def force_summary(context, atoms):
    state = context.getState(getEnergy=True, getForces=True, getPositions=True)
    force = np.asarray(state.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole / u.nanometer))
    xyz = np.asarray(state.getPositions(asNumpy=True).value_in_unit(u.nanometer))
    energy = float(state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole))
    if not np.isfinite(force).all() or not np.isfinite(xyz).all() or not math.isfinite(energy):
        raise RuntimeError('Nonfinite endpoint energy, forces, or positions; run stopped.')
    lengths = np.linalg.norm(force, axis=1)
    mask = np.array([a.residue.name not in WATER for a in atoms])
    return {'potential_kj_mol': energy, 'max_force_kj_mol_nm': float(lengths.max()),
            'rms_nonwater_force_kj_mol_nm': float(np.sqrt(np.mean(lengths[mask]**2))),
            'max_nonwater_force_kj_mol_nm': float(lengths[mask].max())}


def simulate(state_name, cfg, loaded, output, platform_override=None):
    system, pdb, provenance = loaded
    output.mkdir(parents=True, exist_ok=False)
    atoms = list(pdb.topology.atoms())
    xyz = np.asarray(pdb.positions.value_in_unit(u.nanometer))
    restraint = mm.CustomExternalForce('0.5*k*periodicdistance(x,y,z,x0,y0,z0)^2')
    restraint.addGlobalParameter('k', cfg['restraint_k_kj_mol_nm2'])
    for name in ('x0', 'y0', 'z0'):
        restraint.addPerParticleParameter(name)
    selection = [a.index for a in atoms if a.element is not None and a.element.symbol != 'H'
                 and a.residue.name not in WATER | IONS]
    if not selection:
        raise ValueError('No solute heavy atoms selected for restraints.')
    for i in selection:
        restraint.addParticle(i, xyz[i].tolist())
    system.addForce(restraint)
    seed = cfg['seed'] + (1 if state_name == 'P' else 0)
    integrator = mm.LangevinMiddleIntegrator(cfg['temperature_kelvin'] * u.kelvin,
                                            cfg['friction_per_ps'] / u.picosecond, cfg['timestep_fs'] * u.femtosecond)
    integrator.setConstraintTolerance(1e-6)
    integrator.setRandomNumberSeed(seed)
    platform, props = choose_platform(platform_override or cfg['platform'], cfg['cpu_threads'])
    simulation = app.Simulation(pdb.topology, system, integrator, platform, props)
    simulation.context.setPositions(pdb.positions)
    report = {'schema': 'mhetase_wt_classical_smoke_run_v1', 'status': 'running', 'state': state_name,
              'platform': platform.getName(), 'platform_properties': props, 'openmm_version': mm.__version__,
              'settings': cfg, 'provenance': provenance, 'restrained_heavy_atoms': len(selection),
              'ensemble': 'restrained NVT', 'physical_duration_ps': cfg['steps'] * cfg['timestep_fs'] / 1000,
              'production_equilibrated': False, 'evb_or_reaction_simulation': False}
    report_path = output / 'run_summary.json'
    write_json(report_path, report)
    started = time.monotonic()
    try:
        report['before_minimization'] = force_summary(simulation.context, atoms)
        print(f'{state_name}: PME restrained minimization ({cfg["minimize_max_iterations"]} iterations maximum)', flush=True)
        simulation.minimizeEnergy(tolerance=cfg['minimize_tolerance_kj_mol_nm'] * u.kilojoule_per_mole / u.nanometer,
                                  maxIterations=cfg['minimize_max_iterations'])
        report['after_minimization'] = force_summary(simulation.context, atoms)
        with (output / 'minimized.pdb').open('w') as handle:
            app.PDBFile.writeFile(pdb.topology, simulation.context.getState(getPositions=True).getPositions(), handle, keepIds=True)
        simulation.context.setVelocitiesToTemperature(cfg['temperature_kelvin'] * u.kelvin, seed)
        simulation.context.applyVelocityConstraints(1e-6)
        simulation.reporters.append(app.StateDataReporter(str(output / 'trace.csv'), cfg['report_interval'],
            step=True, time=True, potentialEnergy=True, kineticEnergy=True, totalEnergy=True, temperature=True,
            speed=True, separator=','))
        simulation.reporters.append(app.DCDReporter(str(output / 'trajectory.dcd'), cfg['report_interval']))
        simulation.reporters.append(app.CheckpointReporter(str(output / 'checkpoint.chk'), cfg['checkpoint_interval']))
        print(f'{state_name}: {cfg["steps"]} steps, {report["physical_duration_ps"]:.3g} ps restrained NVT on {platform.getName()}', flush=True)
        md_started = time.monotonic()
        while simulation.currentStep < cfg['steps']:
            simulation.step(min(cfg['report_interval'], cfg['steps'] - simulation.currentStep))
            report['last_check'] = force_summary(simulation.context, atoms)
            report['completed_steps'] = simulation.currentStep
            write_json(report_path, report)
            simulation.saveCheckpoint(str(output / 'checkpoint.chk'))
            print(f'{state_name}: {simulation.currentStep}/{cfg["steps"]} steps; E={report["last_check"]["potential_kj_mol"]:.3f} kJ/mol', flush=True)
        report['md_wall_seconds'] = time.monotonic() - md_started
        report['md_seconds_per_step'] = report['md_wall_seconds'] / cfg['steps']
        report['final'] = force_summary(simulation.context, atoms)
        final = simulation.context.getState(getPositions=True, getVelocities=True, getEnergy=True, getParameters=True)
        with (output / 'final.pdb').open('w') as handle:
            app.PDBFile.writeFile(pdb.topology, final.getPositions(), handle, keepIds=True)
        (output / 'state.xml').write_text(mm.XmlSerializer.serialize(final))
        (output / 'restrained_system.xml.gz').write_bytes(gzip.compress(mm.XmlSerializer.serialize(system).encode(), mtime=0))
        report['status'] = 'completed_finite_short_test'
    except Exception as error:
        report['status'] = 'failed'
        report['error'] = str(error)
        raise
    finally:
        report['wall_seconds'] = time.monotonic() - started
        write_json(report_path, report)
        for reporter in simulation.reporters:
            # DCD/CSV file handles are released when their reporters are destroyed.
            if hasattr(reporter, '_out') and hasattr(reporter._out, 'flush'):
                reporter._out.flush()
    print(f'Saved {output}', flush=True)
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode', choices=('audit', 'run'), default='audit')
    parser.add_argument('--config', type=Path, default=ROOT / 'amber_lane/configs/wt_short.json')
    parser.add_argument('--state', choices=('R', 'P', 'both'), default='R')
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'runs/wt_short')
    parser.add_argument('--platform', choices=('auto', 'CPU', 'CUDA', 'OpenCL', 'Reference'))
    parser.add_argument('--steps', type=int, help='Override the MD step count for a timing test.')
    parser.add_argument('--minimize-iterations', type=int, help='Override the finite minimization iteration budget.')
    parser.add_argument('--run', action='store_true')
    args = parser.parse_args(argv)
    cfg = load_config(args.config.resolve())
    for key, override in (('steps', args.steps), ('minimize_max_iterations', args.minimize_iterations)):
        if override is not None:
            if override <= 0:
                raise ValueError(f'{key} override must be positive.')
            cfg[key] = override
    report, loaded = audit(cfg, args.config.resolve().parent)
    print(json.dumps(report, indent=2))
    if args.mode == 'audit':
        return 0
    if not args.run:
        raise ValueError('Pass --run to start the restrained classical endpoint test.')
    out = args.output_dir.resolve()
    states = ('R', 'P') if args.state == 'both' else (args.state,)
    if any((out / state).exists() for state in states):
        raise FileExistsError('Run output already exists. Choose a new --output-dir; existing results are preserved.')
    out.mkdir(parents=True, exist_ok=True)
    write_json(out / 'input_audit.json', report)
    for state in states:
        simulate(state, cfg, loaded[state], out / state, args.platform)
    return 0


if __name__ == '__main__':
    try:
        raise SystemExit(main())
    except (ValueError, RuntimeError, FileNotFoundError, FileExistsError, mm.OpenMMException) as error:
        raise SystemExit(f'Error: {error}')
