#!/usr/bin/env python3
"""Shared builder for the two per-leg EVBOpenMM systems (leg 1: R->I, leg 2: I->P). build_leg() constructs the EVBSystem exactly as scripts/build_two_leg_scaffolds.py does,
so the scaffold builder, the mapping-FEP driver and the alpha/H12 fitter all use the identical system. Needs EVBOPENMM_SRC (pinned revision dedf301)."""
import argparse, gzip, json, os, sys
from pathlib import Path

P = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from evbopenmm_locator import locate
locate()  # EVBOPENMM_SRC, else external/EVBOpenMM/src (vendored, pinned dedf301), else ../EVBOpenMM/src
import numpy as np
import openmm
from openmm import app, unit
from evbopenmm.models import MorseBondParameter
from evbopenmm.system import EVBSystem


def default_args(leg, run_dir=None, write=True):
    ns = argparse.Namespace(); ns.leg = str(leg); ns.run_dir = Path(run_dir) if run_dir else (Path(os.environ['MHPET_RUN_DIR']) if os.environ.get('MHPET_RUN_DIR') else P / 'runs/classical')
    ns.params = P / 'configs/reactive_parameters_literature_v1.json'; ns.qm_region = P / 'configs/qm_region_P3_candidate.json'
    ns.cutoff_nm = 1.0; ns.output = None; ns.write = write
    if (ns.run_dir / 'droplet.json').exists():   # a folder written by scripts/droplet/carve_droplet.py: spherical droplet, non-periodic Coulomb (MM 2.0 nm, reactive atoms 9.9 nm)
        ns.boundary = 'droplet'; ns.cutoff_nm = 2.0; ns.qm_cutoff_nm = 9.9
    return ns


def build_leg(a):
    solv = a.run_dir / 'solvated'
    rec = json.loads(a.params.read_text())
    leg = rec['legs'][a.leg]; S1, S2 = leg['states']
    out = a.output or (a.run_dir / f'leg{a.leg}_{S1}_{S2}_scaffold.xml')


    def load_sys(state):
        return openmm.XmlSerializer.deserialize(gzip.decompress((solv / state / 'system.xml.gz').read_bytes()).decode())


    def pairs(name):
        return [(int(i), int(j)) for i, j in json.load(gzip.open(solv / name))['pairs']]


    R2I = dict(pairs('R_to_I_indices.json.gz')); I2P = dict(pairs('I_to_P_indices.json.gz')); R2P = dict(pairs('R_to_P_indices.json.gz'))
    # original R PDB (dry atoms keep their index in every solvated state)
    orig = app.PDBFile(str((Path(os.environ['MHPET_INPUT_DIR']) if os.environ.get('MHPET_INPUT_DIR') else P / 'classical/inputs/coordinates') / 'mhetase_P3_reactant_endpoint.pdb'))
    oidx = {(a_.residue.chain.id, str(a_.residue.id), a_.name): a_.index for a_ in orig.topology.atoms()}
    to_state = {'R': lambda i: i, 'I': lambda i: R2I[i], 'P': lambda i: R2P[i]}
    names = {'C1': ('1', '183', 'C1'), 'O1': ('1', '183', 'O1'), 'Ow': ('1', '562', 'O'), 'Hw2': ('1', '562', 'H2'), 'NE2': ('1', '486', 'NE2'),
             'ND1': ('1', '486', 'ND1'), 'HD1': ('1', '486', 'HD1'), 'OD2': ('1', '450', 'OD2')}   # R-state names; HD1 is the His N-delta proton that moves to Asp450 in option B
    react_R = {k: oidx[v] for k, v in names.items()}
    def evb_topology_file(state):
        """EVBOpenMM requires residues sharing a name to be chemically identical across states: His486 is HID (R, P) but HIP (I). Rename in a COPY of the CIF
        (force-field Systems are untouched). CIF is used because it keeps residue numbers unique (PDB wraps at 9999)."""
        pf = app.PDBxFile(str(solv / state / 'start.cif'))
        for r in pf.topology.residues():
            if r.chain.id == '1' and str(r.id) == '486': r.name = 'HIE' if state == 'I' else 'HID'   # Pinto TI2: neutral His, water proton on N-epsilon
            if r.chain.id == '1' and str(r.id) == '450': r.name = 'ASH' if state == 'I' else 'ASP'   # Asp450 protonated in the intermediate
        dest = a.run_dir / 'evb_inputs'; dest.mkdir(exist_ok=True); f = dest / f'{state}.cif'
        tmp = dest / f'.{state}.{os.getpid()}.tmp'   # atomic replace: both legs rewrite I.cif, so concurrent starts must never read a half-written file
        with tmp.open('w') as h: app.PDBxFile.writeFile(pf.topology, pf.positions, h, keepIds=True)
        os.replace(tmp, f)
        return f


    evb_files = {s: evb_topology_file(s) for s in (S1, S2)}
    pdbs = {s: app.PDBxFile(str(evb_files[s])) for s in (S1, S2)}
    refs_by_index = {}
    for s, pf in pdbs.items():
        d = {at.index: (s, str(at.residue.chain.id), int(at.residue.id), str(at.name).strip()) for at in pf.topology.atoms()}
        if len(set(d.values())) != len(d): raise ValueError(f'{s}: atom references are not unique')
        refs_by_index[s] = d
    pair_idx = {(S1, S2): None}
    mapping = {}
    f12 = {('R', 'I'): R2I, ('I', 'P'): I2P}[(S1, S2)]
    for i, j in f12.items(): mapping[refs_by_index[S1][i]] = refs_by_index[S2][j]
    if len(mapping) != pdbs[S1].topology.getNumAtoms() or len(set(mapping.values())) != len(mapping): raise ValueError('map is not a bijection')

    systems = {s: load_sys(s) for s in (S1, S2)}
    for s in (S1, S2):
        print(s, 'particles', systems[s].getNumParticles(), flush=True)
    for i, j in f12.items():
        m1 = systems[S1].getParticleMass(i).value_in_unit(unit.dalton); m2 = systems[S2].getParticleMass(j).value_in_unit(unit.dalton)
        if abs(m1 - m2) > 1e-6: raise ValueError(f'mass mismatch {i}->{j}: {m1} vs {m2}')

    relay_pairs = {'ND1-HD1': ('ND1', 'HD1'), 'HD1-OD2': ('HD1', 'OD2')}   # His486 -> Asp450 relay (Pinto-matched option B intermediate)
    pairdefs = {'1': {'C1-Ow': ('C1', 'Ow'), 'Ow-Hw2': ('Ow', 'Hw2'), 'Hw2-NE2': ('Hw2', 'NE2'), **relay_pairs},
                '2': {'C1-O1': ('C1', 'O1'), 'O1-Hw2': ('O1', 'Hw2'), 'Hw2-NE2': ('Hw2', 'NE2'), **relay_pairs}}[a.leg]
    morse, soft_ab, pair_report = {}, {}, {}
    for pname, (x, y) in pairdefs.items():
        ix, iy = to_state[S1](react_R[x]), to_state[S1](react_R[y])
        key = (refs_by_index[S1][ix], refs_by_index[S1][iy])
        pd = leg['pairs'][pname]; mp = pd.get('morse_override') or rec['morse_literature'][pd['morse_from']]
        morse[key] = MorseBondParameter(r0_nm=mp['r0_nm'], de_kj_mol=mp['De_kJ_mol'], alpha_per_nm=mp['alpha_per_nm'])
        soft_ab[key] = (pd['softpair']['A_kJ_mol'], pd['softpair']['B_per_nm'])
        pair_report[pname] = {'refs': [list(key[0]), list(key[1])], 'morse': mp, 'softpair': pd['softpair'], 'match': pd['match']}

    qmj = json.loads(a.qm_region.read_text())
    qm_refs = []
    for e in qmj['explicit_atom_references_R']:
        i = oidx[(str(e[1]), str(e[2]), str(e[3]))]
        qm_refs.append(refs_by_index[S1][to_state[S1](i)])
    print('QM atoms', len(qm_refs), flush=True)

    res_names = {'1': {'STP', 'STM', 'HID', 'HIE', 'ASP', 'ASH', 'HOH'}, '2': {'STM', 'TPA', 'HIE', 'HID', 'ASH', 'ASP', 'SER'}}[a.leg]
    evb = EVBSystem({s: str(evb_files[s]) for s in (S1, S2)}, force_field='amber14', lj_combining='lorentz-berthelot',
                    atom_mapping=mapping, prebuilt_state_systems=systems, evb_initial_state=S1,
                    reactive_residue_names=res_names, auto_build_forces=False)
    box = pdbs[S1].topology.getPeriodicBoxVectors()
    droplet = getattr(a, 'boundary', 'periodic') == 'droplet'   # spherical droplet (SCAAS, scripts/droplet/): non-periodic, plain Coulomb; periodic PME stays the default and is unchanged
    qm_cut = getattr(a, 'qm_cutoff_nm', a.cutoff_nm)
    if droplet:
        evb._boundary_mode = 'nonperiodic'; evb._mm_nonbonded_cutoff_nm = a.cutoff_nm; evb._qm_nonbonded_cutoff_nm = qm_cut
    else:
        evb._boundary_mode = 'periodic'; evb._electrostatics_mode = 'per_state'; evb._ewald_error_tolerance = 5e-4
        evb._mm_nonbonded_cutoff_nm = evb._qm_nonbonded_cutoff_nm = a.cutoff_nm
    evb.set_qm_atoms(qm_refs)
    vd = evb.validate_diabat_topology(raise_on_error=True)
    detected = evb.get_forming_breaking_bond_pairs()
    want = {evb._normalize_reactive_pair(k) for k in morse}
    got = {evb._normalize_reactive_pair(k) for k in detected}
    print('detected reactive pairs:', len(got), 'expected:', len(want), flush=True)
    if got != want:
        print('DETECTED:', sorted(map(str, got))); print('EXPECTED:', sorted(map(str, want))); sys.exit('reactive pairs detected from the bond graphs differ from the literature pair list')
    # canonical order (EVBOpenMM build_reactive_forces steps 1-7), with per-pair literature soft-pair values
    evb.add_vdw_forces(mm_cutoff_distance=a.cutoff_nm, qm_cutoff_distance=qm_cut)
    evb.add_bond_forces(); evb.add_angle_forces(); evb.add_torsion_forces()
    evb.replace_reactive_bonds_with_morse(morse)
    evb.add_reactive_softpair_vdw_forces(softpair_ab_by_pair=soft_ab, reactive_pairs=list(morse.keys()))
    evb.add_state_dependent_onethree_exclusion_patches()
    scaf = evb.evb_scaffold
    if scaf is None: raise RuntimeError('EVBOpenMM did not create a scaffold')
    bx = None
    if not droplet:
        scaf.setDefaultPeriodicBoxVectors(*box)
        bx = box[0][0].value_in_unit(unit.nanometer)
        for f in scaf.getForces():
            if isinstance(f, openmm.NonbondedForce) and f.getNonbondedMethod() == openmm.NonbondedForce.PME:
                assert 2 * f.getCutoffDistance().value_in_unit(unit.nanometer) < bx
    if getattr(a, 'write', True):
        if out.exists() or out.with_suffix('.metadata.json').exists(): raise FileExistsError(f'Preserving existing scaffold: {out}')
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(openmm.XmlSerializer.serialize(scaf))
    def _summ(x):
        from dataclasses import is_dataclass, asdict
        if is_dataclass(x): return asdict(x)
        try: return {'count': len(x), 'first': [str(y) for y in list(x)[:4]]}
        except TypeError: return str(x)
    vd_summary = {st: [_summ(item) for item in (tup if isinstance(tup, (tuple, list)) else [tup])] for st, tup in dict(vd).items()}
    meta = {'leg': a.leg, 'states': [S1, S2], 'status': 'PROVISIONAL scaffold: literature (transferred) Morse/soft-pair, I = Pinto-matched option B (HIE486 + ASH450) but still a classical, unvalidated intermediate, alpha/H12 NOT set',
            'particles': scaf.getNumParticles(), 'forces': scaf.getNumForces(), 'box_nm': bx, 'cutoff_nm': a.cutoff_nm, 'lj_combining': 'lorentz-berthelot', 'electrostatics': ('plain Coulomb, non-periodic droplet: MM cutoff %.2f nm, reactive (QM) atoms %.2f nm' % (a.cutoff_nm, qm_cut)) if droplet else 'PME per state, ewald tol 5e-4',
            'reactive_pairs': pair_report, 'qm_atoms': len(qm_refs), 'validate_diabat_topology': vd_summary, 'parameter_record': str(a.params),
            'force_types': [type(f).__name__ for f in scaf.getForces()]}
    if getattr(a, 'write', True):
        out.with_suffix('.metadata.json').write_text(json.dumps(meta, indent=1, default=str))
        print(f'Wrote {out} ({scaf.getNumParticles()} particles, {scaf.getNumForces()} forces)')
    return dict(evb=evb, scaffold=scaf, meta=meta, pdbs=pdbs, S1=S1, S2=S2, out=out, evb_files=evb_files, box=box, refs_by_index=refs_by_index, mapping=mapping)
