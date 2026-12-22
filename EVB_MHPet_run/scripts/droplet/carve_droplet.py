#!/usr/bin/env python3
"""Carve a spherical droplet out of the periodic, solvated R/I/P states of one leg, keeping the lab force-field parameters EXACTLY.

What it does (read-only on the inputs):
  1. takes an equilibrated periodic structure of the FIRST state of the leg (leg 1: R, leg 2: I), centre = the acyl carbon C1;
  2. keeps every 'dry' atom (protein, substrate, the reacting water 562; chain 1: the first atoms of every state, 8091 in the wild type) and only the bulk waters / ions whose oxygen (ion) lies within
     RADIUS of C1 (waters are put in their nearest periodic image first);
  3. writes the three state Systems (R, I, P) with the SAME solvent molecules kept in all three (so the atom maps stay a bijection) by deleting particles and
     the bonds/angles/torsions/nonbonded entries that involve them (no force-field rebuild, so no parameter can change);
  4. writes the renumbered index maps, the carved topologies/positions and droplet.json (centre, counts, charge inside the sphere).
Output folder has the same layout build_leg() reads (solvated/<S>/system.xml.gz, start.cif, *_to_*_indices.json.gz), so it can be used as --run-dir.
Usage: python scripts/droplet/carve_droplet.py --run-dir <variant>/classical --leg 1 --radius 25 --out <variant>/classical/droplet25_leg1
Needs MHPET_INPUT_DIR (folder with mhetase_P3_reactant_endpoint.pdb) like the other scripts."""
import argparse, gzip, json, os, sys
from pathlib import Path
import numpy as np
import openmm as mm
import openmm.app as app
import openmm.unit as u
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from water_restraint import reactive_indices

SOLVENT = {'HOH', 'WAT', 'NA', 'CL', 'Na+', 'Cl-'}


def load_pairs(path):
    return np.array(json.load(gzip.open(path))['pairs'], dtype=np.int64)


def full_map(pairs, n):
    m = np.full(n, -1, dtype=np.int64); m[pairs[:, 0]] = pairs[:, 1]
    assert (m >= 0).all() and len(set(m.tolist())) == n, 'map is not a bijection'
    return m


def subset_system(sy, keep):
    """New System containing only particles `keep` (sorted old indices) with every term that involves a dropped particle removed. Dropped particles must belong to
    whole molecules (every term touches only kept or only dropped atoms)."""
    keep = list(keep); new_of = {o: n for n, o in enumerate(keep)}
    assert sy.getNumConstraints() == 0 and sy.getNumVirtualSites() == 0 if hasattr(sy, 'getNumVirtualSites') else sy.getNumConstraints() == 0
    ns = mm.System()
    for o in keep: ns.addParticle(sy.getParticleMass(o))
    stats = {}
    def inside(idx):
        k = [i in new_of for i in idx]
        if any(k) and not all(k): raise ValueError(f'a term straddles kept and dropped atoms: {idx}')
        return all(k)
    for f in sy.getForces():
        t = type(f).__name__; g = None
        if isinstance(f, mm.HarmonicBondForce):
            g = mm.HarmonicBondForce(); n = 0
            for b in range(f.getNumBonds()):
                i, j, r0, k = f.getBondParameters(b)
                if inside((i, j)): g.addBond(new_of[i], new_of[j], r0, k); n += 1
            stats[t] = stats.get(t, []) + [(f.getNumBonds(), n)]
        elif isinstance(f, mm.HarmonicAngleForce):
            g = mm.HarmonicAngleForce(); n = 0
            for b in range(f.getNumAngles()):
                i, j, k_, th, kk = f.getAngleParameters(b)
                if inside((i, j, k_)): g.addAngle(new_of[i], new_of[j], new_of[k_], th, kk); n += 1
            stats[t] = stats.get(t, []) + [(f.getNumAngles(), n)]
        elif isinstance(f, mm.PeriodicTorsionForce):
            g = mm.PeriodicTorsionForce(); n = 0
            for b in range(f.getNumTorsions()):
                i, j, k_, l, per, ph, kk = f.getTorsionParameters(b)
                if inside((i, j, k_, l)): g.addTorsion(new_of[i], new_of[j], new_of[k_], new_of[l], per, ph, kk); n += 1
            stats[t] = stats.get(t, []) + [(f.getNumTorsions(), n)]
        elif isinstance(f, mm.NonbondedForce):
            g = mm.NonbondedForce()
            g.setNonbondedMethod(mm.NonbondedForce.CutoffNonPeriodic); g.setCutoffDistance(f.getCutoffDistance())
            g.setUseDispersionCorrection(False); g.setUseSwitchingFunction(f.getUseSwitchingFunction())
            if f.getUseSwitchingFunction(): g.setSwitchingDistance(f.getSwitchingDistance())
            for o in keep: g.addParticle(*f.getParticleParameters(o))
            n = 0
            for e in range(f.getNumExceptions()):
                i, j, qq, sg, ep = f.getExceptionParameters(e)
                if inside((i, j)): g.addException(new_of[i], new_of[j], qq, sg, ep); n += 1
            stats[t] = stats.get(t, []) + [(f.getNumExceptions(), n)]
        elif isinstance(f, mm.CMMotionRemover):
            continue
        else:
            raise NotImplementedError(f'force {t} not handled')
        g.setForceGroup(f.getForceGroup())
        try: g.setName(f.getName())
        except Exception: pass
        ns.addForce(g)
    return ns, stats


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run-dir', type=Path, required=True); ap.add_argument('--leg', choices=['1', '2'], required=True)
    ap.add_argument('--radius', type=float, default=25.0, help='droplet radius in A around C1')
    ap.add_argument('--frame', type=Path, default=None, help='equilibrated periodic structure of the first state of the leg (default eq/R_rep1 for leg 1, eq/I_rep1 for leg 2)')
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    S1, S2 = {'1': ('R', 'I'), '2': ('I', 'P')}[a.leg]; solv = a.run_dir / 'solvated'
    frame = a.frame or a.run_dir / f'eq/{S1}_rep1/equilibrated.cif'
    if a.out.exists(): sys.exit(f'Preserving existing output: {a.out}')
    pf = app.PDBxFile(str(frame)) if frame.suffix == '.cif' else app.PDBFile(str(frame)); top = pf.topology
    x = np.array(pf.positions.value_in_unit(u.nanometer)); n = len(x)
    bv = top.getPeriodicBoxVectors(); assert bv is not None, 'the frame needs a periodic box'
    box = np.array([bv[i][i].value_in_unit(u.nanometer) for i in range(3)])
    # maps (R numbering is the reference of the original files)
    R2I = full_map(load_pairs(solv / 'R_to_I_indices.json.gz'), n); I2P = full_map(load_pairs(solv / 'I_to_P_indices.json.gz'), n); R2P = full_map(load_pairs(solv / 'R_to_P_indices.json.gz'), n)
    inv = lambda m: np.argsort(m)
    to = {('R', 'R'): np.arange(n), ('R', 'I'): R2I, ('R', 'P'): R2P, ('I', 'I'): np.arange(n), ('I', 'R'): inv(R2I), ('I', 'P'): I2P}   # S1 index -> state index
    ndry = min(at.index for at in top.atoms() if at.residue.chain.id != '1')
    print(f'dry (non-bulk-solvent) atoms: {ndry}', flush=True)
    for nm, m in (('R_to_I', R2I), ('I_to_P', I2P), ('R_to_P', R2P)):
        assert (m[ndry:] == np.arange(ndry, n)).all() and (m[:ndry] < ndry).all(), f'{nm}: solvent is not identity or dry atoms leave the dry block'
    res_solvent = [r for r in top.residues() if r.name in SOLVENT and r.chain.id != '1']
    assert min(next(r.atoms()).index for r in res_solvent) == ndry and sum(len(list(r.atoms())) for r in res_solvent) == n - ndry
    C1_R = reactive_indices()['C1']; C1 = int(to[('R', S1)][C1_R]); centre = x[C1].copy()
    # nearest image of every solvent molecule to the centre; dry atoms are left exactly as they are (whole protein in this frame)
    xs = x.copy(); keep_mol = []; ions = []
    for r in res_solvent:
        idx = [at.index for at in r.atoms()]; ref = x[idx[0]]       # oxygen (or the ion) is the first atom
        d = ref - centre; shift = -box * np.round(d / box); xs[idx] = x[idx] + shift
        if np.linalg.norm(d + shift) <= a.radius / 10.0:
            keep_mol.append(idx)
            if r.name not in ('HOH', 'WAT'): ions.append((r.name, idx[0]))
    keep_S1 = np.array(sorted(list(range(ndry)) + [i for m in keep_mol for i in m]))
    # dry-atom sanity: bonds of the frame are intact (no protein split by the box)
    bad = [(b[0].index, b[1].index) for b in top.bonds() if b[0].index < ndry and b[1].index < ndry and np.linalg.norm(xs[b[0].index] - xs[b[1].index]) > 0.25]
    assert not bad, f'dry bonds longer than 2.5 A (protein split by the periodic box?): {bad[:5]}'
    dist_dry = np.linalg.norm(xs[:ndry] - centre, axis=1)
    out = a.out; (out / 'solvated').mkdir(parents=True)
    states = ['R', 'I', 'P']; rank = {}; keepX = {}; stats_all = {}; pos_X = {}
    for X in states:
        mp = to[(S1, X)]; keepX[X] = np.sort(mp[keep_S1]); rank[X] = {int(o): k for k, o in enumerate(keepX[X])}
        px = np.zeros_like(xs); px[mp] = xs; pos_X[X] = px
    # droplet maps (X numbering -> Y numbering) restricted to kept atoms
    def droplet_map(X, Y):
        src = full_map(load_pairs(solv / f'{X}_to_{Y}_indices.json.gz'), n)
        pairs = [[rank[X][int(i)], rank[Y][int(src[i])]] for i in keepX[X]]
        assert len({q[1] for q in pairs}) == len(pairs) == len(keepX[Y])
        return pairs
    for X in states:
        sy = mm.XmlSerializer.deserialize(gzip.decompress((solv / X / 'system.xml.gz').read_bytes()).decode())
        ns, st = subset_system(sy, keepX[X]); stats_all[X] = {k: v for k, v in st.items()}
        d = out / 'solvated' / X; d.mkdir()
        (d / 'system.xml.gz').write_bytes(gzip.compress(mm.XmlSerializer.serialize(ns).encode(), 6))
        tp = app.PDBxFile(str(solv / X / 'start.cif')).topology
        assert tp.getNumAtoms() == n
        keepset = set(int(i) for i in keepX[X]); mod = app.Modeller(tp, [mm.Vec3(0, 0, 0)] * n * u.nanometer)
        mod.delete([r for r in tp.residues() if not any(at.index in keepset for at in r.atoms())])
        # Modeller.delete keeps the surviving atoms in order, so the new index equals the rank
        mod.topology.setPeriodicBoxVectors(None)
        assert mod.topology.getNumAtoms() == len(keepX[X]), 'topology and system subsets disagree'
        pos = pos_X[X][keepX[X]] * u.nanometer
        with (d / 'start.cif').open('w') as h: app.PDBxFile.writeFile(mod.topology, pos, h, keepIds=True)
        with (d / 'start.pdb').open('w') as h: app.PDBFile.writeFile(mod.topology, pos, h, keepIds=True)
    for X, Y in (('R', 'I'), ('I', 'P'), ('R', 'P')):
        (out / 'solvated' / f'{X}_to_{Y}_indices.json.gz').write_bytes(gzip.compress(json.dumps({'schema': 'droplet_carved_v1', 'pairs': droplet_map(X, Y)}).encode()))
    # charge inside the sphere (dry atoms within the radius + ions kept) for the SCAAS charge correction, per first state
    sy1 = mm.XmlSerializer.deserialize(gzip.decompress((out / 'solvated' / S1 / 'system.xml.gz').read_bytes()).decode())
    nb = [f for f in sy1.getForces() if isinstance(f, mm.NonbondedForce)][0]
    q = np.array([nb.getParticleParameters(i)[0].value_in_unit(u.elementary_charge) for i in range(sy1.getNumParticles())])
    inside_dry = dist_dry <= a.radius / 10.0
    q_in = float(q[:ndry][inside_dry].sum() + sum(q[rank[S1][i]] for _, i in ions))
    nw = sum(1 for m in keep_mol if len(m) == 3)
    meta = {'leg': a.leg, 'states': [S1, S2], 'first_state': S1, 'radius_A': a.radius, 'centre_atom_R_index': int(C1_R), 'centre_atom_first_state_index': C1, 'centre_nm': [float(v) for v in centre],
            'frame': str(frame), 'frame_box_nm': [float(v) for v in box], 'n_dry': ndry, 'n_waters_kept': nw, 'ions_kept': [[nm_, int(i)] for nm_, i in ions],
            'n_particles_per_state': {X: int(len(keepX[X])) for X in states}, 'dry_atoms_inside_radius': int(inside_dry.sum()), 'dry_atoms_outside_radius': int((~inside_dry).sum()),
            'dry_max_distance_A': float(10 * dist_dry.max()), 'charge_inside_sphere_e': q_in, 'subset_term_counts_(original,kept)': {X: stats_all[X] for X in states}}
    (out / 'droplet.json').write_text(json.dumps(meta, indent=1))
    print(json.dumps({k: meta[k] for k in ('radius_A', 'centre_nm', 'n_waters_kept', 'ions_kept', 'n_particles_per_state', 'dry_atoms_inside_radius', 'dry_atoms_outside_radius', 'charge_inside_sphere_e')}, indent=1))
    print('wrote', out)


if __name__ == '__main__':
    main()
