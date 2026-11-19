"""QM region + MM environment for a state's active site (R, I or P).

QM region (39 atoms per state, no hand-picked atoms): side chains of Ser183 (+ the acyl/TPA ligand), His486 and Asp450 (everything except N, H, CA, HA, C, O),
the attacking water (R only) and the TPA residue (P only). Cut bond CA-C(side chain) is capped with a hydrogen link atom placed along the bond at 1.09 A.
MM environment: electrostatic embedding with the state's own force-field charges, all non-QM atoms within CUTOFF of the QM region, except the backbone atoms of the three
cut residues (N,H,CA,HA,C,O; a nearly neutral group adjacent to the cut). QM-MM Lennard-Jones is added separately by the engine.
"""
import gzip
from pathlib import Path
import numpy as np
import openmm as mm
import openmm.app as app

BACKBONE = {'N', 'H', 'CA', 'HA', 'C', 'O'}
CUT_RESIDUES = ('183', '486', '450')
ELEM = {'C': 'C', 'N': 'N', 'O': 'O', 'H': 'H', 'S': 'S'}


def build(state, run_dir, cutoff=15.0, wrap=True):
    run_dir = Path(run_dir)
    pdb = app.PDBFile(str(run_dir / 'solvated' / state / 'short_run/final.pdb'))
    system = mm.XmlSerializer.deserialize(gzip.decompress((run_dir / 'solvated' / state / 'system.xml.gz').read_bytes()).decode())
    nb = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)][0]
    atoms = list(pdb.topology.atoms())
    pos = np.array(pdb.positions.value_in_unit(__import__('openmm.unit', fromlist=['x']).angstrom))
    box = np.array([v[i].value_in_unit(__import__('openmm.unit', fromlist=['x']).angstrom) for i, v in enumerate(pdb.topology.getPeriodicBoxVectors())])
    q = np.zeros(len(atoms)); sig = np.zeros(len(atoms)); eps = np.zeros(len(atoms))
    for i in range(len(atoms)):
        c, s, e = nb.getParticleParameters(i)
        q[i], sig[i], eps[i] = c._value, s._value * 10.0, e._value / 4.184   # e, Angstrom, kcal/mol
    qm, cut_bb, link = [], [], []
    for r in atoms[0].residue.chain.topology.residues():
        rid = (r.chain.id, str(r.id))
        sel = None
        if rid[0] == '1' and rid[1] in CUT_RESIDUES:
            sel = [a for a in r.atoms() if a.name not in BACKBONE]; cut_bb += [a.index for a in r.atoms() if a.name in BACKBONE]
            ca = [a for a in r.atoms() if a.name == 'CA'][0]
            bonded = [b.atom2 if b.atom1 == ca else b.atom1 for b in r.bonds() if ca in (b.atom1, b.atom2)]
            c1 = [a for a in bonded if a.name not in BACKBONE][0]
            h = pos[c1.index] + 1.09 * (pos[ca.index] - pos[c1.index]) / np.linalg.norm(pos[ca.index] - pos[c1.index])
            link.append({'residue': rid[1], 'qm_atom': c1.index, 'mm_atom': ca.index, 'xyz': h})
        elif (state == 'R' and rid == ('1', '562')) or (state == 'P' and r.name == 'TPA' and rid[0] == 'Z'):
            sel = list(r.atoms())
        if sel: qm += [a.index for a in sel]
    qm = sorted(qm)
    elems = [atoms[i].element.symbol for i in qm] + ['H'] * len(link)
    xyz = np.vstack([pos[qm]] + [np.array([l['xyz']]) for l in link])
    qm_set = set(qm); excl = qm_set | set(cut_bb)
    cen = pos[qm].mean(0)
    p = pos.copy()
    if wrap: p = p - box * np.round((p - cen) / box)
    d = np.linalg.norm(p[:, None, :] - p[qm][None, :, :], axis=2).min(axis=1) if len(p) < 0 else None
    mmidx = np.array([i for i in range(len(atoms)) if i not in excl])
    dmin = np.min(np.linalg.norm(p[mmidx][:, None, :] - p[qm][None, :, :], axis=2), axis=1)
    keep = mmidx[dmin < cutoff]
    return {'state': state, 'qm_indices': qm, 'qm_names': [(atoms[i].residue.name, atoms[i].residue.id, atoms[i].name) for i in qm], 'elems': elems, 'qm_xyz': xyz,
            'links': link, 'n_atoms_qm': len(qm), 'qm_charge_sum_mm': float(q[qm].sum()), 'mm_idx': keep, 'mm_xyz': p[keep], 'mm_q': q[keep], 'mm_sigma': sig[keep], 'mm_eps': eps[keep],
            'qm_sigma': sig[qm], 'qm_eps': eps[qm], 'mm_total_charge': float(q[keep].sum()), 'excluded_backbone': cut_bb, 'cutoff': cutoff}


if __name__ == '__main__':
    import sys
    for s in 'RIP':
        b = build(s, sys.argv[1] if len(sys.argv) > 1 else 'runs/classical')
        print(s, 'QM atoms', b['n_atoms_qm'], '+links', len(b['links']), 'sum MM charge in QM atoms %.3f' % b['qm_charge_sum_mm'], '| MM point charges', len(b['mm_idx']), 'net %.3f' % b['mm_total_charge'])
