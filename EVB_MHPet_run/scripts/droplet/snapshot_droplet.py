#!/usr/bin/env python3
"""Snapshots of a droplet run from its trajectory.dcd: what does the sphere look like, and do the waters stay inside?

Needs only numpy, matplotlib and OpenMM (the DCD is read here, no extra package). The topology is the carved start structure of the first state
(<droplet-dir>/solvated/R/start.pdb for step 1, .../I/start.pdb for step 2); the atoms in the DCD are in that order.

  python scripts/droplet/snapshot_droplet.py --droplet-dir runs/spherical/E226T/droplet25_leg1 --leg 1 \
      --dcd runs/spherical/E226T/droplet25_leg1/leg1_R_I_fep/replica1/trajectory.dcd --lambdas 1.0 0.5 0.0 --out plots/droplet_snapshots/E226T_leg1

Writes <out>.png (one column per lambda: a 6 A thick slice through the sphere, plus the radial water density) and <out>.pdb (the same frames as models,
for PyMOL / VMD). Frames are written every 1000 steps, about 42 per window; lambda 1.0 is the first window (state 1), lambda 0.0 the last."""
import argparse, json, struct, sys
from pathlib import Path
import numpy as np

WATER = {'HOH', 'WAT', 'TIP3', 'SOL'}
IONS = {'NA', 'CL', 'K', 'Na+', 'Cl-'}


def read_dcd(path, want=None):
    """Return (n_frames, natoms, {frame: (natoms,3) array in A}); keeps only the frames in `want` (a set), or all if None."""
    f = open(path, 'rb'); buf = f.read(); f.close()
    pos = 0

    def rec():
        nonlocal pos
        n = struct.unpack_from('<i', buf, pos)[0]; start = pos + 4; pos = start + n + 4
        return start, n
    s, n = rec(); assert buf[s:s + 4] == b'CORD', 'not a DCD file'
    rec(); s, n = rec(); natoms = struct.unpack_from('<i', buf, s)[0]
    i = 0; out = {}
    while pos < len(buf):
        s, n = rec()
        if n == 48: s, n = rec()          # optional unit-cell record
        x0 = s; y0, _ = rec(); z0, _ = rec()
        if want is None or i in want:
            out[i] = np.stack([np.frombuffer(buf, '<f4', natoms, o) for o in (x0, y0, z0)], 1).astype(float)
        i += 1
    return i, natoms, out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--droplet-dir', type=Path, required=True); ap.add_argument('--leg', choices=['1', '2'], required=True); ap.add_argument('--dcd', type=Path, required=True)
    ap.add_argument('--lambdas', type=float, nargs='+', default=[1.0, 0.5, 0.0]); ap.add_argument('--windows', type=int, default=51)
    ap.add_argument('--frames', type=int, nargs='+', help='use these frame numbers instead of --lambdas'); ap.add_argument('--slab', type=float, default=3.0, help='half thickness of the slice (A)')
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    from openmm import app
    meta = json.loads((a.droplet_dir / 'droplet.json').read_text()); R = float(meta['radius_A']); cen = np.array(meta['centre_nm']) * 10.0
    st = 'R' if a.leg == '1' else 'I'; pdb = app.PDBFile(str(a.droplet_dir / 'solvated' / st / 'start.pdb'))
    atoms = list(pdb.topology.atoms()); names = np.array([at.name for at in atoms]); res = np.array([at.residue.name.strip().upper() for at in atoms])
    is_w = np.isin(res, list(WATER)); is_ion = np.isin(res, list(IONS)); water_O = is_w & np.array([at.element is not None and at.element.symbol == 'O' for at in atoms])
    heavy = np.array([at.element is not None and at.element.symbol != 'H' for at in atoms]); c1 = int(meta['centre_atom_first_state_index'])
    nfr, nat, _ = read_dcd(a.dcd, want=set())
    assert nat == len(atoms), f'DCD has {nat} atoms, start.pdb has {len(atoms)}'
    fpw = nfr / a.windows
    if a.frames: sel = [(f'frame {f}', f) for f in a.frames]
    else: sel = [(f'lambda {l:.2f}', min(nfr - 1, int((round((1 - l) * (a.windows - 1)) + 0.5) * fpw))) for l in a.lambdas]
    _, _, fr = read_dcd(a.dcd, want={f for _, f in sel}); print(f'{a.dcd}: {nfr} frames, {nat} atoms; using', [(t, f) for t, f in sel])
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, len(sel), figsize=(4.6 * len(sel), 8.4), squeeze=False)
    th = np.linspace(0, 2 * np.pi, 200); models = []
    for j, (title, f) in enumerate(sel):
        P = fr[f]; d = P - cen; r = np.linalg.norm(d, axis=1); slab = np.abs(d[:, 1]) < a.slab; a0 = ax[0][j]
        out_p = ~is_w & ~is_ion & (r > R); in_p = ~is_w & ~is_ion & (r <= R)
        for m, c, s, lab in [(out_p & slab, '#c9c9c9', 2, 'enzyme outside (frozen)'), (in_p & slab, '#6b6b6b', 2.5, 'enzyme inside'), (water_O & slab, '#3b8bd6', 4, 'water O'), (is_ion & slab, '#e0a000', 30, 'ion')]:
            a0.scatter(d[m, 0], d[m, 2], s=s, c=c, label=lab, linewidths=0)
        a0.scatter([d[c1, 0]], [d[c1, 2]], s=60, c='red', marker='*', label='C1 (centre)', zorder=5)
        a0.plot(R * np.cos(th), R * np.sin(th), 'k--', lw=0.8); a0.set_aspect('equal'); a0.set_xlim(-R - 8, R + 8); a0.set_ylim(-R - 8, R + 8)
        beyond = int((water_O & (r > R)).sum()); a0.set_title(f'{title} (frame {f})\nwaters beyond R: {beyond}, farthest water {r[water_O].max():.1f} A', fontsize=9)
        a0.set_xlabel('x (A)'); a0.set_ylabel('z (A)')
        if j == 0: a0.legend(fontsize=7, loc='lower left', markerscale=2, frameon=True)
        edges = np.arange(0, R + 6.01, 2.0); mid = 0.5 * (edges[1:] + edges[:-1]); cw, _ = np.histogram(r[water_O], edges); cp, _ = np.histogram(r[~is_w & ~is_ion & heavy], edges)
        a1 = ax[1][j]; a1.bar(mid - 0.4, cw, 0.8, color='#3b8bd6', label='water O'); a1.bar(mid + 0.4, cp / 3.0, 0.8, color='#6b6b6b', label='enzyme heavy atoms / 3')
        a1.axvline(R, color='k', ls='--', lw=0.8); a1.set_xlabel('distance from C1 (A), 2 A shells'); a1.set_ylabel('atoms per shell'); a1.grid(alpha=0.25)
        if j == 0: a1.legend(fontsize=7)
        nin = int((~is_w & ~is_ion & (r <= R)).sum())
        print(f'{title} frame {f}: waters {int(water_O.sum())}, beyond R {beyond}, farthest {r[water_O].max():.2f} A; enzyme atoms inside R {nin}')
        models.append(P)
    a.out.parent.mkdir(parents=True, exist_ok=True); fig.tight_layout(); fig.savefig(a.out.with_suffix('.png'), dpi=140)
    with open(a.out.with_suffix('.pdb'), 'w') as fh:
        from openmm import Vec3, unit
        app.PDBFile.writeHeader(pdb.topology, fh)
        for k, P in enumerate(models): app.PDBFile.writeModel(pdb.topology, [Vec3(*p) * 0.1 for p in P] * unit.nanometer, fh, modelIndex=k + 1)
        app.PDBFile.writeFooter(pdb.topology, fh)
    print('wrote', a.out.with_suffix('.png'), a.out.with_suffix('.pdb'))


if __name__ == '__main__': main()
