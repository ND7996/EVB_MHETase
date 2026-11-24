#!/usr/bin/env python3
"""Find the structural event behind a jump of the EVB gap between lambda windows.

Reads trajectory.dcd of one mapping-FEP replica (written every 1000 steps by run_leg_mapping_fep.py) and prints the
reactive-pair distances (A) per frame/window, so you can see WHICH atoms move when the gap flips (e.g. 400 -> 50 kcal/mol).
No OpenMM/mdtraj needed: numpy only. Frames are assigned to windows assuming (equil_steps + prod_steps) / 1000 frames per window.

Usage (from EVB_MHPet_run):
  python scripts/diagnose_flip.py runs/classical/leg1_R_I_fep/replica3 --lam-min 0.7125 --lam-max 0.725 --detail 0.7175
Atoms are looked up (chain '1', residue id, name) in classical/inputs/coordinates/mhetase_P3_reactant_endpoint.pdb, as evb_leg_common.py does:
dry atoms keep their index in every solvated state, so the same indices address the run's trajectory.dcd.
"""
import argparse, json, struct, sys
from pathlib import Path
import numpy as np

# Step 1 reactive pairs (resid, atom name). Edit if the residue numbering in your PDB differs.
ATOMS = {'C1': (183, 'C1'), 'Ow': (562, 'O'), 'Hw2': (562, 'H2'), 'NE2': (486, 'NE2'), 'ND1': (486, 'ND1'), 'HD1': (486, 'HD1'), 'OD2': (450, 'OD2')}
PAIRS = [('C1', 'Ow'), ('Ow', 'Hw2'), ('Hw2', 'NE2'), ('ND1', 'HD1'), ('HD1', 'OD2')]


def read_dcd(path, need=None):
    """Minimal CHARMM/OpenMM DCD reader -> (frames [n, natoms, 3] only for atoms in `need`, cells [n, 3] in A)."""
    with open(path, 'rb') as f:
        buf = f.read()
    pos = 0
    def rec():
        nonlocal pos
        n = struct.unpack_from('<i', buf, pos)[0]; data = buf[pos + 4: pos + 4 + n]; pos += 8 + n; return data
    h = rec(); assert h[:4] == b'CORD', 'not a CHARMM-style DCD'
    ic = struct.unpack_from('<20i', h, 4); has_cell = ic[10] == 1
    rec(); natoms = struct.unpack('<i', rec())[0]
    xyz, cells = [], []
    need = np.arange(natoms) if need is None else np.asarray(need)
    while pos < len(buf):
        if has_cell:
            c = np.frombuffer(rec(), '<f8'); cells.append([c[0], c[2], c[5]])
        cols = [np.frombuffer(rec(), '<f4')[need] for _ in range(3)]
        xyz.append(np.stack(cols, 1))
    return np.array(xyz, float), (np.array(cells, float) if cells else None), natoms


def pdb_index(path):
    """{(resid, atom name): [0-based atom indices]} from a PDB or mmCIF (.cif) file, via OpenMM (the run's own env has it)."""
    import openmm.app as app
    path = Path(path)
    top = (app.PDBxFile(str(path)) if path.suffix.lower() in ('.cif', '.pdbx') else app.PDBFile(str(path))).topology
    out = {}
    for at in top.atoms():
        try: rid = int(at.residue.id)
        except ValueError: continue
        out.setdefault((str(at.residue.chain.id), rid, at.name.strip()), []).append(at.index)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('replica_dir', type=Path); ap.add_argument('--index-pdb', type=Path, default=Path(__file__).resolve().parents[1] / 'classical/inputs/coordinates/mhetase_P3_reactant_endpoint.pdb', help='original dry R PDB: its atom indices are the same in every solvated state (as in evb_leg_common.py)')
    ap.add_argument('--lam-min', type=float, default=0.0); ap.add_argument('--lam-max', type=float, default=1.0)
    ap.add_argument('--detail', type=float, default=None, help='print every frame of the window with this lambda')
    ap.add_argument('--frames-per-window', type=int, default=None)
    a = ap.parse_args()
    d = a.replica_dir
    sm = {}
    for js in sorted(d.glob('*.json')):
        try: j = json.loads(js.read_text())
        except Exception: continue
        if 'windows' in j and 'prod_steps' in j: sm = j; break
    lam = np.array(sm['windows'], float) if sm else None
    fpw = a.frames_per_window or (round((sm['equil_steps'] + sm['prod_steps']) / 1000) if sm else None)
    if lam is None or not fpw: sys.exit('could not read windows/steps from the replica summary JSON; pass --frames-per-window and run from a finished replica')

    pidx = pdb_index(a.index_pdb); sel = {}
    for k, key in ATOMS.items():
        hit = pidx.get(('1',) + key, []) or [i for (c, r, n), v in pidx.items() if (r, n) == key for i in v]
        if not hit: sys.exit(f'atom {k} {key} not found in {a.index_pdb}; edit ATOMS at the top of the script')
        if len(hit) > 1: print(f'WARN {k} {key} matches {len(hit)} atoms; using the first')
        sel[k] = hit[0]
    need = sorted(set(sel.values())); pos_of = {v: i for i, v in enumerate(need)}
    xyz, cells, natoms = read_dcd(d / 'trajectory.dcd', need)
    nfr = len(xyz); print(f'{nfr} frames, expected {len(lam) * fpw} = {len(lam)} windows x {fpw} frames/window')
    if nfr != len(lam) * fpw: print('WARN frame count differs: window assignment below is approximate')

    def dist(fr, p, q):
        v = xyz[fr, pos_of[sel[p]]] - xyz[fr, pos_of[sel[q]]]
        if cells is not None: v -= cells[fr] * np.round(v / cells[fr])
        return np.linalg.norm(v, axis=-1)

    hdr = '  '.join(f'{p}-{q}' for p, q in PAIRS)
    print(f'\nper-window mean distances (A): lambda   {hdr}')
    for w, l in enumerate(lam):
        if not (a.lam_min <= l <= a.lam_max): continue
        fr = np.arange(w * fpw, min((w + 1) * fpw, nfr))
        if len(fr) == 0: continue
        print(f'{l:.4f}  ' + '  '.join(f'{dist(fr, p, q).mean():6.2f}' for p, q in PAIRS))
    if a.detail is not None:
        w = int(np.argmin(abs(lam - a.detail))); fr = np.arange(w * fpw, min((w + 1) * fpw, nfr))
        print(f'\nframe-by-frame, window lambda={lam[w]:.4f} (equilibration frames come first)\nframe   {hdr}')
        for f in fr: print(f'{f - w * fpw:3d}    ' + '  '.join(f'{dist(f, p, q):6.2f}' for p, q in PAIRS))


if __name__ == '__main__':
    main()
