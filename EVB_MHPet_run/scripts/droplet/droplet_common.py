#!/usr/bin/env python3
"""Shared builder for the spherical-droplet (SCAAS) version of one leg. It reuses evb_leg_common.build_leg (same reactive terms, Morse/soft-pair values, QM region)
with boundary='droplet' (non-periodic, plain Coulomb: MM cutoff 2.0 nm, reactive atoms see everything, 9.9 nm) and then switches on the Q6-style SCAAS boundary:
radial wall on the waters, polarisation restraint, shell restraint (heavy atoms beyond 85 % of R), and a stiff restraint (200 kcal/mol/A^2) holding every protein atom
outside R at its starting position. Ions in the droplet get the weak shell restraint so they cannot evaporate.
run_dir = the folder written by carve_droplet.py (it contains droplet.json)."""
import argparse, json, math, os, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from evb_leg_common import build_leg, default_args, P
import numpy as np
import openmm
from openmm import unit

WATER = {'HOH', 'WAT', 'TIP3', 'SOL'}


def droplet_args(leg, run_dir, write=False, cutoff_nm=2.0, qm_cutoff_nm=9.9):
    a = default_args(leg, run_dir, write=write); a.boundary = 'droplet'; a.cutoff_nm = cutoff_nm; a.qm_cutoff_nm = qm_cutoff_nm; return a


def build_droplet_leg(leg, run_dir, backend='cpp', temperature=303.15, enable=True, cutoff_nm=2.0, qm_cutoff_nm=9.9, **scaas_kw):
    run_dir = Path(run_dir); meta = json.loads((run_dir / 'droplet.json').read_text())
    assert meta['leg'] == str(leg), f"{run_dir} was carved for leg {meta['leg']}"
    b = build_leg(droplet_args(leg, run_dir, False, cutoff_nm, qm_cutoff_nm)); evb = b['evb']
    R_A = float(meta['radius_A']); c = meta['centre_nm']
    if os.environ.get('MHPET_DROPLET_NEUTRALIZE') == '1':   # opt-in test: make every protein residue centred outside R neutral (same in all states); inside charge unchanged
        rep = evb.neutralize_outside_sphere(solvent_radius_angstrom=R_A, center=openmm.Vec3(*c) * unit.nanometer, apply=True)
        print('neutralize_outside_sphere:', dict(rep), flush=True); b['neutralize'] = dict(rep)
    if enable:
        # lists replicate EVBOpenMM's automatic choice (protein beyond R -> stiff restraint, heavy atoms beyond 0.85 R -> shell restraint) and add the ions to the shell set
        S1 = b['S1']; top = b['pdbs'][S1].topology; pos = np.array(b['pdbs'][S1].positions.value_in_unit(unit.nanometer)); cen = np.array(c)
        excl, shell = [], []
        for at in top.atoms():
            if at.residue.name.strip().upper() in WATER: continue
            r = float(np.linalg.norm(pos[at.index] - cen)) * 10.0
            heavy = at.element is not None and at.element.atomic_number != 1
            if r > R_A: excl.append(at.index)
            elif heavy and (r > 0.85 * R_A or at.residue.name.strip().upper() in ('NA', 'CL')): shell.append(at.index)
        kw = dict(solvent_radius_angstrom=R_A, center=openmm.Vec3(*c) * unit.nanometer, temperature=temperature, polarisation=True, charge_correction=True,
                  solute_total_charge_e=float(meta['charge_inside_sphere_e']), pol_update_steps=100, excluded_atom_indices=excl, shell_atom_indices=shell, backend=backend)
        kw.update(scaas_kw)
        b['scaas'] = dict(evb.enable_scaas(**kw)); b['scaas_lists'] = {'excluded': len(excl), 'shell': len(shell)}
    b['droplet'] = meta; return b


def positions_nm(b):
    return np.array(b['pdbs'][b['S1']].positions.value_in_unit(unit.nanometer))
