#!/usr/bin/env python3
"""Keep the reacting water of step 1 (R -> I) in the reactive pocket, and check that it is there.

Why: in state R the nucleophilic water (residue 562) is an ordinary water with no force holding it near the substrate carbon C1.
It diffuses away during equilibration and the early lambda windows (seen: C1-Ow 16-21 A at lambda >= 0.72, 3.3 A in the starting structure), so the
reactant ensemble is wrong and the gap profile has a hole where the water travels back. The fix is a flat-bottom restraint on C1-Ow:
E = 0 for r <= r0 and 0.5*k*(r - r0)^2 beyond, with r0 = 4.0 A by default. It is the SAME in every window and state.

How it enters the energies: the force goes into an OpenMM force group that EVBOpenMM does not register. EVBOpenMM computes the diabatic state energies
(and therefore the gap) from registered groups only, so the restraint changes the dynamics but not E_R, E_I or the gap. Because it is common to both states, the
reweighting from the mapping ensemble to the diabatic ensembles is unaffected (the restraint cancels in the weights). It is inactive wherever C1-Ow < r0.

Second, optional restraint (--restrain-orientation): the same kind of flat-bottom restraint on Hw2-NE2 (default zero up to 2.5 A), which keeps the water's hydrogen
Hw2 pointing at the His NE2 base. Without it the water rotates away from NE2 during R equilibration (Hw2-NE2 2.05 A in the start structure, 6.5 A after
equilibration) and re-forms the H-bond abruptly at lambda ~0.96 (gap 370 -> 253, a thin region in the profile). Same unregistered force group method, so it does not
enter the state energies or the gap. It fixes the reactant pose: its use must be stated wherever the profile is reported.

Atoms are looked up as evb_leg_common.py does: chain '1', residue id and name in classical/inputs/coordinates/mhetase_P3_reactant_endpoint.pdb
(dry atoms keep their index in every solvated state).
"""
from pathlib import Path
import itertools
import os
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DRY_R_PDB = (Path(os.environ['MHPET_INPUT_DIR']) if os.environ.get('MHPET_INPUT_DIR') else ROOT / 'classical/inputs/coordinates') / 'mhetase_P3_reactant_endpoint.pdb'   # MHPET_INPUT_DIR: per-structure (Pedro variants) override
ATOMS = {'C1': ('1', '183', 'C1'), 'Ow': ('1', '562', 'O'), 'Hw2': ('1', '562', 'H2'), 'NE2': ('1', '486', 'NE2')}
KCAL = 4.184
R0_NM_DEFAULT = 0.40            # 4.0 A (the starting structure has 3.3 A)
R0_HW2_NM_DEFAULT = 0.25        # 2.5 A for Hw2-NE2 (starting structure 2.05 A, H-bond 1.6-2.0 A)
K_KJ_NM2_DEFAULT = 4184.0       # 10 kcal/mol/A^2


def reactive_indices(pdb=DRY_R_PDB):
    import openmm.app as app
    top = app.PDBFile(str(pdb)).topology
    idx = {(a.residue.chain.id, str(a.residue.id), a.name): a.index for a in top.atoms()}
    missing = [k for k in ATOMS.values() if k not in idx]
    if missing: raise KeyError(f'reactive atoms not found in {pdb}: {missing}')
    return {name: idx[key] for name, key in ATOMS.items()}


def min_image_distance(p, q, box_nm):
    """Minimum-image distance (nm) for any periodic box (3x3 array of vectors in nm, rows = vectors); no box -> plain distance."""
    d = np.asarray(p, float) - np.asarray(q, float)
    if box_nm is None: return float(np.linalg.norm(d))
    box = np.asarray(box_nm, float)
    best = np.inf
    for s in itertools.product((-1, 0, 1), repeat=3):
        best = min(best, float(np.linalg.norm(d + np.dot(s, box))))
    return best


def distances_from_structure(path, indices=None):
    """C1-Ow and Hw2-NE2 distances (A) in a PDB/CIF (box taken from the file)."""
    import openmm.app as app, openmm.unit as u
    path = Path(path)
    f = app.PDBxFile(str(path)) if path.suffix.lower() in ('.cif', '.pdbx') else app.PDBFile(str(path))
    x = np.array(f.positions.value_in_unit(u.nanometer))
    bv = f.topology.getPeriodicBoxVectors()
    box = None if bv is None else np.array([[c.value_in_unit(u.nanometer) for c in v] for v in bv])
    ix = indices or reactive_indices()
    return {'C1-Ow_A': 10 * min_image_distance(x[ix['C1']], x[ix['Ow']], box), 'Hw2-NE2_A': 10 * min_image_distance(x[ix['Hw2']], x[ix['NE2']], box), 'natoms': len(x)}


def add_pair_restraint(system, i, j, r0_nm, k_kj_nm2=K_KJ_NM2_DEFAULT, group=None, name='FlatBottomRestraint'):
    """Add a flat-bottom distance restraint between atoms i and j in an UNREGISTERED force group (see module doc). Returns (force, group)."""
    import openmm as mm
    used = {f.getForceGroup() for f in system.getForces()}
    if group is None:
        free = [g for g in range(32) if g not in used]
        if not free: raise RuntimeError('no free OpenMM force group for the water restraint')
        group = free[0]
    elif group in used:
        raise RuntimeError(f'force group {group} is already used by another force')
    f = mm.CustomBondForce('0.5*kw*step(r-r0)*(r-r0)^2')       # per-bond parameters: two restraints with different r0 can coexist in one System
    f.addPerBondParameter('kw'); f.addPerBondParameter('r0')
    f.addBond(int(i), int(j), [float(k_kj_nm2), float(r0_nm)])
    f.setUsesPeriodicBoundaryConditions(True)
    f.setName(name)
    f.setForceGroup(group)
    system.addForce(f)
    return f, group


def add_water_restraint(system, c1, ow, r0_nm=R0_NM_DEFAULT, k_kj_nm2=K_KJ_NM2_DEFAULT, group=None):
    """Flat-bottom C1-Ow restraint (reacting water kept near the substrate carbon). Returns (force, group)."""
    return add_pair_restraint(system, c1, ow, r0_nm, k_kj_nm2, group, 'ReactiveWaterFlatBottomRestraint')


def add_orientation_restraint(system, hw2, ne2, r0_nm=R0_HW2_NM_DEFAULT, k_kj_nm2=K_KJ_NM2_DEFAULT, group=None):
    """Flat-bottom Hw2-NE2 restraint (reacting water's hydrogen kept toward the His NE2 base). Returns (force, group)."""
    return add_pair_restraint(system, hw2, ne2, r0_nm, k_kj_nm2, group, 'ReactiveWaterOrientationRestraint')
