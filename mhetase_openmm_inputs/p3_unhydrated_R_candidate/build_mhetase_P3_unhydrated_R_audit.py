"""Build the unhydrated P3 reactant prototype for force-field auditing only.

The P3 structure contains the enzyme and catalytic water but no bulk solvent.
This system is therefore not a valid environment for production EVB sampling.
It uses the per-atom and bonded OPLS data in SMT_param.log and the matching
PDB order to audit atom mapping and parameter parsing only.
"""
from __future__ import annotations

import math
import os
import sys
from collections import deque
from pathlib import Path

import openmm
import numpy as np
from openmm import app, unit

EVB_SRC = Path(os.environ.get("EVBOPENMM_SRC", r"D:\EVBOpenMM\src")).resolve()
EVB_PACKAGE_INIT = (EVB_SRC / "evbopenmm" / "__init__.py").resolve()
if not EVB_PACKAGE_INIT.is_file():
    raise ImportError(f"EVBOpenMM source checkout not found: {EVB_SRC}")
sys.path[:] = [entry for entry in sys.path if Path(entry or ".").resolve() != EVB_SRC]
sys.path.insert(0, str(EVB_SRC))
import evbopenmm  # noqa: E402
if Path(evbopenmm.__file__).resolve() != EVB_PACKAGE_INIT:
    raise ImportError(
        f"Imported EVBOpenMM from {evbopenmm.__file__}, expected checkout {EVB_PACKAGE_INIT}."
    )
from evbopenmm.parameterizer.opls import parse_ffld  # noqa: E402

PDB = Path(r"D:\MHETase\P3_MHETase\initial_structure.pdb")
FFLD = Path(r"D:\MHETase\P3_MHETase\SMT_param.log")
OUT = Path(__file__).resolve().parent / "mhetase_P3_unhydrated_R_audit_system.xml"
OPLS_AAM = Path(__file__).resolve().parent / "opls_aam_source" / "oplsaam.ff"

KCAL_TO_KJ = 4.184


def pair_graph_distances(adjacency: list[set[int]]) -> tuple[set[tuple[int, int]], set[tuple[int, int]]]:
    """Return 1-2/1-3 exclusions and 1-4 pairs, deduplicated."""
    near: set[tuple[int, int]] = set()
    one_four: set[tuple[int, int]] = set()
    for start, direct in enumerate(adjacency):
        seen = {start: 0}
        queue = deque([start])
        while queue:
            at = queue.popleft()
            d = seen[at]
            if d == 3:
                continue
            for nxt in adjacency[at]:
                if nxt not in seen:
                    seen[nxt] = d + 1
                    queue.append(nxt)
        for other, d in seen.items():
            if other <= start:
                continue
            key = (start, other)
            if d in (1, 2):
                near.add(key)
            elif d == 3:
                one_four.add(key)
    return near, one_four


def add_disulfide_terms(pdb, ff, adjacency, bond_force, angle_force, torsion_force):
    """Repair disulfides omitted by the Schrodinger protein-prep FFLD export.

    Parameters are taken from the official Yale OPLS-AA/M GROMACS bundle in
    ``opls_aam_source/oplsaam.ff``. The FFLD file's Cys LJ values match that
    CYS2 template; its sulfur and side-chain charges do not, so use the
    documented neutral disulfide CYS2 charges for linked residues.
    """
    if not (OPLS_AAM / "aminoacids.rtp").is_file() or not (OPLS_AAM / "ffbonded.itp").is_file():
        raise FileNotFoundError("Official OPLS-AA/M parameter bundle is not present")
    atoms = list(pdb.topology.atoms())
    xyz = pdb.positions.value_in_unit(unit.angstrom)
    sulfurs = [a.index for a in atoms if a.name == "SG" and a.residue.name == "CYS"]
    disulfides = []
    for p, i in enumerate(sulfurs):
        for j in sulfurs[p + 1:]:
            d = float(np.linalg.norm(xyz[i] - xyz[j]))
            if 1.75 <= d <= 2.25:
                disulfides.append((i, j, d))
    if len(disulfides) != 5:
        raise ValueError(f"Expected 5 crystallographic disulfides, found {len(disulfides)}: {disulfides}")

    # OPLS-AA/M CYS2 (aka CYX) side-chain charges and nonbonded values.
    # LJ parameters are already correct in the full FFLD assignment; assert
    # this before replacing only the charge distribution.
    cys2_q = {"CB": 0.0975, "HB2": 0.0600, "HB3": 0.0600, "SG": -0.2175}
    linked_residue_indices = {i for i, j, _ in disulfides} | {j for i, j, _ in disulfides}
    for residue_index in linked_residue_indices:
        residue = atoms[residue_index].residue
        residue_atoms = {a.name: a.index for a in residue.atoms()}
        if not set(cys2_q).issubset(residue_atoms):
            raise ValueError(f"CYS {residue.id} does not match CYS2 atom inventory")
        for atom_name, q in cys2_q.items():
            ix = residue_atoms[atom_name]
            params = ff.atoms[ix]
            if atom_name == "CB" and (abs(params.sigma - 3.5) > 1e-4 or abs(params.epsilon - 0.066) > 1e-4):
                raise ValueError(f"CYS {residue.id} CB LJ parameters disagree with CYS2")
            if atom_name == "SG" and (abs(params.sigma - 3.6) > 1e-4 or abs(params.epsilon - 0.355) > 1e-4):
                raise ValueError(f"CYS {residue.id} SG LJ parameters disagree with CYS2")
            params.charge = q

    # From Yale OPLS-AA/M ffbonded.itp: S-S equilibrium 0.20380 nm,
    # k=138908.8 kJ mol^-1 nm^-2; CT-S-S angle 103.7 degrees,
    # k=569.024 kJ mol^-1 rad^-2; CT-S-S-CT OPLS coefficients in kJ/mol.
    ss_k_kcal_a2 = 166.0  # exact unit conversion of 138908.8 GROMACS kJ/nm^2
    ss_r0_a = 2.038
    angle_k_openmm = 569.024
    angle0 = math.radians(103.7)
    torsion_coeffs_kj = (-27.45332, 10.70058, 31.02018, -14.26744)
    for sg_i, sg_j, _distance in disulfides:
        res_i, res_j = atoms[sg_i].residue, atoms[sg_j].residue
        cb_i = next(a.index for a in res_i.atoms() if a.name == "CB")
        cb_j = next(a.index for a in res_j.atoms() if a.name == "CB")
        ssi, ssj = ff.atoms[sg_i].name, ff.atoms[sg_j].name
        cbi, cbj = ff.atoms[cb_i].name, ff.atoms[cb_j].name
        # The names in this FFLD log are serial-index labels; index lookup
        # above preserves its verified one-to-one PDB atom order.
        adjacency[sg_i].add(sg_j)
        adjacency[sg_j].add(sg_i)
        bond_force.addBond(sg_i, sg_j, (ss_r0_a * 0.1) * unit.nanometer,
                           (2.0 * ss_k_kcal_a2 * KCAL_TO_KJ / 0.01) * unit.kilojoule_per_mole / unit.nanometer**2)
        angle_force.addAngle(cb_i, sg_i, sg_j, angle0 * unit.radian,
                             angle_k_openmm * unit.kilojoule_per_mole / unit.radian**2)
        angle_force.addAngle(sg_i, sg_j, cb_j, angle0 * unit.radian,
                             angle_k_openmm * unit.kilojoule_per_mole / unit.radian**2)
        indices = (cb_i, sg_i, sg_j, cb_j)
        for periodicity, coeff, phase in ((1, torsion_coeffs_kj[0], 0.0),
                                           (2, torsion_coeffs_kj[1], math.pi),
                                           (3, torsion_coeffs_kj[2], 0.0),
                                           (4, torsion_coeffs_kj[3], math.pi)):
            if abs(coeff) > 1.0e-10:
                torsion_force.addTorsion(*indices, periodicity, phase * unit.radian,
                                         (0.5 * coeff) * unit.kilojoule_per_mole)
        print(f"disulfide={res_i.id}:{res_j.id} distance_A={_distance:.3f}")
    return disulfides


def main() -> None:
    pdb = app.PDBFile(str(PDB))
    ff = parse_ffld(FFLD)
    atoms = list(pdb.topology.atoms())
    if len(atoms) != len(ff.atoms):
        raise ValueError(f"PDB has {len(atoms)} atoms but FFLD has {len(ff.atoms)}")

    # The P3 FFLD names are serial labels, so verify the full ordered element
    # inventory before using FFLD atom index as the PDB particle index.
    pdb_elements = [a.element.symbol.upper() for a in atoms]
    ff_elements = [a.vdw_symbol[0].upper() for a in ff.atoms]
    if pdb_elements != ff_elements:
        mismatch = next(i for i, pair in enumerate(zip(pdb_elements, ff_elements)) if pair[0] != pair[1])
        raise ValueError(f"PDB/FFLD element-order mismatch at atom {mismatch + 1}")

    system = openmm.System()
    for atom in atoms:
        system.addParticle(atom.element.mass)

    box = pdb.topology.getPeriodicBoxVectors()
    if box is None:
        raise ValueError("PDB has no periodic box vectors")
    system.setDefaultPeriodicBoxVectors(*box)

    # Use the OPLS geometric sigma/epsilon convention and EVBOpenMM-compatible
    # force layout. The source is Schrödinger FFLD 4.1.0/OPLSAA plus a separate
    # Yale OPLS-AA/M disulfide patch; exact parameter-set equivalence is unverified.
    # Use PME for Coulomb and a dedicated CustomNonbondedForce for LJ terms.
    coulomb = openmm.NonbondedForce()
    coulomb.setNonbondedMethod(openmm.NonbondedForce.PME)
    coulomb.setCutoffDistance(1.0 * unit.nanometer)
    coulomb.setEwaldErrorTolerance(5.0e-4)
    coulomb.setUseDispersionCorrection(False)

    lj = openmm.CustomNonbondedForce(
        "4*epsilon*((sigma/r)^12-(sigma/r)^6);"
        "sigma=sqrt(sigma1*sigma2);epsilon=sqrt(epsilon1*epsilon2)"
    )
    lj.addPerParticleParameter("sigma")
    lj.addPerParticleParameter("epsilon")
    lj.setNonbondedMethod(openmm.CustomNonbondedForce.CutoffPeriodic)
    lj.setCutoffDistance(1.0 * unit.nanometer)
    lj.setUseLongRangeCorrection(True)

    bond_force = openmm.HarmonicBondForce()
    angle_force = openmm.HarmonicAngleForce()
    torsion_force = openmm.PeriodicTorsionForce()

    name_to_index = ff.index_of()
    adjacency = [set() for _ in atoms]
    for a, b, k, r0 in ff.stretch:
        i, j = name_to_index[a], name_to_index[b]
        adjacency[i].add(j)
        adjacency[j].add(i)
        bond_force.addBond(i, j, (r0 * 0.1) * unit.nanometer,
                           (2.0 * k * KCAL_TO_KJ / 0.01) * unit.kilojoule_per_mole / unit.nanometer**2)

    disulfides = add_disulfide_terms(pdb, ff, adjacency, bond_force, angle_force, torsion_force)

    for a, b, c, k, theta in ff.bending:
        angle_force.addAngle(name_to_index[a], name_to_index[b], name_to_index[c],
                             math.radians(theta) * unit.radian,
                             (2.0 * k * KCAL_TO_KJ) * unit.kilojoule_per_mole / unit.radian**2)

    for a, b, c, d, v1, v2, v3, v4 in ff.proper:
        indices = (name_to_index[a], name_to_index[b], name_to_index[c], name_to_index[d])
        for periodicity, amplitude, phase in ((1, v1, 0.0), (2, v2, math.pi),
                                               (3, v3, 0.0), (4, v4, math.pi)):
            if abs(amplitude) > 1.0e-10:
                torsion_force.addTorsion(*indices, periodicity, phase * unit.radian,
                                         (0.5 * amplitude * KCAL_TO_KJ) * unit.kilojoule_per_mole)
    for a, b, c, d, v2 in ff.improper:
        if abs(v2) > 1.0e-10:
            torsion_force.addTorsion(name_to_index[a], name_to_index[b], name_to_index[c], name_to_index[d],
                                     2, math.pi * unit.radian,
                                     (0.5 * v2 * KCAL_TO_KJ) * unit.kilojoule_per_mole)

    for i, atom in enumerate(ff.atoms):
        coulomb.addParticle(atom.charge * unit.elementary_charge,
                            0.0 * unit.nanometer,
                            0.0 * unit.kilojoule_per_mole)
        lj.addParticle([atom.sigma * 0.1, atom.epsilon * KCAL_TO_KJ])

    near, one_four = pair_graph_distances(adjacency)
    for i, j in sorted(near | one_four):
        if (i, j) in one_four:
            charge_product = 0.5 * ff.atoms[i].charge * ff.atoms[j].charge
            sigma14 = math.sqrt(ff.atoms[i].sigma * ff.atoms[j].sigma) * 0.1
            epsilon14 = 0.5 * math.sqrt(ff.atoms[i].epsilon * ff.atoms[j].epsilon) * KCAL_TO_KJ
        else:
            charge_product = 0.0
            sigma14 = 0.0
            epsilon14 = 0.0
        coulomb.addException(i, j, charge_product * unit.elementary_charge**2,
                             sigma14 * unit.nanometer,
                             epsilon14 * unit.kilojoule_per_mole)
        lj.addExclusion(i, j)

    # Keep the OPLS 1-4 interactions in NonbondedForce exceptions. EVBOpenMM
    # reads those exceptions when it rebuilds the EVB nonbonded partitions;
    # a separate CustomBondForce would be omitted from that partition.
    for force in (coulomb, lj, bond_force, angle_force, torsion_force):
        system.addForce(force)

    out_text = openmm.XmlSerializer.serialize(system)
    OUT.write_text(out_text, encoding="utf-8")
    print(f"wrote={OUT}")
    print(f"atoms={len(atoms)} bonds={len(ff.stretch)} angles={len(ff.bending)} "
          f"proper_terms={sum(sum(abs(v) > 1e-10 for v in row[4:8]) for row in ff.proper)} "
          f"impropers={sum(abs(row[4]) > 1e-10 for row in ff.improper)}")
    net_charge = sum(a.charge for a in ff.atoms)
    print(f"near_exclusions={len(near)} one_four_pairs={len(one_four)} "
          f"formal_charge_after_CYS2_correction={net_charge:.4f} "
          f"disulfides={len(disulfides)}")
    print(f"box_vectors_nm={box}")


if __name__ == "__main__":
    main()
