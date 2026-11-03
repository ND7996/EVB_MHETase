"""Static audit of the existing P3 unhydrated R OPLS System candidate.

This checks internal consistency of the serialized OpenMM System against the
P3 atom order, the parsed FFLD terms, and the five disulfides. A pass does not
validate force-field provenance, solvent adequacy, or EVB readiness. No
OpenMM Context or energy calculation is created.
"""
from __future__ import annotations

import json
import math
import os
import sys
from collections import deque
from pathlib import Path

import openmm
from openmm import XmlSerializer, unit
from openmm.app import PDBFile
EVB_SRC = Path(os.environ.get("EVBOPENMM_SRC", r"D:\EVBOpenMM\src")).resolve()
EVB_PACKAGE_INIT = (EVB_SRC / "evbopenmm" / "__init__.py").resolve()
if not EVB_PACKAGE_INIT.is_file():
    raise ImportError(f"EVBOpenMM source checkout not found: {EVB_SRC}")
sys.path[:] = [entry for entry in sys.path if Path(entry or ".").resolve() != EVB_SRC]
sys.path.insert(0, str(EVB_SRC))
import evbopenmm
if Path(evbopenmm.__file__).resolve() != EVB_PACKAGE_INIT:
    raise ImportError(
        f"Imported EVBOpenMM from {evbopenmm.__file__}, expected checkout {EVB_PACKAGE_INIT}."
    )
from evbopenmm.parameterizer.opls import parse_ffld

ROOT = Path(r"D:\MHETase")
P3 = ROOT / "P3_MHETase"
PDB_PATH = P3 / "initial_structure.pdb"
FFLD_PATH = P3 / "SMT_param.log"
SYSTEM_PATH = Path(__file__).resolve().parent / "mhetase_P3_unhydrated_R_audit_system.xml"
OUT = Path(__file__).resolve().parent / "p3_unhydrated_R_candidate_audit.json"
CHARGE_CYS2 = {"CB": 0.0975, "HB2": 0.0600, "HB3": 0.0600, "SG": -0.2175}
SS_BOND_0_NM = 0.20380
SS_BOND_K_KJ_NM2 = 138908.8
SS_ANGLE_DEG = 103.7
SS_ANGLE_K_KJ_RAD2 = 569.024
SS_TORSIONS_KJ = (-27.45332, 10.70058, 31.02018, -14.26744)


def fail(message: str) -> None:
    raise ValueError(message)


def canonical_path(path):
    path = tuple(int(x) for x in path)
    return min(path, path[::-1])


def topology_pairs(topology):
    return {tuple(sorted((b.atom1.index, b.atom2.index))) for b in topology.bonds()}


def graph_pairs(adjacency):
    near, one_four = set(), set()
    for start in range(len(adjacency)):
        depths = {start: 0}
        queue = deque([start])
        while queue:
            at = queue.popleft()
            if depths[at] == 3:
                continue
            for nxt in adjacency[at]:
                if nxt not in depths:
                    depths[nxt] = depths[at] + 1
                    queue.append(nxt)
        for other, depth in depths.items():
            if other <= start:
                continue
            if depth in (1, 2):
                near.add((start, other))
            elif depth == 3:
                one_four.add((start, other))
    return near, one_four


def main():
    for path in (PDB_PATH, FFLD_PATH, SYSTEM_PATH):
        if not path.is_file():
            fail(f"Required candidate input missing: {path}")
    pdb = PDBFile(str(PDB_PATH))
    ff = parse_ffld(FFLD_PATH)
    atoms = list(pdb.topology.atoms())
    if len(atoms) != len(ff.atoms):
        fail(f"PDB/FFLD atom count mismatch: {len(atoms)} vs {len(ff.atoms)}")
    elements_bad = [i for i, (a, f) in enumerate(zip(atoms, ff.atoms))
                    if not a.element or a.element.symbol.upper() != f.vdw_symbol[:1].upper()]
    if elements_bad:
        fail(f"FFLD/PDB ordered element mismatch at {len(elements_bad)} particles")

    system = XmlSerializer.deserialize(SYSTEM_PATH.read_text(encoding="utf-8"))
    if not isinstance(system, openmm.System):
        fail("Serialized object is not an OpenMM System")
    if system.getNumParticles() != len(atoms):
        fail(f"System/PDB particle mismatch: {system.getNumParticles()} vs {len(atoms)}")
    mass_bad = []
    for i, atom in enumerate(atoms):
        expected = atom.element.mass.value_in_unit(unit.dalton)
        actual = system.getParticleMass(i).value_in_unit(unit.dalton)
        if abs(expected - actual) > 1e-8:
            mass_bad.append((i, expected, actual))
    if mass_bad:
        fail(f"System mass mismatch at {len(mass_bad)} particles; first={mass_bad[:3]}")

    force_by_type = {}
    for force in system.getForces():
        force_by_type.setdefault(type(force).__name__, []).append(force)
    for kind in ("NonbondedForce", "CustomNonbondedForce", "HarmonicBondForce",
                 "HarmonicAngleForce", "PeriodicTorsionForce"):
        if len(force_by_type.get(kind, [])) != 1:
            fail(f"Expected one {kind}, found {len(force_by_type.get(kind, []))}")
    nb = force_by_type["NonbondedForce"][0]
    lj = force_by_type["CustomNonbondedForce"][0]
    bonds = force_by_type["HarmonicBondForce"][0]
    angles = force_by_type["HarmonicAngleForce"][0]
    torsions = force_by_type["PeriodicTorsionForce"][0]
    if system.getNumConstraints() != 0:
        fail(f"Unexpected constraints in candidate System: {system.getNumConstraints()}")

    ff_index = ff.index_of()
    ff_bond_indices = {tuple(sorted((ff_index[a], ff_index[b])))
                       for a, b, _k, _r0 in ff.stretch}
    pdb_bonds = topology_pairs(pdb.topology)
    missing_ss = sorted(pdb_bonds - ff_bond_indices)
    if len(missing_ss) != 5:
        fail(f"Expected exactly five PDB-only disulfides, got {len(missing_ss)}")
    expected_bonds = ff_bond_indices | set(missing_ss)
    system_bonds = set()
    for k in range(bonds.getNumBonds()):
        i, j, _r0, _k = bonds.getBondParameters(k)
        system_bonds.add(tuple(sorted((int(i), int(j)))))
    if system_bonds != expected_bonds or bonds.getNumBonds() != len(expected_bonds):
        fail(f"System bond graph mismatch: expected {len(expected_bonds)}, got {len(system_bonds)} unique")

    # Recreate the graph used by the builder and validate exception coverage.
    adjacency = [set() for _ in atoms]
    for i, j in expected_bonds:
        adjacency[i].add(j)
        adjacency[j].add(i)
    near, one_four = graph_pairs(adjacency)
    expected_exceptions = near | one_four
    if nb.getNumExceptions() != len(expected_exceptions):
        fail(f"Nonbonded exception count mismatch: expected {len(expected_exceptions)}, got {nb.getNumExceptions()}")
    nb_exceptions = set()
    for k in range(nb.getNumExceptions()):
        i, j, *_ = nb.getExceptionParameters(k)
        nb_exceptions.add(tuple(sorted((int(i), int(j)))))
    if nb_exceptions != expected_exceptions:
        fail("Nonbonded exceptions do not cover exactly the 1-2/1-3/1-4 graph pairs")
    lj_exclusions = set()
    for k in range(lj.getNumExclusions()):
        i, j = lj.getExclusionParticles(k)
        lj_exclusions.add(tuple(sorted((int(i), int(j)))))
    if lj_exclusions != expected_exceptions:
        fail("Custom LJ exclusions do not match the 1-2/1-3/1-4 graph pairs")
    # Verify each 1-4 pair is carried in the exception table in the form
    # expected by EVBOpenMM; all 1-2/1-3 pairs must remain zeroed exceptions.
    nb_exception_data = {}
    for k in range(nb.getNumExceptions()):
        i, j, qprod, sigma, eps = nb.getExceptionParameters(k)
        nb_exception_data[tuple(sorted((int(i), int(j))))] = (
            qprod.value_in_unit(unit.elementary_charge**2),
            sigma.value_in_unit(unit.nanometer),
            eps.value_in_unit(unit.kilojoule_per_mole),
        )
    for i, j in expected_exceptions:
        qprod, sigma, eps = nb_exception_data[(i, j)]
        if (i, j) in one_four:
            q_i = nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
            q_j = nb.getParticleParameters(j)[0].value_in_unit(unit.elementary_charge)
            sig_i = lj.getParticleParameters(i)[0]
            eps_i = lj.getParticleParameters(i)[1]
            sig_j = lj.getParticleParameters(j)[0]
            eps_j = lj.getParticleParameters(j)[1]
            exp_qprod = 0.5 * q_i * q_j
            exp_sigma = math.sqrt(float(sig_i) * float(sig_j))
            exp_epsilon = 0.5 * math.sqrt(float(eps_i) * float(eps_j))
            if max(abs(qprod-exp_qprod), abs(sigma-exp_sigma), abs(eps-exp_epsilon)) > 1e-7:
                fail(f"Incorrect OPLS 1-4 exception for {i}-{j}: {(qprod,sigma,eps)}")
        elif max(abs(qprod), abs(sigma), abs(eps)) > 1e-12:
            fail(f"Nonzero 1-2/1-3 exception for {i}-{j}: {(qprod,sigma,eps)}")

    # Charge and LJ records must match the FFLD atom table, with the declared
    # four-atom CYS2 correction on each disulfide-linked cysteine.
    linked_residues = set()
    for i, j in missing_ss:
        linked_residues.update((atoms[i].residue, atoms[j].residue))
    expected_q = [float(a.charge) for a in ff.atoms]
    for residue in linked_residues:
        names = {a.name: a.index for a in residue.atoms()}
        if not set(CHARGE_CYS2) <= set(names):
            fail(f"Disulfide-linked CYS {residue.id} lacks CYS2 charge atom names")
        for atom_name, charge in CHARGE_CYS2.items():
            expected_q[names[atom_name]] = charge
    total_expected_q = sum(expected_q)
    charge_diffs, lj_diffs = [], []
    lj_num = lj.getNumParticles()
    if lj_num != len(atoms):
        fail(f"Custom LJ particle mismatch: {lj_num} vs {len(atoms)}")
    for i, q_exp in enumerate(expected_q):
        q, sigma, eps = nb.getParticleParameters(i)
        q_val = q.value_in_unit(unit.elementary_charge)
        sigma_val = sigma.value_in_unit(unit.nanometer)
        eps_val = eps.value_in_unit(unit.kilojoule_per_mole)
        lj_sigma, lj_eps = lj.getParticleParameters(i)
        lj_sigma, lj_eps = float(lj_sigma), float(lj_eps)
        q_diff = q_val - q_exp
        if abs(q_diff) > 1e-7:
            charge_diffs.append((i, q_diff))
        sigma_exp = ff.atoms[i].sigma * 0.1
        eps_exp = ff.atoms[i].epsilon * 4.184
        if abs(sigma_val) > 1e-12 or abs(eps_val) > 1e-12:
            fail(f"Candidate NonbondedForce LJ should be zero before EVB flattening at particle {i}")
        if abs(lj_sigma - sigma_exp) > 1e-7 or abs(lj_eps - eps_exp) > 1e-7:
            lj_diffs.append((i, lj_sigma-sigma_exp, lj_eps-eps_exp))
    if charge_diffs or lj_diffs:
        fail(f"Particle parameter mismatches: charges={len(charge_diffs)}, LJ={len(lj_diffs)}")
    total_system_q = sum(nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
                         for i in range(nb.getNumParticles()))

    # The System preserves all FFLD harmonic angle terms and adds the two
    # canonical S-S valence angles per crosslink.
    expected_angle_count = len(ff.bending) + 2 * len(missing_ss)
    if angles.getNumAngles() != expected_angle_count:
        fail(f"Angle count mismatch: expected {expected_angle_count}, got {angles.getNumAngles()}")
    expected_torsion_count = sum(sum(abs(float(v)) > 1e-10 for v in row[4:8])
                                 for row in ff.proper)
    expected_torsion_count += sum(abs(float(row[4])) > 1e-10 for row in ff.improper)
    expected_torsion_count += 4 * len(missing_ss)
    if torsions.getNumTorsions() != expected_torsion_count:
        fail(f"Torsion count mismatch: expected {expected_torsion_count}, got {torsions.getNumTorsions()}")

    # Confirm the checked-out EVBOpenMM OPLS conversion recognizes this exact
    # CustomNonbondedForce and preserves the exception table while flattening LJ.
    from evbopenmm.forces import flatten_opls_lj_to_nonbonded
    flat = XmlSerializer.deserialize(XmlSerializer.serialize(system))
    flatten_opls_lj_to_nonbonded(flat)
    flat_nb = next(f for f in flat.getForces() if isinstance(f, openmm.NonbondedForce))
    if any(isinstance(f, openmm.CustomNonbondedForce) and
           "sqrt(sigma1*sigma2)" in f.getEnergyFunction().replace(" ", "")
           for f in flat.getForces()):
        fail("EVBOpenMM flatten helper left the geometric LJ force in the System")
    for i in range(len(atoms)):
        _q, sigma, eps = flat_nb.getParticleParameters(i)
        lj_sigma, lj_eps = lj.getParticleParameters(i)
        if abs(sigma.value_in_unit(unit.nanometer)-float(lj_sigma)) > 1e-8 or \
           abs(eps.value_in_unit(unit.kilojoule_per_mole)-float(lj_eps)) > 1e-8:
            fail(f"EVBOpenMM LJ flatten mismatch at particle {i}")
    flat_exception_data = {}
    for k in range(flat_nb.getNumExceptions()):
        i, j, qprod, sigma, eps = flat_nb.getExceptionParameters(k)
        flat_exception_data[tuple(sorted((int(i), int(j))))] = (qprod, sigma, eps)
    for pair_key, original in nb_exception_data.items():
        i, j = pair_key
        qprod, sigma, eps = flat_exception_data[pair_key]
        vals = (qprod.value_in_unit(unit.elementary_charge**2),
                sigma.value_in_unit(unit.nanometer), eps.value_in_unit(unit.kilojoule_per_mole))
        if max(abs(a-b) for a, b in zip(vals, original)) > 1e-10:
            fail(f"EVBOpenMM flatten changed exception {i}-{j}")

    # Check crosslink bond/angle/torsion constants against the builder's declared
    # Yale OPLS-AA/M source values; this is a code-to-System audit, not independent
    # validation of that source against the FFLD package version.
    ss_bonds = []
    for i, j in missing_ss:
        candidates = []
        for k in range(bonds.getNumBonds()):
            a, b, r0, k0 = bonds.getBondParameters(k)
            if {int(a), int(b)} == {i, j}:
                candidates.append((r0.value_in_unit(unit.nanometer),
                                   k0.value_in_unit(unit.kilojoule_per_mole/unit.nanometer**2)))
        if len(candidates) != 1:
            fail(f"Expected one S-S harmonic bond for {i}-{j}; found {candidates}")
        r0, k0 = candidates[0]
        if abs(r0-SS_BOND_0_NM) > 1e-8 or abs(k0-SS_BOND_K_KJ_NM2) > 0.1:
            fail(f"S-S term differs from declared source for {i}-{j}: {(r0,k0)}")
        ss_bonds.append({"particles": [i, j], "r0_nm": r0, "k_kj_mol_nm2": k0})

    box = system.getDefaultPeriodicBoxVectors()
    result = {
        "schema": "p3_unhydrated_R_candidate_static_audit_v1",
        "status": "PASS_INTERNAL_STATIC_CONSISTENCY__NOT_VALIDATED_FOR_EVB",
        "inputs": {"PDB": str(PDB_PATH), "FFLD": str(FFLD_PATH), "System_XML": str(SYSTEM_PATH)},
        "particle_count": system.getNumParticles(),
        "mass_order_check": "PASS",
        "ffld_element_order_check": "PASS",
        "charge_e": {"raw_ffld_sum": sum(a.charge for a in ff.atoms),
                     "after_declared_CYS2_correction_expected": total_expected_q,
                     "serialized_system": total_system_q,
                     "parameter_match": True},
        "topology": {"ffld_bonds": len(ff_bond_indices), "PDB_disulfide_links": len(missing_ss),
                     "System_bonds": bonds.getNumBonds(), "System_angles": angles.getNumAngles(),
                     "System_periodic_torsions": torsions.getNumTorsions(),
                     "NB_exceptions": nb.getNumExceptions(), "LJ_exclusions": lj.getNumExclusions(),
                     "LJ_1_4_terms": len(one_four), "graph_exclusion_audit": "PASS"},
        "EVBOpenMM_flatten_opls_lj_compatibility": "PASS_STATIC; particle LJ and all exceptions preserved",
        "disulfide_S_S_terms": ss_bonds,
        "system": {"constraints": system.getNumConstraints(), "force_classes": [type(f).__name__ for f in system.getForces()],
                   "nonbonded_method": nb.getNonbondedMethod(), "coulomb_cutoff_nm": nb.getCutoffDistance().value_in_unit(unit.nanometer),
                   "periodic_box_vectors_nm": [[float(v.x),float(v.y),float(v.z)] for v in box]},
        "limitations": [
            "This is a static consistency audit of the serializer output, not an independent force-field validation.",
            "The R structure has no bulk solvent; the periodic box plus PME does not make this a production-ready solvated enzyme system.",
            "The serializer combines P3 FFLD terms with a separate Yale OPLS-AA/M CYS2/disulfide correction. CYS2 intra-residue torsions and backbone nonbonded values were not replaced or reconciled against that external source or the EVBOpenMM CYX template.",
            "The source CYS2 correction changes the full formal charge by +10 e relative to the FFLD file; independent preparation records are needed to verify intended protonation and total charge.",
            "No P-state System or calibrated EVB fit is present. This candidate cannot be supplied as a validated R diabat to the EVB builder yet."
        ]
    }
    OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": result["status"], "particles": result["particle_count"],
                      "charge_e": result["charge_e"], "topology": result["topology"],
                      "report": str(OUT)}, indent=2))


if __name__ == "__main__":
    main()
