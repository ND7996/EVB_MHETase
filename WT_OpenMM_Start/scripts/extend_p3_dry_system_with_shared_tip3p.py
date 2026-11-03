"""Append shared TIP3P waters to a dry P3 OpenMM System for static auditing only.

This does not build a production endpoint: it preserves the input solute forces,
adds the TIP3P model bundled with EVBOpenMM, and serializes a coordinate-matched
System without making a Context or evaluating energies. Use only with a reviewed
dry System and the common-solvent PDB produced by prepare_p3_shared_solvent_coordinates.py.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path

import openmm
from openmm import XmlSerializer, unit
from openmm.app import PDBFile

DRY_PARTICLES = 8091
WATER_NAMES = {"HOH", "WAT", "SOL", "TIP3", "TIP3P"}
TIP3P = {
    "O": {"mass_da": 15.99943, "charge_e": -0.834, "sigma_nm": 0.3150752406575124, "epsilon_kj_mol": 0.635968},
    "H1": {"mass_da": 1.007947, "charge_e": 0.417, "sigma_nm": 1.0, "epsilon_kj_mol": 0.0},
    "H2": {"mass_da": 1.007947, "charge_e": 0.417, "sigma_nm": 1.0, "epsilon_kj_mol": 0.0},
}
OH_R0_NM = 0.09572
OH_K_KJ_MOL_NM2 = 462750.4
HOH_ANGLE_RAD = 1.82421813418
HOH_ANGLE_K_KJ_MOL_RAD2 = 836.8


def import_evb_source() -> Path:
    src = Path(os.environ.get("EVBOPENMM_SRC", r"D:\EVBOpenMM\src")).resolve()
    init_file = (src / "evbopenmm" / "__init__.py").resolve()
    if not init_file.is_file():
        raise FileNotFoundError(f"EVBOpenMM source checkout not found: {src}")
    sys.path[:] = [item for item in sys.path if Path(item or ".").resolve() != src]
    sys.path.insert(0, str(src))
    import evbopenmm
    if Path(evbopenmm.__file__).resolve() != init_file:
        raise ImportError(f"Imported EVBOpenMM from {evbopenmm.__file__}; expected {init_file}")
    return src


def one_force(system, force_type):
    matches = [force for force in system.getForces() if isinstance(force, force_type)]
    if len(matches) != 1:
        raise ValueError(f"Expected exactly one {force_type.__name__}, found {len(matches)}")
    return matches[0]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dry-system", type=Path, required=True)
    parser.add_argument("--dry-pdb", type=Path, required=True,
                        help="The audited 8,091-atom R endpoint PDB used to establish dry particle identity/order.")
    parser.add_argument("--solvated-pdb", type=Path, required=True)
    parser.add_argument("--output-system", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()

    evb_src = import_evb_source()
    water_xml = evb_src / "evbopenmm" / "data" / "opls_aam" / "tip3p.xml"
    if not water_xml.is_file():
        raise FileNotFoundError(f"EVBOpenMM TIP3P parameter file missing: {water_xml}")
    pdb = PDBFile(str(args.solvated_pdb))
    dry_pdb = PDBFile(str(args.dry_pdb))
    atoms = list(pdb.topology.atoms())
    if len(atoms) <= DRY_PARTICLES:
        raise ValueError("The supplied structure has no added bulk waters")
    dry_atoms = atoms[:DRY_PARTICLES]
    water_atoms = atoms[DRY_PARTICLES:]
    reference_dry_atoms = list(dry_pdb.topology.atoms())
    if len(dry_atoms) != DRY_PARTICLES or len(reference_dry_atoms) != DRY_PARTICLES:
        raise ValueError("Unexpected P3 dry atom count")
    max_dry_coordinate_delta_nm = 0.0
    for i, (atom, reference_atom) in enumerate(zip(dry_atoms, reference_dry_atoms)):
        atom_ref = (str(atom.residue.chain.id), str(atom.residue.id), atom.residue.name, atom.name.strip(),
                    atom.element.symbol if atom.element else None)
        reference_ref = (str(reference_atom.residue.chain.id), str(reference_atom.residue.id),
                         reference_atom.residue.name, reference_atom.name.strip(),
                         reference_atom.element.symbol if reference_atom.element else None)
        if atom_ref != reference_ref:
            raise ValueError(f"Solvated PDB dry particle {i} differs from reference R endpoint: {atom_ref} != {reference_ref}")
        delta_nm = pdb.positions[i].value_in_unit(unit.nanometer) - dry_pdb.positions[i].value_in_unit(unit.nanometer)
        max_dry_coordinate_delta_nm = max(max_dry_coordinate_delta_nm, math.sqrt(sum(float(x) ** 2 for x in delta_nm)))
    if max_dry_coordinate_delta_nm > 2e-5:
        raise ValueError(f"Dry PDB coordinates changed during shared-solvent preparation: {max_dry_coordinate_delta_nm} nm")
    waters = []
    by_residue = {}
    for atom in water_atoms:
        if atom.residue.name.upper() not in WATER_NAMES:
            raise ValueError(f"Non-water atom after dry P3 particle block: {atom!r}")
        key = (str(atom.residue.chain.id), str(atom.residue.id), atom.residue.name.upper())
        by_residue.setdefault(key, {})[atom.name.strip()] = atom
    for key, residue_atoms in by_residue.items():
        if set(residue_atoms) != {"O", "H1", "H2"}:
            raise ValueError(f"Water {key} does not have exactly O/H1/H2: {sorted(residue_atoms)}")
        waters.append((key, residue_atoms))
    if len(waters) < 100:
        raise ValueError(f"Expected bulk water block; found only {len(waters)} waters")
    if sum(len(x[1]) for x in waters) != len(water_atoms):
        raise ValueError("Water atom grouping is incomplete")

    dry_system = XmlSerializer.deserialize(args.dry_system.read_text(encoding="utf-8"))
    if not isinstance(dry_system, openmm.System):
        raise TypeError("Input XML is not an OpenMM System")
    if dry_system.getNumParticles() != DRY_PARTICLES:
        raise ValueError(f"Expected {DRY_PARTICLES} dry particles; System has {dry_system.getNumParticles()}")
    if len(atoms) != DRY_PARTICLES + 3 * len(waters):
        raise ValueError("PDB particle inventory is inconsistent with the grouped waters")

    nb = one_force(dry_system, openmm.NonbondedForce)
    lj_forces = [f for f in dry_system.getForces() if isinstance(f, openmm.CustomNonbondedForce)]
    lj_forces = [f for f in lj_forces if "sqrt(sigma1*sigma2)" in f.getEnergyFunction().replace(" ", "")]
    if len(lj_forces) != 1:
        raise ValueError("Expected exactly one EVBOpenMM-compatible geometric-LJ CustomNonbondedForce")
    lj = lj_forces[0]
    bond = one_force(dry_system, openmm.HarmonicBondForce)
    angle = one_force(dry_system, openmm.HarmonicAngleForce)
    if not nb.usesPeriodicBoundaryConditions() or not lj.usesPeriodicBoundaryConditions():
        raise ValueError("A periodic solvated System is required")
    if nb.getNumParticles() != DRY_PARTICLES or lj.getNumParticles() != DRY_PARTICLES:
        raise ValueError("Dry nonbonded force particle count does not match dry System")
    box_system = [[float(value) for value in vector.value_in_unit(unit.nanometer)]
                  for vector in dry_system.getDefaultPeriodicBoxVectors()]
    box_pdb = pdb.topology.getPeriodicBoxVectors().value_in_unit(unit.nanometer)
    if any(not math.isfinite(float(box_pdb[i][i])) or float(box_pdb[i][i]) <= 2.0
           for i in range(3)):
        raise ValueError("Solvated PDB box is too small or invalid for a 1 nm nonbonded cutoff")
    if any(abs(float(box_pdb[i][j])) > 1e-8 for i in range(3) for j in range(3) if i != j):
        raise ValueError("Expected an orthorhombic solvated PDB box")
    if nb.getNonbondedMethod() != openmm.NonbondedForce.PME:
        raise ValueError("Solvent extension requires PME electrostatics from the reviewed periodic FFLD System")
    if lj.getNonbondedMethod() != openmm.CustomNonbondedForce.CutoffPeriodic:
        raise ValueError("Solvent extension requires periodic geometric-LJ forces")
    half_minimum_box_nm = 0.5 * min(float(box_pdb[i][i]) for i in range(3))
    cutoff_nb_nm = nb.getCutoffDistance().value_in_unit(unit.nanometer)
    cutoff_lj_nm = lj.getCutoffDistance().value_in_unit(unit.nanometer)
    if not all(math.isfinite(x) and x > 0 for x in (cutoff_nb_nm, cutoff_lj_nm)):
        raise ValueError(f"Periodic cutoffs must be finite and positive: PME={cutoff_nb_nm}, LJ={cutoff_lj_nm} nm")
    if abs(cutoff_nb_nm - cutoff_lj_nm) > 1e-8:
        raise ValueError(f"PME and geometric-LJ cutoffs differ: {cutoff_nb_nm} vs {cutoff_lj_nm} nm")
    if max(cutoff_nb_nm, cutoff_lj_nm) > half_minimum_box_nm:
        raise ValueError(
            f"Periodic cutoff {max(cutoff_nb_nm, cutoff_lj_nm):g} nm exceeds half the shortest shared-solvent box "
            f"({half_minimum_box_nm:g} nm)."
        )
    # Modeller generated a new 9.613 nm solvent box, while the original dry P3
    # PDB/System carries its old 9.8397 nm crystal box. Set the serialized
    # System box to the exact box carried by the shared-solvent coordinates.
    dry_system.setDefaultPeriodicBoxVectors(*pdb.topology.getPeriodicBoxVectors())

    starting_charge = sum(nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
                          for i in range(nb.getNumParticles()))
    water_bonds = 0
    water_angles = 0
    water_exceptions = 0
    new_particle_refs = []
    for _key, residue_atoms in waters:
        indices = {name: residue_atoms[name].index for name in ("O", "H1", "H2")}
        for name in ("O", "H1", "H2"):
            atom = residue_atoms[name]
            param = TIP3P[name]
            if atom.element is None or atom.element.symbol.upper() != ("O" if name == "O" else "H"):
                raise ValueError(f"Unexpected water element for {name} at {atom!r}")
            if abs(atom.element.mass.value_in_unit(unit.dalton) - param["mass_da"]) > 0.01:
                raise ValueError(f"Water atom mass differs from bundled TIP3P for {atom!r}")
            dry_system.addParticle(param["mass_da"] * unit.dalton)
            nb.addParticle(param["charge_e"] * unit.elementary_charge,
                           0.0 * unit.nanometer, 0.0 * unit.kilojoule_per_mole)
            lj.addParticle([param["sigma_nm"], param["epsilon_kj_mol"]])
            new_particle_refs.append((str(atom.residue.chain.id), str(atom.residue.id), name))

        o, h1, h2 = indices["O"], indices["H1"], indices["H2"]
        for hydrogen in (h1, h2):
            bond.addBond(o, hydrogen,
                         OH_R0_NM * unit.nanometer,
                         OH_K_KJ_MOL_NM2 * unit.kilojoule_per_mole / unit.nanometer**2)
            water_bonds += 1
        angle.addAngle(h1, o, h2,
                       HOH_ANGLE_RAD * unit.radian,
                       HOH_ANGLE_K_KJ_MOL_RAD2 * unit.kilojoule_per_mole / unit.radian**2)
        water_angles += 1
        for i, j in ((o, h1), (o, h2), (h1, h2)):
            nb.addException(i, j, 0.0 * unit.elementary_charge**2,
                            0.0 * unit.nanometer, 0.0 * unit.kilojoule_per_mole)
            lj.addExclusion(i, j)
            water_exceptions += 1

    if dry_system.getNumParticles() != len(atoms) or nb.getNumParticles() != len(atoms) or lj.getNumParticles() != len(atoms):
        raise RuntimeError("Extended System/nonbonded force particle count does not match solvated PDB")
    final_charge = sum(nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
                       for i in range(nb.getNumParticles()))
    if abs(starting_charge - final_charge) > 1e-7 or abs(sum(TIP3P[x]["charge_e"] for x in TIP3P)) > 1e-12:
        raise RuntimeError("Water extension changed the dry-system total charge or water is not neutral")
    if water_bonds != 2 * len(waters) or water_angles != len(waters) or water_exceptions != 3 * len(waters):
        raise RuntimeError("Water bonded/exclusion term counts are incomplete")

    args.output_system.parent.mkdir(parents=True, exist_ok=True)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.output_system.write_text(XmlSerializer.serialize(dry_system), encoding="utf-8")
    # Deserialize the file and re-audit its particle/force inventories. This
    # remains structural inspection: no Context is constructed and no energy
    # or force evaluation is performed.
    readback = XmlSerializer.deserialize(args.output_system.read_text(encoding="utf-8"))
    readback_nb = one_force(readback, openmm.NonbondedForce)
    readback_lj = [f for f in readback.getForces() if isinstance(f, openmm.CustomNonbondedForce)
                   and "sqrt(sigma1*sigma2)" in f.getEnergyFunction().replace(" ", "")]
    readback_bond = one_force(readback, openmm.HarmonicBondForce)
    readback_angle = one_force(readback, openmm.HarmonicAngleForce)
    if len(readback_lj) != 1:
        raise ValueError("Serialized System did not preserve the unique geometric-LJ force")
    readback_lj = readback_lj[0]
    if any(force.getNumParticles() != len(atoms) for force in (readback_nb, readback_lj)):
        raise ValueError("Serialized nonbonded force particle counts differ from the PDB")
    if readback.getNumParticles() != len(atoms):
        raise ValueError("Serialized System particle count differs from the PDB")
    for i, atom in enumerate(atoms):
        if atom.element is None:
            raise ValueError(f"PDB atom has no element at particle {i}")
        expected_mass = atom.element.mass.value_in_unit(unit.dalton)
        actual_mass = readback.getParticleMass(i).value_in_unit(unit.dalton)
        if abs(expected_mass - actual_mass) > 0.01:
            raise ValueError(f"Serialized particle mass/order mismatch at index {i}")
    for _key, residue_atoms in waters:
        for name, atom in residue_atoms.items():
            i = atom.index
            q, sigma_nb, epsilon_nb = readback_nb.getParticleParameters(i)
            sigma_lj, epsilon_lj = readback_lj.getParticleParameters(i)
            param = TIP3P[name]
            if abs(q.value_in_unit(unit.elementary_charge) - param["charge_e"]) > 1e-8:
                raise ValueError(f"Serialized TIP3P charge mismatch at particle {i}")
            if abs(sigma_nb.value_in_unit(unit.nanometer)) > 1e-12 or abs(epsilon_nb.value_in_unit(unit.kilojoule_per_mole)) > 1e-12:
                raise ValueError(f"Expected LJ to be carried only in the geometric-LJ force at particle {i}")
            if abs(float(sigma_lj) - param["sigma_nm"]) > 1e-8 or abs(float(epsilon_lj) - param["epsilon_kj_mol"]) > 1e-8:
                raise ValueError(f"Serialized TIP3P LJ mismatch at particle {i}")
    if readback_bond.getNumBonds() != bond.getNumBonds() or readback_angle.getNumAngles() != angle.getNumAngles():
        raise ValueError("Serialized water bond/angle counts changed")
    readback_exception_pairs = set()
    for k in range(readback_nb.getNumExceptions()):
        i, j, *_ = readback_nb.getExceptionParameters(k)
        readback_exception_pairs.add(tuple(sorted((int(i), int(j)))))
    readback_lj_exclusions = set()
    for k in range(readback_lj.getNumExclusions()):
        i, j = readback_lj.getExclusionParticles(k)
        readback_lj_exclusions.add(tuple(sorted((int(i), int(j)))))
    expected_water_pairs = set()
    for _key, residue_atoms in waters:
        o, h1, h2 = (residue_atoms[name].index for name in ("O", "H1", "H2"))
        expected_water_pairs.update(tuple(sorted(pair)) for pair in ((o, h1), (o, h2), (h1, h2)))
    if not expected_water_pairs.issubset(readback_exception_pairs) or not expected_water_pairs.issubset(readback_lj_exclusions):
        raise ValueError("Serialized System is missing one or more intrawater exclusions")
    readback_box = [[float(x) for x in vec.value_in_unit(unit.nanometer)]
                    for vec in readback.getDefaultPeriodicBoxVectors()]
    if max(abs(readback_box[i][j] - float(box_pdb[i][j])) for i in range(3) for j in range(3)) > 1e-8:
        raise ValueError("Serialized System box differs from the solvated PDB")

    # Exercise the exact EVBOpenMM OPLS conversion on a clone, without making a
    # Context. This verifies that added TIP3P particles/exceptions survive the
    # same CustomNonbondedForce -> NonbondedForce conversion used downstream.
    from evbopenmm.forces import flatten_opls_lj_to_nonbonded
    flattened = XmlSerializer.deserialize(XmlSerializer.serialize(readback))
    flatten_opls_lj_to_nonbonded(flattened)
    flattened_nb = one_force(flattened, openmm.NonbondedForce)
    for i in range(len(atoms)):
        q_flat, sigma_flat, eps_flat = flattened_nb.getParticleParameters(i)
        q_input, _, _ = readback_nb.getParticleParameters(i)
        sigma_lj, eps_lj = readback_lj.getParticleParameters(i)
        if max(abs(q_flat.value_in_unit(unit.elementary_charge) - q_input.value_in_unit(unit.elementary_charge)),
               abs(sigma_flat.value_in_unit(unit.nanometer) - float(sigma_lj)),
               abs(eps_flat.value_in_unit(unit.kilojoule_per_mole) - float(eps_lj))) > 1e-8:
            raise ValueError(f"EVBOpenMM LJ flattening changed particle parameters at {i}")
    flattened_exceptions = {}
    for k in range(flattened_nb.getNumExceptions()):
        i, j, q, sigma, epsilon = flattened_nb.getExceptionParameters(k)
        flattened_exceptions[tuple(sorted((int(i), int(j))))] = (
            q.value_in_unit(unit.elementary_charge**2),
            sigma.value_in_unit(unit.nanometer),
            epsilon.value_in_unit(unit.kilojoule_per_mole),
        )
    original_exceptions = {}
    for k in range(readback_nb.getNumExceptions()):
        i, j, q, sigma, epsilon = readback_nb.getExceptionParameters(k)
        original_exceptions[tuple(sorted((int(i), int(j))))] = (
            q.value_in_unit(unit.elementary_charge**2),
            sigma.value_in_unit(unit.nanometer),
            epsilon.value_in_unit(unit.kilojoule_per_mole),
        )
    if flattened_exceptions.keys() != original_exceptions.keys():
        raise ValueError("EVBOpenMM LJ flattening changed the exception pair inventory")
    if any(max(abs(x-y) for x, y in zip(flattened_exceptions[pair], original_exceptions[pair])) > 1e-10
           for pair in original_exceptions):
        raise ValueError("EVBOpenMM LJ flattening changed nonbonded exception values")
    report = {
        "schema": "p3_dry_system_shared_tip3p_extension_v1",
        "status": "STATIC_AUDIT_CANDIDATE_NOT_PRODUCTION_NOT_FOR_EVBSAMPLING",
        "source_checkout": str(evb_src),
        "tip3p_source": str(water_xml),
        "dry_system": str(args.dry_system),
        "solvated_pdb": str(args.solvated_pdb),
        "dry_reference_pdb": str(args.dry_pdb),
        "output_system": str(args.output_system),
        "particles": {"dry": DRY_PARTICLES, "waters": len(waters), "water_atoms": len(water_atoms), "total": dry_system.getNumParticles()},
        "readback_audit": {"particle_count_matches": True, "particle_masses_and_order_match_PDB_elements": True, "dry_atom_references_match_R_endpoint": True, "max_dry_coordinate_delta_nm": max_dry_coordinate_delta_nm, "water_charges_and_geometric_LJ_match_bundled_TIP3P": True, "system_bond_angle_term_counts": {"bonds": readback_bond.getNumBonds(), "angles": readback_angle.getNumAngles()}, "intrawater_exclusions_present": True, "periodic_box_matches_PDB": True, "EVBOpenMM_geometric_LJ_flattening_preserves_all_particles_and_exceptions": True},
        "water_model": {"name": "EVBOpenMM bundled OPLS-AA/M TIP3P", "bond_terms": water_bonds, "angle_terms": water_angles, "intrawater_exceptions": water_exceptions, "water_net_charge_e": 0.0},
        "charges": {"dry_charge_e": starting_charge, "extended_charge_e": final_charge, "ions_added": 0},
        "periodic_box_change": {"dry_system_nm": box_system, "solvated_coordinate_nm": [[float(v) for v in row] for row in box_pdb]},
        "box_vectors_nm": [[float(v) for v in row] for row in box_pdb],
        "electrostatics_method": "PME",
        "lj_method": "CutoffPeriodic",
        "nonbonded_cutoff_nm": {"electrostatics": cutoff_nb_nm, "geometric_lj": cutoff_lj_nm},
        "force_classes": [type(f).__name__ for f in dry_system.getForces()],
        "limitations": [
            "The input dry P3 R System is an audit-only mixed-source candidate, not a production diabat.",
            "No ions were added; reconcile formal charge and ion placement before production use.",
            "The shared-solvent coordinate map must be used to extend and audit the P endpoint identically after its validated dry System exists.",
            "Water/solute LJ uses the input geometric-LJ force convention and bundled OPLS-AA/M TIP3P values; compatibility with the FFLD source still requires independent force-field review.",
            "No Context, energy, minimization, MD, FEP, or EVB sampling was performed.",
        ],
    }
    args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": report["status"], "particles": report["particles"],
                      "charge_e": report["charges"], "system": str(args.output_system),
                      "report": str(args.report)}, indent=2))


if __name__ == "__main__":
    main()
