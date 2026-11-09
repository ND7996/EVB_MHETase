"""Static audit for the supplied Amber-lane MHETase endpoints.

This deserializes OpenMM System XML and reads coordinates/parameter arrays. It
does not create a Context, evaluate energies or forces, minimize, or simulate.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import openmm
from openmm import unit
from openmm.app import PDBFile


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def read_system(path: Path) -> tuple[openmm.System, bytes]:
    raw = path.read_bytes()
    xml = gzip.decompress(raw) if path.suffix == ".gz" else raw
    system = openmm.XmlSerializer.deserialize(xml.decode("utf-8"))
    if not isinstance(system, openmm.System):
        raise TypeError(f"Not an OpenMM System: {path}")
    return system, xml


def atom_indices(pdb: PDBFile, state: str) -> dict[tuple[str, str, int, str], int]:
    out = {}
    for atom in pdb.topology.atoms():
        key = (state, str(atom.residue.chain.id), int(atom.residue.id), str(atom.name).strip())
        if key in out:
            raise ValueError(f"Duplicate atom reference: {key}")
        out[key] = atom.index
    return out


def inspect_state(lane: Path, coordinates: Path, state: str) -> dict:
    system_path = lane / "systems" / f"mhetase_AMBER_{state}_system.xml.gz"
    pdb_path = coordinates / f"mhetase_P3_{state}_solvated_coordinates_candidate.pdb"
    system, xml = read_system(system_path)
    pdb = PDBFile(str(pdb_path))
    atoms = list(pdb.topology.atoms())
    if len(atoms) != system.getNumParticles():
        raise ValueError(f"{state}: PDB atom count {len(atoms)} != System particles {system.getNumParticles()}")
    nb_forces = [f for f in system.getForces() if isinstance(f, openmm.NonbondedForce)]
    if len(nb_forces) != 1:
        raise ValueError(f"{state}: expected one NonbondedForce, found {len(nb_forces)}")
    nb = nb_forces[0]
    if nb.getNumParticles() != system.getNumParticles():
        raise ValueError(f"{state}: nonbonded particle count does not match System")
    masses = np.asarray([
        system.getParticleMass(i).value_in_unit(unit.dalton)
        for i in range(system.getNumParticles())
    ])
    charges = np.asarray([
        nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
        for i in range(nb.getNumParticles())
    ])
    sigma = np.asarray([
        nb.getParticleParameters(i)[1].value_in_unit(unit.nanometer)
        for i in range(nb.getNumParticles())
    ])
    epsilon = np.asarray([
        nb.getParticleParameters(i)[2].value_in_unit(unit.kilojoule_per_mole)
        for i in range(nb.getNumParticles())
    ])
    mass_sidecar = np.load(lane / "systems" / f"masses_{state}.npy")
    charge_sidecar = np.load(lane / "systems" / f"charges_{state}.npy")
    box = system.getDefaultPeriodicBoxVectors()
    box_nm = [[float(x) for x in v.value_in_unit(unit.nanometer)] for v in box]
    result = {
        "system_xml_gz": system_path.name,
        "system_xml_sha256_uncompressed": sha256_bytes(xml),
        "system_xml_gz_sha256": sha256_bytes(system_path.read_bytes()),
        "coordinate_pdb": pdb_path.name,
        "coordinate_pdb_sha256": sha256_bytes(pdb_path.read_bytes()),
        "particles": system.getNumParticles(),
        "pdb_atom_count": len(atoms),
        "particle_count_match": True,
        "total_charge_e": float(charges.sum()),
        "mass_sidecar_matches_xml_max_abs_da": float(np.max(np.abs(mass_sidecar.reshape(-1) - masses))),
        "charge_sidecar_matches_xml_max_abs_e": float(np.max(np.abs(charge_sidecar.reshape(-1) - charges))),
        "nonbonded_method": nb.getNonbondedMethod(),
        "cutoff_nm": float(nb.getCutoffDistance().value_in_unit(unit.nanometer)),
        "constraints": system.getNumConstraints(),
        "force_classes": [type(f).__name__ for f in system.getForces()],
        "periodic_box_nm": box_nm,
        "topology_bonds": sum(1 for _ in pdb.topology.bonds()),
        "mapped_arrays": {"masses": masses, "charges": charges, "sigma_nm": sigma, "epsilon_kj_mol": epsilon},
        "atom_indices": atom_indices(pdb, state),
        "nonbonded_force": nb,
        "system": system,
    }
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, required=True,
                        help="WT_OpenMM_Start directory with inputs/coordinates and amber_lane/")
    parser.add_argument("--lane-dir", type=Path, default=None,
                        help="Optional explicit lane path; defaults to PROJECT_ROOT/amber_lane")
    parser.add_argument("--coordinate-dir", type=Path, default=None,
                        help="Optional explicit coordinate directory; defaults to PROJECT_ROOT/inputs/coordinates")
    parser.add_argument("--output", type=Path, default=None)
    args = parser.parse_args()
    project = args.project_root.resolve()
    lane = args.lane_dir.resolve() if args.lane_dir else project / "amber_lane"
    coordinates = args.coordinate_dir.resolve() if args.coordinate_dir else project / "inputs" / "coordinates"
    states = {name: inspect_state(lane, coordinates, name) for name in ("R", "P")}
    with gzip.open(coordinates / "mhetase_P3_R_to_P_solvated_coordinate_map.json.gz", "rt", encoding="utf-8") as handle:
        pairs = json.load(handle).get("pairs", [])
    mapping = [
        ((str(a[0]), str(a[1]), int(a[2]), str(a[3])),
         (str(b[0]), str(b[1]), int(b[2]), str(b[3])))
        for a, b in pairs
    ]
    r_indices, p_indices = states["R"]["atom_indices"], states["P"]["atom_indices"]
    r_refs = {r for r, _ in mapping}
    p_refs = {p for _, p in mapping}
    map_ok = (
        len(mapping) == states["R"]["system"].getNumParticles()
        and len(r_refs) == len(mapping) and len(p_refs) == len(mapping)
        and r_refs == set(r_indices) and p_refs == set(p_indices)
    )
    if not map_ok:
        raise ValueError("R-to-P coordinate map is not a full bijection over the PDB atoms")
    differences = []
    for r_ref, p_ref in mapping:
        ri, pi = r_indices[r_ref], p_indices[p_ref]
        dr = {
            "R": list(r_ref), "P": list(p_ref),
            "delta_charge_e": float(states["P"]["mapped_arrays"]["charges"][pi] - states["R"]["mapped_arrays"]["charges"][ri]),
            "delta_mass_da": float(states["P"]["mapped_arrays"]["masses"][pi] - states["R"]["mapped_arrays"]["masses"][ri]),
            "delta_sigma_nm": float(states["P"]["mapped_arrays"]["sigma_nm"][pi] - states["R"]["mapped_arrays"]["sigma_nm"][ri]),
            "delta_epsilon_kj_mol": float(states["P"]["mapped_arrays"]["epsilon_kj_mol"][pi] - states["R"]["mapped_arrays"]["epsilon_kj_mol"][ri]),
        }
        if (abs(dr["delta_charge_e"]) > 1e-9 or abs(dr["delta_mass_da"]) > 1e-9
                or abs(dr["delta_sigma_nm"]) > 1e-10 or abs(dr["delta_epsilon_kj_mol"]) > 1e-10):
            differences.append(dr)
    record = json.loads((lane / "p3_evb_parameter_record_AMBER_candidate.json").read_text(encoding="utf-8"))
    by_element = record["soft_pair_parameters"]["by_element"]
    softpair_complete = all(
        by_element.get(el, {}).get(field) is not None
        for el in ("C", "O", "H") for field in ("C", "a")
    )
    cutoffs = record.get("nonbonded_cutoffs_nm", {})
    cutoffs_complete = all(cutoffs.get(x) is not None for x in ("mm", "qm"))
    calibration = record.get("hamiltonian_calibration", {})
    report = {
        "schema": "mhetase_amber_lane_static_audit_v1",
        "status": "STATIC_SYSTEM_AND_MAPPING_AUDIT_ONLY_NO_CONTEXT_OR_SIMULATION",
        "openmm_version": openmm.__version__,
        "states": {s: {k: v for k, v in states[s].items() if k not in ("mapped_arrays", "atom_indices", "nonbonded_force", "system")} for s in ("R", "P")},
        "map": {"complete_bijective": True, "mapped_pairs": len(mapping),
                "R_P_particle_index_order_identical": all(r_indices[r] == p_indices[p] for r, p in mapping)},
        "mapped_parameter_differences": {
            "atoms_with_charge_changes": sum(abs(x["delta_charge_e"]) > 1e-9 for x in differences),
            "atoms_with_mass_changes": sum(abs(x["delta_mass_da"]) > 1e-9 for x in differences),
            "atoms_with_LJ_changes": sum(abs(x["delta_sigma_nm"]) > 1e-10 or abs(x["delta_epsilon_kj_mol"]) > 1e-10 for x in differences),
            "details": differences,
        },
        "same_net_charge_e": abs(states["R"]["total_charge_e"] - states["P"]["total_charge_e"]) < 1e-8,
        "force_field_record": {
            "status": record.get("status"),
            "reactive_morse_count": len(record.get("reactive_morse_parameters", [])),
            "reactive_morse_status": "gas-phase first-pass candidates; not validated reaction-path fits",
            "soft_pair_complete": softpair_complete,
            "nonbonded_cutoffs_complete": cutoffs_complete,
            "state_offset_fitted": calibration.get("state_offset_kcal_mol") is not None,
            "H12_fitted": calibration.get("coupling_kcal_mol") is not None,
        },
        "limitations": [
            "System XML serialization, atom counts, mapped mass/charge/LJ consistency, and periodic settings are static checks only.",
            "No OpenMM Context, energy/force evaluation, minimization, MD, FEP, or EVB sampling was performed by this audit.",
            "The supplied starting-geometry force checks are reported separately in README; their large values block production dynamics pending minimization and inspection.",
            "The endpoint Systems have net charge -10 e and the coordinate files contain no explicit neutralizing counterions.",
            "The project EVB adapter still requires an Amber14/Lorentz-Berthelot branch; EVB reactive soft-pair parameters and cutoffs are not filled.",
        ],
    }
    output = args.output.resolve() if args.output else lane / "static_audit.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
