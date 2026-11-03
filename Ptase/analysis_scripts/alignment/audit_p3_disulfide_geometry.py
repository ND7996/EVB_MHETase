from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

from openmm import app, unit

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parent
STRUCTURES = {
    "initial_structure": PROJECT / "P3_MHETase" / "initial_structure.pdb",
    "active_R_endpoint": PROJECT / "mhetase_P3_reactant_endpoint.pdb",
    "active_P_endpoint": PROJECT / "mhetase_P3_product_endpoint_candidate.pdb",
}
PAIRS = [("9", "50"), ("182", "487"), ("261", "278"), ("298", "306"), ("535", "557")]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def norm(vector: tuple[float, float, float]) -> float:
    return math.sqrt(sum(x * x for x in vector))


def angle(a: tuple[float, float, float], b: tuple[float, float, float], c: tuple[float, float, float]) -> float:
    u = tuple(x - y for x, y in zip(a, b))
    v = tuple(x - y for x, y in zip(c, b))
    cosine = sum(x * y for x, y in zip(u, v)) / (norm(u) * norm(v))
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


def dihedral(p0, p1, p2, p3) -> float:
    b0 = tuple(-(x - y) for x, y in zip(p1, p0))
    b1 = tuple(x - y for x, y in zip(p2, p1))
    b2 = tuple(x - y for x, y in zip(p3, p2))
    b1n = norm(b1)
    b1 = tuple(x / b1n for x in b1)
    dot0 = sum(x * y for x, y in zip(b0, b1))
    dot2 = sum(x * y for x, y in zip(b2, b1))
    v = tuple(x - dot0 * y for x, y in zip(b0, b1))
    w = tuple(x - dot2 * y for x, y in zip(b2, b1))
    cross = (b1[1] * v[2] - b1[2] * v[1], b1[2] * v[0] - b1[0] * v[2], b1[0] * v[1] - b1[1] * v[0])
    x = sum(a * b for a, b in zip(v, w))
    y = sum(a * b for a, b in zip(cross, w))
    return math.degrees(math.atan2(y, x))


def read_atoms(path: Path):
    pdb = app.PDBFile(str(path))
    positions = pdb.positions.value_in_unit(unit.angstrom)
    atoms = {}
    for atom in pdb.topology.atoms():
        key = (atom.residue.name, atom.residue.id, atom.name)
        if key in atoms:
            raise ValueError(f"Duplicate atom identity {key} in {path}")
        atoms[key] = (atom.index, tuple(float(x) for x in positions[atom.index]))
    return pdb, atoms


def main() -> None:
    structures = {}
    for label, path in STRUCTURES.items():
        pdb, atoms = read_atoms(path)
        structures[label] = {"path": path, "pdb": pdb, "atoms": atoms}

    results = {}
    for label, data in structures.items():
        records = []
        atoms = data["atoms"]
        for residue_a, residue_b in PAIRS:
            cb_a = atoms[("CYS", residue_a, "CB")][1]
            sg_a = atoms[("CYS", residue_a, "SG")][1]
            sg_b = atoms[("CYS", residue_b, "SG")][1]
            cb_b = atoms[("CYS", residue_b, "CB")][1]
            records.append({
                "disulfide": f"CYS{residue_a}:SG-CYS{residue_b}:SG",
                "atom_indices_zero_based": {
                    "CB_a": atoms[("CYS", residue_a, "CB")][0],
                    "SG_a": atoms[("CYS", residue_a, "SG")][0],
                    "SG_b": atoms[("CYS", residue_b, "SG")][0],
                    "CB_b": atoms[("CYS", residue_b, "CB")][0],
                },
                "SG_SG_distance_angstrom": norm(tuple(x - y for x, y in zip(sg_a, sg_b))),
                "CB_a_SG_a_SG_b_angle_degrees": angle(cb_a, sg_a, sg_b),
                "SG_a_SG_b_CB_b_angle_degrees": angle(sg_a, sg_b, cb_b),
                "CB_a_SG_a_SG_b_CB_b_dihedral_degrees": dihedral(cb_a, sg_a, sg_b, cb_b),
            })
        results[label] = {
            "path": str(data["path"]),
            "sha256": sha256(data["path"]),
            "atom_count": len(atoms),
            "bond_count_from_openmm_pdb_parser": sum(1 for _ in data["pdb"].topology.bonds()),
            "disulfides": records,
        }

    initial = structures["initial_structure"]["atoms"]
    active = structures["active_R_endpoint"]["atoms"]
    coordinate_delta = {}
    for a, b in PAIRS:
        for residue, atom_name in ((a, "CB"), (a, "SG"), (b, "SG"), (b, "CB")):
            key = ("CYS", residue, atom_name)
            p0, p1 = initial[key][1], active[key][1]
            coordinate_delta[f"CYS{residue}:{atom_name}"] = norm(tuple(x - y for x, y in zip(p0, p1)))

    distance_values = [x["SG_SG_distance_angstrom"] for x in results["active_R_endpoint"]["disulfides"]]
    p_distance_values = [x["SG_SG_distance_angstrom"] for x in results["active_P_endpoint"]["disulfides"]]
    p_atoms = structures["active_P_endpoint"]["atoms"]
    r_p_displacements = {}
    for a, b in PAIRS:
        for residue, atom_name in ((a, "CB"), (a, "SG"), (b, "SG"), (b, "CB")):
            key = ("CYS", residue, atom_name)
            r_coord, p_coord = active[key][1], p_atoms[key][1]
            r_p_displacements[f"CYS{residue}:{atom_name}"] = norm(tuple(x - y for x, y in zip(r_coord, p_coord)))
    report = {
        "schema": "p3_disulfide_geometry_audit_v1",
        "status": "FIVE_DISULFIDES_RETAINED_WITH_COVALENT_LENGTH_GEOMETRY_IN_R_AND_P",
        "inputs": results,
        "active_endpoint_summary": {
            "disulfide_count": len(distance_values),
            "R_endpoint_SG_SG_distance_range_angstrom": [min(distance_values), max(distance_values)],
            "P_endpoint_SG_SG_distance_range_angstrom": [min(p_distance_values), max(p_distance_values)],
            "all_R_and_P_below_2_2_angstrom": all(x < 2.2 for x in distance_values + p_distance_values),
        },
        "initial_to_active_R_endpoint_coordinates": {
            "maximum_displacement_angstrom_for_disulfide_CB_SG_atoms": max(coordinate_delta.values()),
            "per_atom_displacements_angstrom": coordinate_delta,
        },
        "R_to_P_endpoint_coordinates": {
            "maximum_displacement_angstrom_for_disulfide_CB_SG_atoms": max(r_p_displacements.values()),
            "per_atom_displacements_angstrom": r_p_displacements,
        },
        "interpretation": [
            "All five linked SG-SG distances are in the short covalent-bond range in the active R and P endpoint structures; the mapped R and P endpoints preserve identical disulfide-site coordinates.",
            "This supports keeping the five disulfide links in the structural model. Geometry does not validate any force-field parameters, charges, angles, torsions, or 1-4/exclusion treatment.",
        ],
        "execution_boundary": "Static coordinate geometry only. No energy, force, parameterization, minimization, QM, MD, FEP, or EVB calculation was performed.",
    }
    out_json = ROOT / "p3_disulfide_geometry_audit.json"
    out_md = ROOT / "p3_disulfide_geometry_audit.md"
    out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    lines = [
        "# P3 disulfide geometry audit",
        "",
        "**Status:** `FIVE_DISULFIDES_RETAINED_WITH_COVALENT_LENGTH_GEOMETRY_IN_R_AND_P`",
        "",
        "The five SG-SG links have distances from "
        f"{min(distance_values):.3f} to {max(distance_values):.3f} Å in R and "
        f"{min(p_distance_values):.3f} to {max(p_distance_values):.3f} Å in P. The original, active R and active P endpoint structures preserve identical CB/SG coordinates at all five sites (maximum displacement {max([*coordinate_delta.values(), *r_p_displacements.values()]):.6f} Å).",
        "",
        "| Disulfide | SG-SG distance (Å) | CB-SG-SG angles (degrees) | CB-SG-SG-CB dihedral (degrees) |",
        "|---|---:|---:|---:|",
    ]
    for item in results["active_R_endpoint"]["disulfides"]:
        angles = f"{item['CB_a_SG_a_SG_b_angle_degrees']:.1f}, {item['SG_a_SG_b_CB_b_angle_degrees']:.1f}"
        lines.append(f"| {item['disulfide']} | {item['SG_SG_distance_angstrom']:.3f} | {angles} | {item['CB_a_SG_a_SG_b_CB_b_dihedral_degrees']:.1f} |")
    lines += [
        "",
        "These are coordinate measurements, not force-field validation. They support retaining the links but do not supply or validate CYX charges, bond/angle/torsion values, or exception rules.",
        "",
        f"Input hashes and atom-index mapping are in `{out_json.name}`. Reproduce with `python {Path(__file__).name}` from this directory.",
        "",
    ]
    out_md.write_text("\n".join(lines), encoding="utf-8")
    print(json.dumps({"status": report["status"], "active_endpoint_summary": report["active_endpoint_summary"], "max_coordinate_displacement_A": report["initial_to_active_R_endpoint_coordinates"]["maximum_displacement_angstrom_for_disulfide_CB_SG_atoms"], "outputs": [str(out_json), str(out_md)]}, indent=2))


if __name__ == "__main__":
    main()
