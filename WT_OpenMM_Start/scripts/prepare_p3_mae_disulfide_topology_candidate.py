from __future__ import annotations

import hashlib
import json
import re
import shlex
from collections import defaultdict
from pathlib import Path

import openmm.app as app

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT
SOURCE = PROJECT / "P3_MHETase" / "initial.mae"
ENDPOINT = PROJECT / "P3_outputs" / "solvation_candidate" / "mhetase_P3_R_solvated_coordinates_candidate.pdb"
OUTPUT = ROOT / "initial_mae_p3_disulfide_topology_candidate.mae"
REPORT = ROOT / "initial_mae_p3_disulfide_topology_candidate_audit.json"

DISULFIDE_RESIDUES = [(9, 50), (182, 487), (261, 278), (298, 306), (535, 557)]
EXPECTED_DUPLICATES = {
    ("CYX", "182", "C", "SMT", "183", "N"),
    ("SMT", "183", "C", "GLU", "184", "N"),
}


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def parse_mae_table(lines: list[str], name: str) -> tuple[int, int, list[list[str]]]:
    start = next(i for i, line in enumerate(lines) if re.match(rf"^\s*{name}\[\d+\]\s*\{{", line))
    data_start = next(i for i in range(start + 1, len(lines)) if re.match(r"^\s*:::\s*$", lines[i])) + 1
    end = next(i for i in range(data_start, len(lines)) if re.match(r"^\s*}\s*$", lines[i]))
    rows = [shlex.split(line) for line in lines[data_start:end] if re.match(r"^\s*\d+\s+", line)]
    return start, end, rows


def atom_edge_key(i: int, j: int) -> tuple[int, int]:
    return (min(i, j), max(i, j))


def main() -> None:
    source_bytes = SOURCE.read_bytes()
    source_text = source_bytes.decode("utf-8")
    lines = source_text.splitlines()
    atom_start, atom_end, atom_rows = parse_mae_table(lines, "m_atom")
    bond_start, bond_end, bond_rows = parse_mae_table(lines, "m_bond")
    if len(atom_rows) != 8091:
        raise ValueError(f"Expected 8,091 source atoms, found {len(atom_rows)}")

    # MAE m_atom columns: index 0=atom index, 5= residue number, 8=residue name,
    # 9=atom name, 10=atomic number, 16=PDB serial.
    sg_by_residue: dict[int, list[int]] = defaultdict(list)
    for row in atom_rows:
        if row[8].strip() == "CYX" and row[9].strip() == "SG":
            sg_by_residue[int(row[5])].append(int(row[0]))
    disulfide_pairs: list[tuple[int, int]] = []
    for r1, r2 in DISULFIDE_RESIDUES:
        if len(sg_by_residue[r1]) != 1 or len(sg_by_residue[r2]) != 1:
            raise ValueError(f"Expected one CYX SG atom in each residue {r1}, {r2}")
        disulfide_pairs.append(tuple(sorted((sg_by_residue[r1][0], sg_by_residue[r2][0]))))

    edge_records: dict[tuple[int, int], list[list[str]]] = defaultdict(list)
    for row in bond_rows:
        edge_records[atom_edge_key(int(row[1]), int(row[2]))].append(row)
    duplicate_edges = []
    for (i, j), rows in edge_records.items():
        if len(rows) > 1:
            a, b = atom_rows[i - 1], atom_rows[j - 1]
            duplicate_edges.append((
                a[8].strip(), a[5], a[9].strip(), b[8].strip(), b[5], b[9].strip()
            ))
            if len(rows) != 2:
                raise ValueError(f"Unexpected multiplicity for edge {i}-{j}: {len(rows)}")
            # The paired rows must encode the same single bond in opposite directions,
            # with the representation flags following their respective atoms.
            r1, r2 = rows
            if not (r1[1] == r2[2] and r1[2] == r2[1] and r1[3] == r2[3]
                    and r1[4] == r2[5] and r1[5] == r2[4]):
                raise ValueError(f"Duplicate edge {i}-{j} is not a mirrored record pair")
    if set(duplicate_edges) != EXPECTED_DUPLICATES:
        raise ValueError(f"Unexpected duplicate MAE edges: {duplicate_edges}")
    if len(bond_rows) != 8201 or len(edge_records) != 8199:
        raise ValueError("Unexpected source bond-record or unique-edge count")

    existing_edges = set(edge_records)
    if any(pair in existing_edges for pair in disulfide_pairs):
        raise ValueError("At least one planned disulfide is already present in source MAE")

    # Keep the first record for each confirmed duplicate; retain all other source
    # rows verbatim except for renumbering the record index after topology changes.
    retained = []
    seen: set[tuple[int, int]] = set()
    for row in bond_rows:
        edge = atom_edge_key(int(row[1]), int(row[2]))
        if edge in seen:
            continue
        seen.add(edge)
        retained.append(row)
    if len(retained) != 8199:
        raise ValueError(f"Expected 8,199 unique retained bonds, got {len(retained)}")

    new_bond_rows = []
    for new_id, row in enumerate(retained, start=1):
        new_bond_rows.append("  " + " ".join([str(new_id), *row[1:]]))
    for new_id, (i, j) in enumerate(disulfide_pairs, start=len(new_bond_rows) + 1):
        new_bond_rows.append(f"  {new_id} {i} {j} 1 1 1")
    if len(new_bond_rows) != 8204:
        raise ValueError("Candidate must contain 8,204 unique bond records")

    # Preserve all original content outside the m_bond table. Only the table
    # header and records are changed; coordinates, atom rows and properties remain.
    header = lines[bond_start]
    lines[bond_start] = re.sub(r"m_bond\[\d+\]", f"m_bond[{len(new_bond_rows)}]", header)
    lines[bond_end:bond_end] = new_bond_rows
    output_bytes = ("\n".join(lines) + "\n").encode("utf-8")

    # Independently compare the candidate edge set with the active R endpoint
    # PDB graph using the project's OpenMM parser.
    candidate_lines = output_bytes.decode("utf-8").splitlines()
    _, _, candidate_bonds = parse_mae_table(candidate_lines, "m_bond")
    candidate_edges = {atom_edge_key(int(row[1]), int(row[2])) for row in candidate_bonds}
    pdb = app.PDBFile(str(ENDPOINT))
    endpoint_atoms = list(pdb.topology.atoms())
    endpoint_edges = {
        atom_edge_key(b.atom1.index + 1, b.atom2.index + 1)
        for b in pdb.topology.bonds()
    }
    if len(endpoint_atoms) != len(atom_rows) or candidate_edges != endpoint_edges:
        raise ValueError("Candidate graph does not exactly match active R endpoint PDB graph")
    _, _, candidate_atoms = parse_mae_table(candidate_lines, "m_atom")
    if candidate_atoms != atom_rows:
        raise ValueError("Candidate altered atom identities or coordinates")

    report = {
        "status": "PASS_CONNECTIVITY_CANDIDATE_ONLY__PARAMETERS_UNRESOLVED",
        "source": str(SOURCE),
        "candidate": str(OUTPUT),
        "source_sha256": sha256(source_bytes),
        "candidate_sha256": sha256(output_bytes),
        "source_atom_count": len(atom_rows),
        "source_mae_bond_record_count": len(bond_rows),
        "source_unique_edge_count": len(edge_records),
        "removed_duplicate_records": [list(x) for x in sorted(duplicate_edges)],
        "added_disulfides": [
            {"residue_pair": [r1, r2], "sg_atom_indices_1based": list(pair)}
            for (r1, r2), pair in zip(DISULFIDE_RESIDUES, disulfide_pairs)
        ],
        "candidate_unique_edge_count": len(candidate_edges),
        "candidate_edges_equal_active_R_endpoint_pdb": candidate_edges == endpoint_edges,
        "candidate_atom_rows_identical_to_source": candidate_atoms == atom_rows,
        "force_field_terms_or_charges_assigned": False,
        "production_parameterization_approved": False,
        "limits": [
            "Connectivity-only candidate; it does not assign disulfide atom types or charges.",
            "No bond, angle, torsion, exclusion, or 1-4 parameters were generated or approved.",
            "Do not run through a parameter generator until the duplicate-record treatment and linked-CYS force-field route are reviewed.",
            "No OpenMM Context, energy, minimization, MD, FEP, QM, RESP, or EVB calculation was performed.",
        ],
    }
    OUTPUT.write_bytes(output_bytes)
    REPORT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": report["status"],
        "candidate": str(OUTPUT),
        "bond_count": len(candidate_edges),
        "graph_matches_active_R": report["candidate_edges_equal_active_R_endpoint_pdb"],
        "candidate_sha256": report["candidate_sha256"],
    }, indent=2))


if __name__ == "__main__":
    main()

