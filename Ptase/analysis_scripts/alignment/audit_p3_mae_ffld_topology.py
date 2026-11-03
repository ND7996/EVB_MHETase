from __future__ import annotations

import hashlib
import json
import re
import shlex
import sys
from collections import defaultdict
from pathlib import Path

import openmm.app as app

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parent
MAE = PROJECT / "P3_MHETase" / "initial.mae"
INITIAL_PDB = PROJECT / "P3_MHETase" / "initial_structure.pdb"
R_ENDPOINT_PDB = PROJECT / "mhetase_P3_reactant_endpoint.pdb"
FFLD = PROJECT / "P3_MHETase" / "SMT_param.log"
SOURCE_ALIGNMENT = ROOT / "p3_source_endpoint_alignment_audit.json"
sys.path.insert(0, r"D:\EVBOpenMM\src")
from evbopenmm.parameterizer.opls import parse_ffld  # noqa: E402


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mae_table(path: Path, table_name: str) -> list[list[str]]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    start = next(
        i for i, line in enumerate(lines)
        if re.match(rf"^\s*{re.escape(table_name)}\[\d+\]\s*\{{", line)
    )
    data_start = next(i for i in range(start + 1, len(lines)) if re.match(r"^\s*:::\s*$", lines[i])) + 1
    rows: list[list[str]] = []
    for line in lines[data_start:]:
        if re.match(r"^\s*}\s*$", line):
            break
        if re.match(r"^\s*\d+\s+", line):
            rows.append(shlex.split(line))
    return rows


def pdb_graph(path: Path) -> tuple[app.PDBFile, set[tuple[int, int]]]:
    pdb = app.PDBFile(str(path))
    edges = {
        (bond.atom1.index, bond.atom2.index)
        if bond.atom1.index < bond.atom2.index
        else (bond.atom2.index, bond.atom1.index)
        for bond in pdb.topology.bonds()
    }
    return pdb, edges


def describe(edge: tuple[int, int], atoms: list) -> str:
    i, j = edge
    a, b = atoms[i], atoms[j]
    return f"{a.residue.name}{a.residue.id}:{a.name}--{b.residue.name}{b.residue.id}:{b.name}"


def main() -> None:
    ff = parse_ffld(FFLD)
    initial_pdb, initial_edges = pdb_graph(INITIAL_PDB)
    endpoint_pdb, endpoint_edges = pdb_graph(R_ENDPOINT_PDB)
    initial_atoms = list(initial_pdb.topology.atoms())
    endpoint_atoms = list(endpoint_pdb.topology.atoms())
    mae_atoms = mae_table(MAE, "m_atom")
    mae_bond_rows = mae_table(MAE, "m_bond")
    alignment = json.loads(SOURCE_ALIGNMENT.read_text(encoding="utf-8"))

    # The MAE table preserves the PDB serial and atom/residue labels. Its
    # internal atom labels match the FFLD row order, allowing indexed graph
    # comparison after validating these identities.
    initial_rows = [
        line for line in INITIAL_PDB.read_text(encoding="utf-8", errors="replace").splitlines()
        if line.startswith(("ATOM  ", "HETATM"))
    ]
    element_to_atomic_number = {
        element.symbol.upper(): element.atomic_number
        for element in app.element.Element._elements_by_atomic_number.values()
    }
    order_ok = len(mae_atoms) == len(initial_rows) == len(ff.atoms)
    mismatch_count = 0
    if order_ok:
        for i, (row, pdb_line, ff_atom) in enumerate(zip(mae_atoms, initial_rows, ff.atoms), start=1):
            matches = (
                int(row[0]) == i
                and int(row[17]) == int(pdb_line[6:11])
                and row[9].strip() == pdb_line[12:16].strip()
                and row[8].strip() == pdb_line[17:20].strip()
                and int(row[10]) == element_to_atomic_number[pdb_line[76:78].strip().upper()]
                and row[14].strip() == ff_atom.name
            )
            if not matches:
                mismatch_count += 1
    else:
        mismatch_count = max(len(mae_atoms), len(initial_rows), len(ff.atoms))
    if mismatch_count:
        raise ValueError(f"MAE/initial-PDB/FFLD ordered atom identity mismatch: {mismatch_count} rows")
    if len(endpoint_atoms) != len(ff.atoms) or not alignment.get("ordered_atom_names_and_elements_match"):
        raise ValueError("The active R endpoint PDB is not in the audited FFLD atom order")

    mae_edges = {
        (min(int(row[1]), int(row[2])) - 1, max(int(row[1]), int(row[2])) - 1)
        for row in mae_bond_rows
    }
    mae_edge_records: dict[tuple[int, int], list[list[str]]] = defaultdict(list)
    for row in mae_bond_rows:
        edge = (min(int(row[1]), int(row[2])) - 1, max(int(row[1]), int(row[2])) - 1)
        mae_edge_records[edge].append(row)
    duplicate_mae_edges = []
    for (i, j), rows in sorted(mae_edge_records.items()):
        if len(rows) > 1:
            atom_i, atom_j = mae_atoms[i], mae_atoms[j]
            duplicate_mae_edges.append({
                "edge": f"{atom_i[8].strip()}{atom_i[5]}:{atom_i[9].strip()}--{atom_j[8].strip()}{atom_j[5]}:{atom_j[9].strip()}",
                "atom_indices_1based": [i + 1, j + 1],
                "record_indices_1based": [int(row[0]) for row in rows],
                "record_orientations_1based": [[int(row[1]), int(row[2])] for row in rows],
                "bond_orders": [int(row[3]) for row in rows],
            })
    duplicate_record_count = sum(len(rows) - 1 for rows in mae_edge_records.values())
    ff_index = ff.index_of()
    ff_edges = {
        (min(ff_index[a], ff_index[b]), max(ff_index[a], ff_index[b]))
        for a, b, *_ in ff.stretch
    }
    if mae_edges != ff_edges:
        raise ValueError("MAE and FFLD bond graphs are not identical")
    if len(mae_bond_rows) != 8201 or len(duplicate_mae_edges) != 2 or duplicate_record_count != 2:
        raise ValueError("Unexpected MAE bond-record multiplicity; review the source before using it")

    initial_ffld_only = sorted(ff_edges - initial_edges)
    initial_pdb_only = sorted(initial_edges - ff_edges)
    endpoint_ffld_only = sorted(ff_edges - endpoint_edges)
    endpoint_pdb_only = sorted(endpoint_edges - ff_edges)
    initial_ffld_labels = [describe(edge, initial_atoms) for edge in initial_ffld_only]
    initial_pdb_labels = [describe(edge, initial_atoms) for edge in initial_pdb_only]
    endpoint_ffld_labels = [describe(edge, endpoint_atoms) for edge in endpoint_ffld_only]
    endpoint_pdb_labels = [describe(edge, endpoint_atoms) for edge in endpoint_pdb_only]

    # The initial PDB graph has missing modified-ligand/peptide connectivity;
    # the filtered active R endpoint PDB restores those 26 edges. Both PDB
    # parses retain the five disulfide links that are absent from FFLD/MAE.
    if len(initial_ffld_only) != 26 or len(initial_pdb_only) != 5:
        raise ValueError("Unexpected initial-PDB versus FFLD graph difference")
    if endpoint_ffld_only or len(endpoint_pdb_only) != 5:
        raise ValueError("Unexpected active R-endpoint versus FFLD graph difference")

    report = {
        "schema": "p3_mae_ffld_topology_comparison_v2",
        "status": "ACTIVE_R_ENDPOINT_HAS_FFLD_GRAPH_PLUS_FIVE_DISULFIDES__TERMS_UNRESOLVED",
        "inputs": {
            "mae": str(MAE),
            "initial_pdb": str(INITIAL_PDB),
            "active_R_endpoint_pdb": str(R_ENDPOINT_PDB),
            "ffld": str(FFLD),
            "source_endpoint_alignment_audit": str(SOURCE_ALIGNMENT),
            "sha256": {
                "mae": sha256(MAE),
                "initial_pdb": sha256(INITIAL_PDB),
                "active_R_endpoint_pdb": sha256(R_ENDPOINT_PDB),
                "ffld": sha256(FFLD),
                "source_endpoint_alignment_audit": sha256(SOURCE_ALIGNMENT),
            },
        },
        "ordered_atom_identity": {
            "mae_initial_pdb_ffld_atom_counts": [len(mae_atoms), len(initial_rows), len(ff.atoms)],
            "mae_initial_pdb_ffld_ordered_identity_match": mismatch_count == 0,
            "active_R_endpoint_atom_count": len(endpoint_atoms),
            "active_R_endpoint_order_supported_by_source_alignment_audit": bool(alignment.get("ordered_atom_names_and_elements_match")),
            "mismatch_rows": mismatch_count,
        },
        "bond_counts": {
            "mae": len(mae_edges),
            "mae_bond_records": len(mae_bond_rows),
            "mae_duplicate_record_count": duplicate_record_count,
            "ffld": len(ff_edges),
            "initial_structure_openmm_pdb_topology": len(initial_edges),
            "active_R_endpoint_openmm_pdb_topology": len(endpoint_edges),
        },
        "graph_comparison": {
            "mae_equals_ffld": mae_edges == ff_edges,
            "mae_duplicate_edges": duplicate_mae_edges,
            "initial_pdb_ffld_edges_missing_from_initial_pdb": initial_ffld_labels,
            "initial_pdb_edges_absent_from_mae_and_ffld": initial_pdb_labels,
            "active_R_endpoint_ffld_edges_missing_from_endpoint": endpoint_ffld_labels,
            "active_R_endpoint_edges_absent_from_mae_and_ffld": endpoint_pdb_labels,
            "active_R_endpoint_contains_all_FFLD_edges": not endpoint_ffld_only,
            "active_R_endpoint_extra_edge_count": len(endpoint_pdb_only),
        },
        "interpretation": [
            "The supplied initial.mae and SMT_param.log have identical ordered atom identities and identical 8,199-edge bond graphs.",
            "The MAE table has 8,201 bond records but only 8,199 unique edges; two peptide-boundary edges are duplicated in reverse order. FFLD emits 8,199 stretch records, one per unique edge. The graph-set comparison does not hide these source-record duplicates.",
            "The original initial_structure.pdb parser graph lacks the 25 within-SMT bonds and the CYS182-SMT183 peptide boundary, but the active filtered mhetase_P3_reactant_endpoint.pdb contains all 8,199 FFLD edges.",
            "The active R endpoint PDB also contains five CYS SG-SG disulfide edges beyond FFLD/MAE. These links must remain in the model; their source-consistent bonded terms, charges, and 1-4/exclusion treatment are unresolved.",
            "Thus the active R endpoint topology is not blocked by the earlier 26-edge ligand/peptide mismatch. The remaining topology/parameter gate is consistent treatment of the five disulfides, plus global charge/provenance review.",
        ],
        "limits": [
            "This is a static topology comparison only; it does not approve force-field values or construct a production System.",
            "No atom typing, parameter generation, OpenMM energy calculation, QM, minimization, MD, FEP, or EVB run was performed.",
        ],
    }
    out_json = ROOT / "p3_mae_ffld_topology_comparison.json"
    out_md = ROOT / "p3_mae_ffld_topology_comparison.md"
    out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    md = [
        "# P3 Maestro FFLD and endpoint topology comparison",
        "",
        f"**Status:** `{report['status']}`",
        "",
        "A static comparison verifies that the supplied `initial.mae` and `SMT_param.log` have identical 8,199-edge graphs and matching ordered atom identities. The active filtered R endpoint PDB also contains every FFLD edge. It has five additional disulfide edges, which FFLD and MAE omit.",
        "",
        "| Topology source | Bond count | Difference from FFLD |",
        "|---|---:|---|",
        f"| Maestro `initial.mae` | {len(mae_edges)} | exact match |",
        f"| FFLD `SMT_param.log` | {len(ff_edges)} | reference |",
        f"| Original `initial_structure.pdb` parsed by OpenMM | {len(initial_edges)} | lacks 26 FFLD edges; adds 5 disulfides |",
        f"| Active `mhetase_P3_reactant_endpoint.pdb` parsed by OpenMM | {len(endpoint_edges)} | contains all FFLD edges; adds 5 disulfides |",
        "",
        "The 26 edges missing from the original PDB graph are the 25 within-SMT bonds and CYS182–SMT183 peptide boundary. The active R endpoint PDB restores all 26. This resolves the earlier 26-edge graph concern for the active R input.",
        "",
        "The MAE declares 8,201 bond rows; two are duplicate peptide-boundary records in reverse order (`CYS182:C–SMT183:N` and `SMT183:C–GLU184:N`). The 8,199-edge graph and FFLD stretch count collapse these duplicates, so they do not create extra unique bonds. Inspect these rows if regenerating parameter input; the five disulfides are absent as unique edges in MAE and FFLD.",
        "",
        "## Remaining disulfide gate",
        "",
        "The active R endpoint includes these five SG–SG bonds, absent from both MAE and FFLD:",
        "",
    ]
    md.extend(f"- `{edge}`" for edge in endpoint_pdb_labels)
    md.extend([
        "",
        "The disulfides must stay in the model. Their compatible bonded terms, charges, and 1–4/exclusion treatment still need reconciliation; do not remove them just to make the FFLD graph match.",
        "",
        "## Limits",
        "",
        "This is a static topology comparison, not force-field validation or a production OpenMM System. No parameter-generation job or molecular calculation was performed.",
        "",
        f"Source hashes are recorded in `{out_json.name}`. Reproduce with `python {Path(__file__).name}` from this directory.",
        "",
    ])
    out_md.write_text("\n".join(md), encoding="utf-8")
    print(json.dumps({
        "status": report["status"],
        "bond_counts": report["bond_counts"],
        "active_R_endpoint_contains_all_FFLD_edges": report["graph_comparison"]["active_R_endpoint_contains_all_FFLD_edges"],
        "active_R_endpoint_extra_disulfides": endpoint_pdb_labels,
        "outputs": [str(out_json), str(out_md)],
    }, indent=2))


if __name__ == "__main__":
    main()
