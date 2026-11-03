from __future__ import annotations

import hashlib
import json
from pathlib import Path

import openmm.app as app

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parent
LEDGER = ROOT / "p3_reactive_site_charge_transfer_ledger.json"
R_PDB = PROJECT / "mhetase_P3_reactant_endpoint.pdb"
P_PDB = PROJECT / "mhetase_P3_product_endpoint_candidate.pdb"
COVERAGE_FILES = [
    ROOT / "p3_product_reactive_site_parameter_coverage.json",
    PROJECT / "P3_product_reactive_site_parameter_coverage.json",
]
AUDIT_JSON = ROOT / "p3_product_parameter_coverage_mapping_audit.json"
AUDIT_MD = ROOT / "p3_product_parameter_coverage_mapping_audit.md"
INITIAL_RECONCILIATION_CORRECTIONS_PER_COPY = 11


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def ref_tuple(value: list | tuple) -> tuple[str, str, str, str]:
    if not isinstance(value, (list, tuple)) or len(value) != 4:
        raise ValueError(f"Expected canonical four-field atom reference, got {value!r}")
    return str(value[0]), str(value[1]), str(value[2]), str(value[3])


def main() -> None:
    ledger = read_json(LEDGER)
    if ledger.get("schema") != "mhetase_p3_reactive_site_charge_transfer_ledger_v1":
        raise ValueError("Unexpected charge-transfer ledger schema")
    ledger_rows = ledger.get("atom_records", [])
    ledger_by_p = {ref_tuple(row["P_reference"]): row for row in ledger_rows}
    if len(ledger_rows) != 28 or len(ledger_by_p) != 28:
        raise ValueError("Expected 28 unique mapped product atoms in the charge ledger")

    pdb = app.PDBFile(str(R_PDB))
    r_element_by_ref = {
        ("R", str(atom.residue.chain.id), str(atom.residue.id), str(atom.name).strip()): atom.element.symbol.upper()
        for atom in pdb.topology.atoms()
        if atom.element is not None
    }
    r_atoms = set(r_element_by_ref)
    if len(r_atoms) != 8091:
        raise ValueError(f"Expected 8,091 unique R endpoint AtomReferences; found {len(r_atoms)}")
    p_pdb = app.PDBFile(str(P_PDB))
    p_element_by_ref = {
        ("P", str(atom.residue.chain.id), str(atom.residue.id), str(atom.name).strip()): atom.element.symbol.upper()
        for atom in p_pdb.topology.atoms()
        if atom.element is not None
    }
    p_atoms = set(p_element_by_ref)
    if len(p_atoms) != 8091:
        raise ValueError(f"Expected 8,091 unique P endpoint AtomReferences; found {len(p_atoms)}")

    before_hashes = {str(path): sha256(path) for path in COVERAGE_FILES}
    corrected: list[dict] = []
    after: dict[str, dict] = {}
    for path in COVERAGE_FILES:
        payload = read_json(path)
        if payload.get("schema") != "mhetase_p3_product_reactive_site_parameter_coverage_v1":
            raise ValueError(f"Unexpected coverage schema in {path}")
        rows = payload.get("atoms", [])
        by_p = {ref_tuple(row["P_reference"]): row for row in rows}
        if len(rows) != 28 or set(by_p) != set(ledger_by_p):
            raise ValueError(f"Product atom set does not match charge ledger in {path}")
        source_refs: set[tuple[str, str, str, str]] = set()
        for p_ref, row in by_p.items():
            if p_ref not in p_atoms:
                raise ValueError(f"Mapped P product atom is absent from product endpoint PDB: {p_ref!r}")
            ledger_row = ledger_by_p[p_ref]
            r_ref = ref_tuple(ledger_row["R_source_reference"])
            if r_ref not in r_atoms:
                raise ValueError(f"Mapped R source atom is absent from active R PDB: {r_ref!r}")
            if r_ref in source_refs:
                raise ValueError(f"R source atom is mapped to multiple product atoms: {r_ref!r}")
            if r_element_by_ref[r_ref] != p_element_by_ref[p_ref]:
                raise ValueError(
                    f"Mapped R/P elements differ for {p_ref!r} <- {r_ref!r}: "
                    f"{p_element_by_ref[p_ref]} != {r_element_by_ref[r_ref]}"
                )
            source_refs.add(r_ref)
            old = row.get("R_reference")
            if old != list(r_ref):
                corrected.append({
                    "coverage_file": str(path),
                    "product_reference": list(p_ref),
                    "old_R_reference": old,
                    "correct_R_reference": list(r_ref),
                })
                row["R_reference"] = list(r_ref)

        if len(source_refs) != 28:
            raise ValueError("The 28 product atoms do not map bijectively to 28 unique R source atoms")
        payload["mapping_audit"] = {
            "status": "PASS_28_PRODUCT_ATOM_REFERENCES_MATCH_BOTH_ENDPOINT_PDBS",
            "atom_reference_fields": ["state", "chain_id", "residue_id", "atom_name"],
            "source_ledger": str(LEDGER),
            "active_R_endpoint_pdb": str(R_PDB),
            "active_P_endpoint_pdb": str(P_PDB),
            "product_atom_count": 28,
            "unique_R_source_atom_count": len(source_refs),
            "unique_P_product_atom_count": len(by_p),
            "element_identity_matches": 28,
            "R_source_atoms_present_in_active_endpoint": True,
            "P_product_atoms_present_in_active_endpoint": True,
            "production_parameter_approval": False,
            "note": "Mapping correction only; candidate and missing parameter dispositions are unchanged.",
        }
        after[str(path)] = payload

    # Both human-facing copies describe one parameter inventory. Verify their
    # atom-level mapping and dispositions now agree while preserving extra
    # term-inventory metadata present only in the root-level copy.
    root_payload = after[str(COVERAGE_FILES[1])]
    package_payload = after[str(COVERAGE_FILES[0])]
    if root_payload["atoms"] != package_payload["atoms"]:
        raise ValueError("Root and package coverage copies still disagree atom by atom")

    for path, payload in zip(COVERAGE_FILES, (package_payload, root_payload)):
        path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    report = {
        "schema": "mhetase_p3_product_parameter_coverage_mapping_audit_v1",
        "status": "PASS_CANONICAL_28_ATOM_MAPPING_IN_BOTH_ENDPOINTS__PARAMETERS_STILL_UNAPPROVED",
        "source_files": {
            "charge_transfer_ledger": str(LEDGER),
            "active_R_endpoint_pdb": str(R_PDB),
            "active_P_endpoint_pdb": str(P_PDB),
            "coverage_json_copies": [str(path) for path in COVERAGE_FILES],
        },
        "source_sha256": {
            "charge_transfer_ledger": sha256(LEDGER),
            "active_R_endpoint_pdb": sha256(R_PDB),
            "active_P_endpoint_pdb": sha256(P_PDB),
        },
        "coverage_before_sha256": before_hashes,
        "coverage_after_sha256": {str(path): sha256(path) for path in COVERAGE_FILES},
        "product_atom_count": 28,
        "unique_R_source_atom_count": 28,
        "unique_P_product_atom_count": 28,
        "mapped_element_identity_match_count": 28,
        "R_source_atoms_present_in_active_endpoint": True,
        "P_product_atoms_present_in_active_endpoint": True,
        "references_corrected_this_run_per_copy": len(corrected) // 2,
        "references_corrected_in_initial_reconciliation_per_copy": INITIAL_RECONCILIATION_CORRECTIONS_PER_COPY,
        "corrected_rows": corrected,
        "parameter_values_changed": False,
        "production_parameter_approval": False,
        "limits": [
            "Only R/P AtomReference encoding was reconciled; no force-field values were changed.",
            "TPA product partial charges remain unassigned; Ser183 values remain candidates.",
            "The audit does not validate bonded terms, exceptions, global charges, an OpenMM System, or EVB behavior.",
        ],
    }
    AUDIT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    md = [
        "# P3 product parameter coverage atom-map audit",
        "",
        f"**Status:** `{report['status']}`",
        "",
        "The two product parameter coverage JSON files contained noncanonical five-field R references for regenerated Ser183. They now use the four-field OpenMM AtomReference schema: state, chain, residue ID, atom name. The authoritative references come from the reactive-site charge-transfer ledger; all 28 R source atoms and all 28 P product atoms were checked against their active endpoint PDBs, and all 28 mapped element identities match.",
        "",
        f"The 28 product atoms map bijectively to 28 present R atoms and 28 present P atoms with matching elements. The initial reconciliation corrected {INITIAL_RECONCILIATION_CORRECTIONS_PER_COPY} Ser183 references per copy; this rerun changed {report['references_corrected_this_run_per_copy']} per copy. The key mappings are product `SER183:OG` ← R `SMT183:O1` and product `SER183:HG` ← R water `HOH562:H2`.",
        "",
        "No parameter values changed. The TPA charge vector remains absent, Ser183 values remain candidates, and neither JSON describes a production P-state force field or OpenMM System.",
        "",
        "Reproduce with `python reconcile_p3_product_parameter_coverage.py` in the prepared MHETase environment.",
        "",
    ]
    AUDIT_MD.write_text("\n".join(md), encoding="utf-8")
    print(json.dumps({
        "status": report["status"],
        "references_corrected_this_run_per_copy": report["references_corrected_this_run_per_copy"],
        "references_corrected_in_initial_reconciliation_per_copy": report["references_corrected_in_initial_reconciliation_per_copy"],
        "unique_product_atoms": report["product_atom_count"],
        "unique_R_source_atoms": report["unique_R_source_atom_count"],
        "unique_P_product_atoms": report["unique_P_product_atom_count"],
        "mapped_element_identity_matches": report["mapped_element_identity_match_count"],
        "R_and_P_references_present": True,
        "production_parameter_approval": report["production_parameter_approval"],
    }, indent=2))


if __name__ == "__main__":
    main()
