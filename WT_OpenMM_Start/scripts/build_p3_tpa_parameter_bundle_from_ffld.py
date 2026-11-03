"""Package an already-audited P3 TPA FFLD assignment as a candidate JSON bundle.

This performs static parsing and mapping only. It neither generates parameters nor
creates an OpenMM System. The bundle is deliberately not production-approved.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "mhetase_openmm_inputs"
DEFAULT_AUDIT = WORK / "future_product_TPA_FFLD_audit.json"
DEFAULT_OUTPUT = WORK / "p3_tpa_product_parameter_bundle_candidate.json"
FAMILIES = {
    "bonds": (2, "stretch"),
    "angles": (3, "bending"),
    "propers": (4, "proper"),
    "impropers": (4, "improper"),
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", type=Path, default=DEFAULT_AUDIT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()

    audit = json.loads(args.audit.read_text(encoding="utf-8"))
    expected_status = "PASS_STATIC_TPA_FFLD_AUDIT__NOT_PRODUCT_SYSTEM_APPROVAL"
    if audit.get("status") != expected_status:
        raise ValueError(f"Only a fully passing TPA FFLD audit can be packaged; got {audit.get('status')!r}")
    checks = audit.get("checks")
    if not isinstance(checks, dict) or not checks or any(value is not True for value in checks.values()):
        raise ValueError("The audit must contain a complete check record with every check explicitly true.")
    for key in ("ffld_log", "sdf", "atom_map", "term_inventory"):
        path = Path(audit["inputs"][key]).resolve()
        expected_hash = audit.get("source_sha256", {}).get(key)
        if not expected_hash:
            raise ValueError("Audit does not record source hashes; rerun the updated static TPA FFLD audit.")
        if sha256(path) != expected_hash:
            raise ValueError(f"Audited source changed since validation: {key} ({path})")

    evb_src = Path(os.environ.get("EVBOPENMM_SRC", r"D:\EVBOpenMM\src")).resolve()
    if not (evb_src / "evbopenmm" / "__init__.py").is_file():
        raise ImportError(f"EVBOpenMM checkout not found: {evb_src}")
    sys.path.insert(0, str(evb_src))
    from evbopenmm.parameterizer.opls import parse_ffld

    ff = parse_ffld(audit["inputs"]["ffld_log"])
    ffld_text = Path(audit["inputs"]["ffld_log"]).read_text(encoding="utf-8", errors="replace")
    version_match = re.search(r"^\s*FFLD_VERSION\s+(\S+)", ffld_text, re.MULTILINE)
    atom_map_path = Path(audit["inputs"]["atom_map"])
    with atom_map_path.open(newline="", encoding="utf-8") as handle:
        atom_rows = list(csv.DictReader(handle))
    atom_rows.sort(key=lambda row: int(row["index_1based"]))
    names = [row["atom_name"] for row in atom_rows]
    elements = [row["element"].upper() for row in atom_rows]
    if len(names) != 17 or len(ff.atoms) != 17:
        raise ValueError(f"Expected 17 mapped TPA atoms, found map={len(names)}, FFLD={len(ff.atoms)}")
    if audit.get("atom_order_map") != [
        {"index_1based": i + 1, "atom_name": name, "element": elements[i],
         "ffld_row_name": ff.atoms[i].name}
        for i, name in enumerate(names)
    ]:
        raise ValueError("Audit atom-order map no longer matches the current FFLD rows and atom map")

    index = ff.index_of()
    atoms = []
    for i, (name, element, row) in enumerate(zip(names, elements, ff.atoms)):
        if row.vdw_symbol[:1].upper() != element:
            raise ValueError(f"Element mismatch at mapped TPA atom {name}")
        atoms.append({
            "P_reference": ["P", "Z", "1", name],
            "atom_name": name,
            "element": element,
            "ffld_row_name": row.name,
            "opls_type_id": int(row.opls_type),
            "vdw_symbol": row.vdw_symbol,
            "partial_charge_e_candidate": float(row.charge),
            "sigma_angstrom_candidate": float(row.sigma),
            "epsilon_kcal_mol_candidate": float(row.epsilon),
            "approval": "candidate_only_not_validated_in_full_P3_system",
        })

    bonded = {}
    for family, (n_atoms, attribute) in FAMILIES.items():
        entries = []
        for term in getattr(ff, attribute):
            row_names = list(term[:n_atoms])
            try:
                mapped_names = [names[index[item]] for item in row_names]
            except KeyError as exc:
                raise ValueError(f"Unresolvable {family} FFLD atom name {exc.args[0]!r}") from exc
            entries.append({
                "P_references": [["P", "Z", "1", item] for item in mapped_names],
                "atom_names": mapped_names,
                "ffld_row_names": row_names,
                "parameters_ffld_native_units_candidate": [float(x) for x in term[n_atoms:]],
                "approval": "candidate_only_not_validated_in_full_P3_system",
            })
        bonded[family] = entries

    # Mirror the audited P3 FFLD converter's OPLS exception convention: omit
    # 1-2/1-3 nonbonded pairs and apply 0.5 charge/LJ scaling to proper-torsion
    # terminal pairs, with geometric LJ mixing. Keep these explicitly candidate-only.
    graph = {i: set() for i in range(len(names))}
    for a, b, *_ in ff.stretch:
        i, j = index[a], index[b]
        graph[i].add(j)
        graph[j].add(i)
    excluded12_13 = set()
    for start in range(len(names)):
        frontier = {start}
        visited = {start}
        for _depth in (1, 2):
            frontier = {neighbor for node in frontier for neighbor in graph[node]} - visited
            visited.update(frontier)
            excluded12_13.update(tuple(sorted((start, node))) for node in frontier)
    proper14 = set()
    for a, _b, _c, d, *_ in ff.proper:
        pair = tuple(sorted((index[a], index[d])))
        if pair not in excluded12_13 and pair[0] != pair[1]:
            proper14.add(pair)
    exceptions = []
    for i, j in sorted(excluded12_13 | proper14):
        if (i, j) in proper14:
            charge_product = 0.5 * float(ff.atoms[i].charge) * float(ff.atoms[j].charge)
            sigma = math.sqrt(float(ff.atoms[i].sigma) * float(ff.atoms[j].sigma))
            epsilon = 0.5 * math.sqrt(float(ff.atoms[i].epsilon) * float(ff.atoms[j].epsilon))
            category = "scaled_1_4_from_proper_torsion"
        else:
            charge_product = sigma = epsilon = 0.0
            category = "excluded_1_2_or_1_3"
        exceptions.append({
            "P_references": [["P", "Z", "1", names[i]], ["P", "Z", "1", names[j]]],
            "atom_names": [names[i], names[j]],
            "category": category,
            "charge_product_e2_candidate": charge_product,
            "sigma_angstrom_candidate": sigma,
            "epsilon_kcal_mol_candidate": epsilon,
            "approval": "candidate_only_source_convention_requires_full_system_review",
        })

    charge_sum = sum(atom["partial_charge_e_candidate"] for atom in atoms)
    if abs(charge_sum + 1.0) > 0.02:
        raise ValueError(f"Candidate TPA charge does not close to -1 e: {charge_sum:.8f}")
    result = {
        "schema": "mhetase_p3_tpa_parameter_bundle_candidate_v1",
        "status": "AUDITED_FFLD_CANDIDATE_BUNDLE__NOT_PRODUCTION_P_PARAMETERS",
        "parameter_source": {
            "description": "Existing FFLD assignment parsed by the checked-out EVBOpenMM FFLD reader",
            "declared_ffld_version": version_match.group(1) if version_match else None,
            "source_log": audit["inputs"]["ffld_log"],
            "source_sha256": audit["source_sha256"]["ffld_log"],
            "evbopenmm_source": str(evb_src),
            "source_compatibility_with_P3_R": "requires independent review; FFLD-to-EVBOpenMM OPLS-AA/M equivalence is not established",
        },
        "audit_file": str(args.audit.resolve()),
        "audit_sha256": sha256(args.audit),
        "target_fragment": {"residue": ["P", "Z", "1"], "atom_count": 17,
                            "formal_charge_e": -1, "candidate_partial_charge_sum_e": charge_sum},
        "atoms": atoms,
        "bonded_terms_ffld_native_units": bonded,
        "nonbonded_exceptions_candidate": exceptions,
        "coverage_counts": {"atoms": len(atoms), **{key: len(value) for key, value in bonded.items()},
                            "excluded_1_2_1_3_pairs": len(excluded12_13),
                            "scaled_1_4_pairs": len(proper14),
                            "all_exception_pairs": len(exceptions)},
        "required_before_use": [
            "Review and approve force-field source/version compatibility with the complete P3 R system.",
            "Reconcile this fragment with the 11-atom Ser183 bundle, product topology and boundary terms.",
            "Rebuild P-state nonbonded exceptions, exclusions and 1-4 terms from the complete P graph.",
            "Reconcile the disulfide parameter source, total-system charge, ions, water and periodic settings.",
            "Build and statically audit the complete matched P OpenMM System before EVB construction.",
        ],
        "limitations": [
            "This is a deterministic package of an existing, already-audited assignment; it does not generate parameters.",
            "No OpenMM System or Context is created and no energy or dynamics calculation is performed.",
            "A passing fragment audit does not approve these parameters for the full P3 model.",
            "The FFLD native parameter units are preserved; no conversion or fitting is performed.",
        ],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    summary_path = args.output.with_suffix(".md")
    summary_path.write_text(
        "# P3 TPA parameter bundle candidate\n\n"
        f"**Status:** `{result['status']}`. This is a candidate package, not an approved P-state force field.\n\n"
        f"- Atoms: {len(atoms)}; mapped residue: `P/Z/1`; formal/net charge target: −1 e; "
        f"candidate charge sum: {charge_sum:.6f} e.\n"
        f"- Terms: {len(bonded['bonds'])} bonds, {len(bonded['angles'])} angles, "
        f"{len(bonded['propers'])} propers, {len(bonded['impropers'])} impropers; "
        f"candidate exclusions/1–4 records: {len(exceptions)}.\n"
        f"- Source FFLD version: `{version_match.group(1) if version_match else 'not declared'}`; "
        f"source log SHA-256: `{result['parameter_source']['source_sha256']}`.\n\n"
        "The source values remain in FFLD-native units and are mapped atom-by-atom in the JSON. "
        "Before use, reconcile the FFLD lineage with the full P3 R source, Ser183 boundary, "
        "disulfides, solvent/ions and product exceptions. No OpenMM System or energy was generated.\n\n"
        f"Machine-readable bundle: `{args.output.name}`. Input audit: `{args.audit.name}`.\n",
        encoding="utf-8",
    )
    print(json.dumps({"status": result["status"], "atoms": len(atoms),
                      "coverage_counts": result["coverage_counts"], "output": str(args.output),
                      "summary": str(summary_path)}, indent=2))


if __name__ == "__main__":
    main()

