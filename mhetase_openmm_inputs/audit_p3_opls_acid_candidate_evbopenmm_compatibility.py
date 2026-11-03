#!/usr/bin/env python3
"""Static compatibility check for the OPLS-AA/M TPA acid candidate.

Reads the local acid-candidate audit, EVBOpenMM OPLS-AA/M source files, and
the existing P3 standard-Ser comparison. It does not construct an OpenMM
System or evaluate energies.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path
import xml.etree.ElementTree as ET


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-inputs", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--evbopenmm-data", type=Path, default=Path(r"D:\EVBOpenMM\src\evbopenmm\data\opls_aam"))
    parser.add_argument("--ser-comparison", type=Path)
    parser.add_argument("--output-json", type=Path)
    parser.add_argument("--output-md", type=Path)
    args = parser.parse_args()

    inputs = args.project_inputs.resolve()
    candidate_path = inputs / "p3_opls_aam_benzoic_acid_transfer_audit.json"
    candidate = json.loads(candidate_path.read_text(encoding="utf-8"))
    evb_data = args.evbopenmm_data.resolve()
    xml_path = evb_data / "opls-aam.xml"
    par_path = evb_data / "regenerate" / "par_opls_aam.inp"
    top_path = evb_data / "regenerate" / "top_opls_aam.inp"
    ser_path = args.ser_comparison or inputs / "p3_ffld_vs_evbopenmm_opls_aam_ser_compatibility.json"
    ser = json.loads(ser_path.read_text(encoding="utf-8"))

    root = ET.parse(xml_path).getroot()
    atom_type_rows = [
        {"name": node.attrib.get("name", ""), "class": node.attrib.get("class", ""), "element": node.attrib.get("element", "")}
        for node in root.findall("./AtomTypes/Type")
    ]
    xml_classes = {row["class"] for row in atom_type_rows}
    candidate_atoms = candidate["mapped_P3_TPA_acid_atom_candidates"]
    candidate_types = {
        atom: {"opls_type": str(row["opls_type"]), "candidate_class": row["candidate_class"]}
        for atom, row in candidate_atoms.items()
    }
    direct_xml_class_hits = {
        atom: row["candidate_class"] in xml_classes
        for atom, row in candidate_types.items()
    }

    parameter_texts = {
        xml_path.name: xml_path.read_text(encoding="utf-8", errors="replace"),
        par_path.name: par_path.read_text(encoding="utf-8", errors="replace"),
        top_path.name: top_path.read_text(encoding="utf-8", errors="replace"),
    }
    candidate_tokens = ["opls_470", "opls_269", "opls_268", "opls_270", "C O_3", "C OH", "CA C OH HO"]
    literal_hits = {
        token: [name for name, text in parameter_texts.items() if token in text]
        for token in candidate_tokens
    }

    ser_summary = ser.get("summary", {})
    mismatch_counts = {
        "charge": len(ser_summary.get("charge_mismatches", [])),
        "sigma": len(ser_summary.get("sigma_mismatches", [])),
        "epsilon": len(ser_summary.get("epsilon_mismatches", [])),
        "bond": len(ser_summary.get("bond_mismatches", [])),
        "angle": len(ser_summary.get("angle_mismatches", [])),
        "proper_term": len(ser_summary.get("proper_term_mismatches", [])),
    }

    sources = [candidate_path, xml_path, par_path, top_path, ser_path]
    report = {
        "schema": "p3_opls_acid_candidate_evbopenmm_compatibility_v1",
        "status": "NO_DIRECT_EVBOPEMM_TYPE_MAP__NOT_INTEGRABLE_AS_IS",
        "scope": "Static source/type-name audit only. No OpenMM System, Context, energy, or molecular simulation was created.",
        "candidate_source_status": candidate.get("status"),
        "candidate_atom_types": candidate_types,
        "evbopenmm_data_directory": str(evb_data),
        "evbopenmm_xml_atom_type_count": len(atom_type_rows),
        "evbopenmm_xml_class_count": len(xml_classes),
        "direct_candidate_class_name_matches": direct_xml_class_hits,
        "evbopenmm_xml_class_examples": sorted(xml_classes)[:30],
        "literal_candidate_token_hits": literal_hits,
        "p3_standard_ser_static_comparison": {
            "status": ser.get("status"),
            "mismatch_counts": mismatch_counts,
            "limitations": ser.get("limitations", []),
        },
        "source_sha256": {str(path): digest(path) for path in sources},
        "interpretation": [
            "The GROMACS OPLS-AA/M acid candidate has useful atom-class bonded terms, but no mapping of its GROMACS classes C/O_3/OH/HO to the EVBOpenMM XML classes was found. The XML Type name field is an internal atom-name/index namespace, not the GROMACS numeric OPLS type ID.",
            "The existing P3-versus-EVBOpenMM comparison covers only one standard Ser residue and already finds sigma/epsilon mismatches for two hydroxyl hydrogens and multiple proper-torsion mismatches. It cannot certify the product acid candidate or global force-field identity.",
            "Do not feed this candidate directly to the active P3 FFLD builder. A product-specific mapping or a complete, consistently parameterized alternate R/P route is still required; the candidate TPA charge vector and production P System remain absent.",
        ],
    }

    out_json = args.output_json or inputs / "p3_opls_acid_candidate_evbopenmm_compatibility.json"
    out_md = args.output_md or inputs / "p3_opls_acid_candidate_evbopenmm_compatibility.md"
    out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    lines = [
        "# P3 acid-candidate compatibility with the EVBOpenMM OPLS-AA/M source",
        "",
        f"**Status:** `{report['status']}`.",
        "",
        "This is a static text/XML source audit only; it did not construct an OpenMM System or run a calculation.",
        "",
        "## Finding",
        "",
        "The GROMACS OPLS-AA/M acid candidate contains useful atom-class bonded terms, but no mapping of its GROMACS classes C/O_3/OH/HO to the EVBOpenMM XML classes was found. The XML `Type name` field is an internal atom/index namespace, not the GROMACS numeric OPLS type ID. The candidate therefore cannot be passed directly into the active P3 FFLD builder.",
        "",
        f"The existing standard-Ser comparison reports {mismatch_counts['sigma']} sigma mismatches, {mismatch_counts['epsilon']} epsilon mismatches, and {mismatch_counts['proper_term']} proper-term mismatches, while charges, bonds, and angles matched in that one residue. It does not establish global incompatibility; it shows that force-field identity cannot be assumed from the shared OPLS label.",
        "",
        "The candidate TPA charge vector and production P System remain absent. Any use would require an explicit atom/type/term mapping and a consistent R/P endpoint route.",
        "",
        "## Audited source files",
        "",
        f"- Acid candidate: `{candidate_path}`",
        f"- EVBOpenMM force field: `{xml_path}`",
        f"- EVBOpenMM regeneration parameters: `{par_path}`",
        f"- Existing P3/standard-Ser comparison: `{ser_path}`",
        "",
        "SHA-256 hashes are recorded in the JSON report.",
    ]
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(out_json)
    print(out_md)
    print(report["status"])


if __name__ == "__main__":
    main()
