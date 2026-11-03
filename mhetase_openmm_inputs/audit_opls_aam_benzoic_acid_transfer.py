#!/usr/bin/env python3
"""Static source audit for possible OPLS-AA/M TPA acid-group terms.

This script does not assign production parameters.  It records whether the
locally available GROMACS OPLS-AA/M files contain a complete bonded and
nonbonded representation of a benzoic-acid-like group that could be mapped to
the P3 TPA product.  No molecular calculations are performed.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path


TYPE_RE = re.compile(r"^\s*opls_(\d+)\s+(.+?)\s*$")
NB_RE = re.compile(r"^\s*opls_(\d+)\s+(\S+)\s+(\d+)\s+([\d.eE+-]+)\s+([\d.eE+-]+)\s+\S+\s+([\d.eE+-]+)\s+([\d.eE+-]+)")


def matching_terms(path: Path, section: str, pattern: tuple[str, ...]) -> list[str]:
    """Return exact type-pattern rows, accepting reversal of an interaction."""
    found: list[str] = []
    current = ""
    for line in path.read_text(errors="replace").splitlines():
        section_match = re.match(r"^\s*\[\s*([^]]+)\s*\]", line)
        if section_match:
            current = section_match.group(1).strip().lower()
            continue
        if current != section or not line.strip() or line.lstrip().startswith(";"):
            continue
        tokens = line.split(";", 1)[0].split()
        if len(tokens) < len(pattern):
            continue
        rule = tuple(tokens[:len(pattern)])
        def accepts(candidate: tuple[str, ...], target: tuple[str, ...]) -> bool:
            return all(rule_type == "X" or rule_type == target_type for rule_type, target_type in zip(candidate, target))
        if not (accepts(rule, pattern) or accepts(rule, tuple(reversed(pattern)))):
            continue
        record = line.strip()
        if record not in found:
            found.append(record)
    return found


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--forcefield-dir",
        type=Path,
        default=Path(__file__).resolve().parent / "opls_aam_source" / "oplsaam.ff",
    )
    parser.add_argument("--output-json", type=Path)
    parser.add_argument("--output-md", type=Path)
    args = parser.parse_args()

    ff = args.forcefield_dir.resolve()
    files = {
        "atomtypes": ff / "atomtypes.atp",
        "nonbonded": ff / "ffnonbonded.itp",
        "bonded": ff / "ffbonded.itp",
        "bonded_new": ff / "ffbonded_new.itp",
        "description": ff / "forcefield.doc",
    }
    missing = [str(path) for path in files.values() if not path.is_file()]
    if missing:
        raise SystemExit("Required source files are missing: " + "; ".join(missing))

    wanted = {267, 268, 269, 270, 470}
    atomtypes: dict[str, dict] = {}
    for line in files["atomtypes"].read_text(errors="replace").splitlines():
        match = TYPE_RE.match(line)
        if match and int(match.group(1)) in wanted:
            name = int(match.group(1))
            fields = match.group(2).split(";", 1)
            mass = float(fields[0].split()[0])
            comment = fields[1].strip() if len(fields) > 1 else ""
            atomtypes[str(name)] = {"mass_dalton": mass, "label": comment}

    nonbonded: dict[str, dict] = {}
    for line in files["nonbonded"].read_text(errors="replace").splitlines():
        match = NB_RE.match(line)
        if match and int(match.group(1)) in wanted:
            number, element, atomic_number, mass, charge, sigma, epsilon = match.groups()
            nonbonded[number] = {
                "element_label": element,
                "atomic_number": int(atomic_number),
                "mass_dalton": float(mass),
                "charge_e": float(charge),
                "sigma_nm": float(sigma),
                "epsilon_kj_mol": float(epsilon),
                "source_line": line.strip(),
            }

    # GROMACS bonded files refer to the atom-type class in ffnonbonded.itp,
    # not to the OPLS numeric type identifier. In particular, opls_470 maps
    # to class C, so searching for a literal "C470" would be incorrect.
    patterns = {
        "bonds": {
            "ring_C2__acid_C1": ("CA", "C"),
            "acid_C1__carbonyl_O2": ("C", "O_3"),
            "acid_C1__hydroxyl_OH": ("C", "OH"),
            "acid_OH__proton_HH": ("OH", "HO"),
        },
        "angles": {
            "ring_C3__ring_C2__acid_C1": ("CA", "CA", "C"),
            "ring_C2__acid_C1__carbonyl_O2": ("CA", "C", "O_3"),
            "ring_C2__acid_C1__hydroxyl_OH": ("CA", "C", "OH"),
            "carbonyl_O2__acid_C1__hydroxyl_OH": ("O_3", "C", "OH"),
            "acid_C1__hydroxyl_OH__proton_HH": ("C", "OH", "HO"),
        },
        "proper_dihedrals": {
            "ring_C4__ring_C3__ring_C2__acid_C1": ("CA", "CA", "CA", "C"),
            "ring_C3__ring_C2__acid_C1__carbonyl_O2": ("CA", "CA", "C", "O_3"),
            "ring_C3__ring_C2__acid_C1__hydroxyl_OH": ("CA", "CA", "C", "OH"),
            "ring_C2__acid_C1__hydroxyl_OH__proton_HH": ("CA", "C", "OH", "HO"),
        },
    }
    bonded_coverage: dict[str, dict] = {}
    for group, group_patterns in patterns.items():
        section = "dihedraltypes" if group == "proper_dihedrals" else ("angletypes" if group == "angles" else "bondtypes")
        for label, pattern in group_patterns.items():
            matches = []
            for source_key in ("bonded", "bonded_new"):
                for line in matching_terms(files[source_key], section, pattern):
                    matches.append({"file": files[source_key].name, "record": line})
            bonded_coverage[label] = {
                "class_pattern": list(pattern),
                "matches": matches,
                "present": bool(matches),
            }

    tpa_acid_candidates = {
        "TPA:C1": {"opls_type": 470, "candidate_class": "C", "rationale": "source label: carbonyl carbon in benzoic acid"},
        "TPA:O2": {"opls_type": 269, "candidate_class": "O_3", "rationale": "source label: neutral COOH carbonyl oxygen"},
        "TPA:OH": {"opls_type": 268, "candidate_class": "OH", "rationale": "source label: neutral COOH hydroxyl oxygen"},
        "TPA:HH": {"opls_type": 270, "candidate_class": "HO", "rationale": "source label: neutral COOH hydroxyl hydrogen"},
    }
    for atom, candidate in tpa_acid_candidates.items():
        candidate["nonbonded_record"] = nonbonded.get(str(candidate["opls_type"]))
    acid_charge_sum = sum(
        float(candidate["nonbonded_record"]["charge_e"])
        for candidate in tpa_acid_candidates.values()
        if candidate.get("nonbonded_record")
    )

    description = files["description"].read_text(errors="replace").strip()
    result = {
        "status": "ACID_GROUP_BONDED_CANDIDATES_FOUND__PRODUCT_CHARGES_AND_LINEAGE_UNVERIFIED",
        "scope": "Static text audit only; no atom typing, parameter assignment, OpenMM build, or calculation.",
        "forcefield_description": description,
        "source_directory": str(ff),
        "source_sha256": {name: sha256(path) for name, path in files.items()},
        "units": {
            "charges": "elementary charge",
            "sigma": "nm in ffnonbonded.itp",
            "epsilon": "kJ/mol in ffnonbonded.itp",
            "bonded_terms": "native GROMACS OPLS-AA/M file units/conventions",
        },
        "relevant_atom_types": atomtypes,
        "relevant_nonbonded_records": nonbonded,
        "mapped_P3_TPA_acid_atom_candidates": tpa_acid_candidates,
        "candidate_four_atom_charge_sum_e": acid_charge_sum,
        "bonded_term_class_coverage": bonded_coverage,
        "interpretation": {
            "type_470": "The local source labels opls_470 as the carbonyl carbon in benzoic acid. Its ffnonbonded record maps to bonded class C; bonded terms must therefore be looked up by class, not by the literal identifier C470.",
            "acid_group_terms": "The source contains class-based C-CA, C-O_3, C-OH and OH-HO bond candidates, associated acid angles, and benzoic-acid/aromatic-acid proper torsions. The exact matched source rows are recorded in bonded_term_class_coverage.",
            "charge_gap": f"The four candidate acid-atom type charges sum to {acid_charge_sum:+.3f} e and are not a standalone neutral-fragment charge vector. The associated ring charge distribution is needed for charge closure. Product-wide TPA charge, O3/O4 resonance handling, and total charge -1 remain unresolved.",
            "forcefield_lineage": "This GROMACS OPLS-AA/M source has not been reconciled with the deposited P3 FFLD 4.1.0 assignments or all EVBOpenMM nonbonded/1-4 conventions. Treat the extracted terms as cross-source candidates, not production parameters.",
            "coverage_limit": "The term scan is a static class-pattern check; complete mapping to each product bond, angle, proper/improper, exclusions, 1-4 treatment, and P3 endpoint parameters still needs review.",
        },
        "next_required_inputs": [
            "A supported source or reviewed derivation for the complete aromatic C1-O2/OH-HH bonded environment, including all required proper/improper terms.",
            "Product-specific TPA partial charges that sum to -1 e and are compatible with the selected endpoint force-field family.",
            "A documented atom-type and 1-4/nonbonded convention reconciliation with the actual P3 R System.",
        ],
    }

    report_dir = Path(__file__).resolve().parent
    json_path = args.output_json or report_dir / "p3_opls_aam_benzoic_acid_transfer_audit.json"
    md_path = args.output_md or report_dir / "p3_opls_aam_benzoic_acid_transfer_audit.md"
    json_path.parent.mkdir(parents=True, exist_ok=True)
    json_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    rows = [
        "# OPLS-AA/M benzoic-acid source-transfer audit",
        "",
        "**Status:** aromatic COOH bonded-term candidates found; product charges and force-field lineage remain unverified.",
        "",
        f"Source: `{ff}` ({description}). This is a static inspection of the local GROMACS force-field files; it does not generate parameters or run a calculation.",
        "",
        "## What the source contains",
        "",
        "The source labels `opls_470` as the carbonyl carbon in benzoic acid; its nonbonded class is `C`. Candidate atom types for the local TPA acid group are `opls_470` (C1), `opls_269` (O2), `opls_268` (OH), and `opls_270` (HH), based on the source labels and classes. The bonded files use these classes rather than numeric OPLS IDs and contain the main COOH bond, angle, and benzoic-acid proper-torsion patterns. This is a four-atom candidate only; it is not a full TPA parameterization.",
        "",
        "## Why this does not complete P3 TPA parameters",
        "",
        "The nonbonded entry for `opls_470` maps to the GROMACS bonded class `C`; the bonded files use class names rather than numeric OPLS identifiers. They contain candidate `C–CA`, `C–O_3`, `C–OH`, and `OH–HO` bonds, the local acid angles, and benzoic-acid/aromatic-acid proper torsions. These source rows can support a preliminary aromatic COOH bonded-term bundle, subject to exact class mapping and endpoint convention checks.",
        "",
        f"The four candidate acid-atom partial charges sum to {acid_charge_sum:+.3f} e; ring atoms are part of the charge model, so this is not a neutral-fragment charge vector. The full TPA charge distribution, including equivalent treatment of the O3/O4 carboxylate and total charge −1 e, remains unresolved. The generic `X–CA–CA–X` aromatic-ring torsion covers the ring-to-carbonyl edge pattern in the static class lookup.",
        "",
        "## Disposition",
        "",
        "Retain the extracted COOH terms as a cross-source candidate bundle for product parameter recovery. Do not add them to the production P3 endpoint builder yet. First reconcile atom classes and units against P3 FFLD/EVBOpenMM, obtain a complete TPA charge set, and audit the product TPA plus Ser183 terms and matched production R/P Systems.",
        "",
        "## Reproducibility",
        "",
        "Run the audit script from the project checkout with Python 3. It reads only the local OPLS-AA/M text files and writes the adjacent JSON/Markdown report. SHA-256 hashes of each source file are recorded in the JSON.",
        "",
        f"Source evidence: `{files['atomtypes'].name}`, `{files['nonbonded'].name}`, `{files['bonded'].name}`, `{files['bonded_new'].name}`, `{files['description'].name}`.",
    ]
    table = [
        "",
        "| Type | Bonded class | Source label | Charge (e) | σ (nm) | ε (kJ/mol) |",
        "|---|---|---|---:|---:|---:|",
    ]
    for number in sorted(wanted):
        record = nonbonded.get(str(number))
        label = atomtypes.get(str(number), {}).get("label", "")
        if record:
            table.append(
                f"| `opls_{number}` | `{record['element_label']}` | {label} | {record['charge_e']:.3f} | "
                f"{record['sigma_nm']:.5f} | {record['epsilon_kj_mol']:.5f} |"
            )
    table.extend(["", "## Matched bonded-term candidates", ""])
    for label, item in bonded_coverage.items():
        state = "found" if item["present"] else "not found"
        table.append(f"- `{label}` (`{'–'.join(item['class_pattern'])}`): **{state}**")
        for match in item["matches"]:
            table.append(f"  - `{match['file']}`: `{match['record']}`")
    table.append("")
    insertion = rows.index("## Why this does not complete P3 TPA parameters")
    rows[insertion:insertion] = table
    md_path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    print(json_path)
    print(md_path)
    print(result["status"])


if __name__ == "__main__":
    main()
