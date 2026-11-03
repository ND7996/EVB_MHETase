"""Static audit of His528 and transferred-H identities in P3 R/I/P structures."""
from __future__ import annotations

import gzip
import json
from pathlib import Path

ROOT = Path(r"D:\MHETase")
PKG = ROOT / "mhetase_openmm_inputs"
FILES = {
    "R": ROOT / "mhetase_P3_reactant_endpoint.pdb",
    "I_snapshot": ROOT / "P3_MHETase" / "intermedia_structure.pdb",
    "P": ROOT / "mhetase_P3_product_endpoint_candidate.pdb",
}
MAP = PKG / "p3_reactant_relay_product_atom_map.json.gz"
JSON_OUT = PKG / "p3_histidine_relay_microstate_audit.json"
MD_OUT = PKG / "p3_histidine_relay_microstate_audit.md"


def extract_residue(path: Path, residue_id: str = "486") -> dict:
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")) or line[22:26].strip() != residue_id:
            continue
        rows.append({
            "resname": line[17:20].strip(),
            "chain": line[21:22].strip(),
            "resid": line[22:26].strip(),
            "atom": line[12:16].strip(),
            "element": line[76:78].strip().upper(),
        })
    if not rows:
        raise ValueError(f"No residue {residue_id} found in {path}")
    names = {r["resname"] for r in rows}
    if len(names) != 1:
        raise ValueError(f"Residue {residue_id} has inconsistent residue names in {path}: {names}")
    atom_names = {r["atom"] for r in rows}
    return {
        "resname": next(iter(names)),
        "chain": rows[0]["chain"],
        "resid": residue_id,
        "atom_names": sorted(atom_names),
        "HD1_present": "HD1" in atom_names,
        "HE2_present": "HE2" in atom_names,
    }


def main() -> None:
    state_rows = {state: extract_residue(path) for state, path in FILES.items()}
    expected = {
        "R": ("HIS", True, False),
        "I_snapshot": ("HIP", True, True),
        "P": ("HIS", True, False),
    }
    for state, (resname, hd1, he2) in expected.items():
        actual = state_rows[state]
        if (actual["resname"], actual["HD1_present"], actual["HE2_present"]) != (resname, hd1, he2):
            raise ValueError(f"Unexpected His528 inventory in {state}: {actual}")

    with gzip.open(MAP, "rt", encoding="utf-8") as handle:
        map_payload = json.load(handle)
    rows = map_payload.get("rows")
    if not isinstance(rows, list) or len(rows) != 8091:
        raise ValueError("Expected the 8,091-row P3 R/I/P map")
    critical = {}
    for label, expected_refs in {
        "water_H2_relay": {
            "R": ("R", "1", "562", "H2"),
            "I": ("I", "", "486", "HE2"),
            "P": ("P", "1", "183", "HG"),
        },
        "his_original_HD1": {
            "R": ("R", "1", "486", "HD1"),
            "I": ("I", "", "486", "HD1"),
            "P": ("P", "1", "486", "HD1"),
        },
    }.items():
        matches = []
        for row in rows:
            refs = {key: (str(v[0]), str(v[1]), str(v[2]), str(v[3])) for key, v in row.items() if key in {"R", "I", "P"}}
            if all(refs.get(k) == v for k, v in expected_refs.items()):
                matches.append(row)
        if len(matches) != 1:
            raise ValueError(f"Expected exactly one mapped row for {label}; found {len(matches)}")
        critical[label] = matches[0]

    result = {
        "schema": "p3_his528_relay_microstate_audit_v1",
        "status": "PASS_STATIC_STRUCTURE_AND_MAP_AUDIT__NOT_FORCE_FIELD_VALIDATION",
        "structures": {state: str(path) for state, path in FILES.items()},
        "His528_local_residue_486": state_rows,
        "critical_atom_map_rows": critical,
        "mechanism_implication": [
            "P3 R and P PDB residue name is HIS, with HD1 and without HE2. This atom inventory corresponds to the neutral delta-protonated tautomer commonly named HID in Amber; it matches the paper's stated His528 HID chemistry at the atom-inventory level. The literal PDB residue name is not HID, so parameter templates must be checked against the atoms actually present.",
            "The partially transformed P3 snapshot contains HIP with both HD1 and HE2. The mapped water H2 is represented as His486 HE2 there, then becomes Ser183 HG in P.",
            "This confirms the structural identity of a transient His-mediated proton relay, but the snapshot is not a validated intermediate minimum or transition state.",
            "The current two-state EVB endpoint map contains four net reaction pairs and no explicit transient NE2-H2 reactive pair. A two-state model must demonstrate relay fidelity against a method-matched reference path; if it cannot, the state/coordinate model must be revised rather than claiming the relay is represented.",
        ],
        "limitations": ["No force-field protonation template, electronic structure, energy, EVB fit, or simulation was validated by this coordinate audit."],
    }
    JSON_OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    md = [
        "# P3 His528 relay microstate audit", "",
        "- Status: static structure and atom-map pass; this is not force-field validation.",
        "- R and P endpoints: residue name HIS486, with HD1 present and HE2 absent; the atom inventory corresponds to neutral delta-protonated HID tautomer (matching the paper's stated His528 tautomer).",
        "- Deposited path snapshot: HIP486 with both HD1 and HE2.",
        "- Mapped mobile proton: R HOH562:H2 → snapshot HIP486:HE2 → P SER183:HG.",
        "- Original His ring proton HD1 remains mapped His486 throughout.",
        "", "## EVB consequence", "",
        "The current R/P model uses four net endpoint bond changes and does not include the transient NE2–H2 bond as a reactive pair. The path snapshot supports the relay atom identity, but does not prove a stable intermediate or validate a two-state EVB surface. Two-state mechanism fidelity must be checked against reaction-path reference data that resolves the transient His protonation and the C1–O2 valence change.",
        "", "No electronic-structure calculation, force-field validation, EVB fit, energy, Context, minimization, MD or FEP was performed.", "",
    ]
    MD_OUT.write_text("\n".join(md), encoding="utf-8")
    print(json.dumps({"status": result["status"], "states": state_rows, "outputs": [str(JSON_OUT), str(MD_OUT)]}, indent=2))


if __name__ == "__main__":
    main()
