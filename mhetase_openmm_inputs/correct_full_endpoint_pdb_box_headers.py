"""Set full-system R/P PDB CRYST1 headers from the audited R OpenMM System box."""
from __future__ import annotations
import hashlib, json, math
from pathlib import Path
import openmm
from openmm import unit

ROOT = Path(r"D:\MHETase")
XML = ROOT / "mhetase_paper_amber_R_system.xml"
PDBS = [ROOT / "mhetase_paper_amber_R.pdb", ROOT / "mhetase_product_geometry_candidate.pdb"]
OUT = ROOT / "mhetase_openmm_inputs" / "full_endpoint_box_header_correction_audit.json"

def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()

def vec_nm(v):
    return tuple(float(x) for x in v.value_in_unit(unit.nanometer))

def length(v):
    return math.sqrt(sum(x*x for x in v))

def angle(u, v):
    cosine = sum(x*y for x, y in zip(u, v)) / (length(u) * length(v))
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))

def main():
    system = openmm.XmlSerializer.deserialize(XML.read_text(encoding="utf-8"))
    if not isinstance(system, openmm.System):
        raise TypeError("R XML did not deserialize to an OpenMM System")
    a, b, c = [vec_nm(v) for v in system.getDefaultPeriodicBoxVectors()]
    aA, bA, cA = [length(v) * 10.0 for v in (a, b, c)]
    alpha, beta, gamma = angle(b, c), angle(a, c), angle(a, b)
    cryst = f"CRYST1{aA:9.3f}{bA:9.3f}{cA:9.3f}{alpha:7.2f}{beta:7.2f}{gamma:7.2f} P 1           1"
    if len(cryst) < 66:
        raise ValueError(f"Malformed CRYST1 line: {cryst!r}")
    results = []
    for path in PDBS:
        original = path.read_bytes()
        lines = original.splitlines(keepends=True)
        indices = [i for i, line in enumerate(lines) if line.startswith(b"CRYST1")]
        if len(indices) != 1:
            raise ValueError(f"Expected exactly one CRYST1 record in {path}; found {len(indices)}")
        i = indices[0]
        old_record = lines[i]
        old_line = old_record.rstrip(b"\r\n").decode("ascii")
        newline = b"\r\n" if old_record.endswith(b"\r\n") else b"\n" if old_record.endswith(b"\n") else b""
        new_record = cryst.encode("ascii") + newline
        unchanged_body = b"".join(lines[:i] + lines[i+1:])
        if old_line != cryst:
            lines[i] = new_record
            updated = b"".join(lines)
            path.write_bytes(updated)
        else:
            updated = original
        only_cryst1_changed = (updated.replace(new_record, b"", 1) == unchanged_body) if old_line != cryst else True
        results.append({"file": str(path), "old_cryst1": old_line, "new_cryst1": cryst, "changed": old_line != cryst, "sha256_before": sha(original), "sha256_after": sha(updated), "only_cryst1_changed": only_cryst1_changed})
    report = {
        "schema": "full_endpoint_box_header_correction_audit_v1",
        "status": "CRYST1_HEADERS_SET_FROM_R_SYSTEM",
        "source_system_xml": str(XML),
        "source_box_vectors_nm": [list(a), list(b), list(c)],
        "cell_lengths_angstrom": [aA, bA, cA],
        "cell_angles_degrees": [alpha, beta, gamma],
        "pdb_precision_note": "PDB CRYST1 rounds lengths to 0.001 angstrom and angles to 0.01 degree; exact periodic vectors remain in the OpenMM System XML.",
        "files": results,
        "execution_boundary": "Only CRYST1 header records were changed. No atom coordinates, topology, OpenMM Context, energy or simulation was changed or run."
    }
    OUT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))

if __name__ == "__main__":
    main()
