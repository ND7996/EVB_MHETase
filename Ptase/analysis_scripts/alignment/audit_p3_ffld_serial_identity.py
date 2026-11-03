"""Verify every ordered FFLD atom row against its PDB serial and element.

Static parsing only: no OpenMM System or Context is created.
"""
from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path

from openmm.app import PDBFile

ROOT = Path(r"D:\MHETase")
PDB = ROOT / "P3_MHETase" / "initial_structure.pdb"
FFLD = ROOT / "P3_MHETase" / "SMT_param.log"
OUT = ROOT / "mhetase_openmm_inputs" / "p3_ffld_serial_identity_audit.json"
MD = ROOT / "mhetase_openmm_inputs" / "p3_ffld_serial_identity_audit.md"


def main() -> None:
    src = Path(os.environ.get("EVBOPENMM_SRC", r"D:\EVBOpenMM\src")).resolve()
    if not (src / "evbopenmm" / "__init__.py").is_file():
        raise ImportError(f"EVBOpenMM source checkout not found: {src}")
    sys.path.insert(0, str(src))
    from evbopenmm.parameterizer.opls import parse_ffld

    pdb = PDBFile(str(PDB))
    atoms = list(pdb.topology.atoms())
    ff = parse_ffld(FFLD)
    if len(atoms) != len(ff.atoms):
        raise ValueError(f"PDB/FFLD atom counts differ: {len(atoms)} vs {len(ff.atoms)}")

    mismatches = []
    serials = []
    for index, (atom, row) in enumerate(zip(atoms, ff.atoms)):
        atom_serial = int(atom.id)
        serials.append(atom_serial)
        match = re.fullmatch(r"([A-Za-z]+)(\d+)", row.name)
        expected_element = atom.element.symbol.upper() if atom.element else None
        encoded_element = match.group(1)[0].upper() if match else None
        encoded_serial = int(match.group(2)) if match else None
        ff_element = row.vdw_symbol[:1].upper()
        if (not match or encoded_serial != atom_serial or encoded_element != expected_element
                or ff_element != expected_element):
            mismatches.append({
                "index0": index,
                "pdb_serial": atom_serial,
                "pdb_residue": f"{atom.residue.name}{atom.residue.id}",
                "pdb_atom_name": atom.name,
                "pdb_element": expected_element,
                "ffld_row_name": row.name,
                "ffld_vdw_symbol": row.vdw_symbol,
                "ffld_encoded_serial": encoded_serial,
            })

    if serials != list(range(1, len(atoms) + 1)):
        raise ValueError("PDB serials are not contiguous and ordered from 1")
    if mismatches:
        raise ValueError(f"Found {len(mismatches)} FFLD/PDB serial or element identity mismatches")

    result = {
        "schema": "p3_ffld_serial_identity_audit_v1",
        "status": "PASS_ALL_FFLD_ROWS_MATCH_PDB_SERIAL_AND_ELEMENT",
        "pdb": str(PDB),
        "ffld": str(FFLD),
        "evbopenmm_source": str(src),
        "atom_count": len(atoms),
        "pdb_serial_range": [serials[0], serials[-1]],
        "serials_contiguous_and_ordered": True,
        "ffld_row_name_convention": "element-prefixed global PDB atom serial, e.g. C2597 for PDB serial 2597",
        "row_to_pdb_serial_and_element_mismatch_count": 0,
        "limitations": [
            "This verifies the FFLD row-to-PDB serial and element identity, not parameter correctness.",
            "It does not resolve the five PDB disulfide edges missing from the FFLD graph.",
            "It does not validate FFLD/OPLS-AA/M force-field equivalence or build an OpenMM System.",
        ],
    }
    OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    MD.write_text(
        "# P3 FFLD row-to-PDB serial identity audit\n\n"
        f"**Status:** `{result['status']}`.\n\n"
        f"Parsed {len(atoms):,} atoms from the P3 PDB and {len(ff.atoms):,} FFLD rows. "
        "The PDB serials are contiguous from 1 through 8,091. Every FFLD row name encodes "
        "the matching PDB serial and element (for example, `C2597` corresponds to PDB atom "
        "serial 2,597); the FFLD van der Waals element symbol also matches.\n\n"
        "This closes the row-order/identity question for the supplied R parameter log. It "
        "does not establish parameter accuracy, repair the five missing disulfide terms, "
        "prove FFLD equivalence to EVBOpenMM OPLS-AA/M, or validate an EVB model. No System, "
        "Context, energy evaluation, minimization, or simulation was created.\n\n"
        "Machine-readable details: `p3_ffld_serial_identity_audit.json`.\n",
        encoding="utf-8",
    )
    print(json.dumps({"status": result["status"], "atom_count": len(atoms),
                      "mismatches": len(mismatches), "report": str(MD), "json": str(OUT)}, indent=2))


if __name__ == "__main__":
    main()
