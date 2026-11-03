"""Text-level full R/P atom-map audit; does not import OpenMM or run a workflow."""
from __future__ import annotations

import gzip
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PKG = Path(__file__).resolve().parent
MAP_PATH = ROOT / "mhetase_full_atom_mapping.json.gz"


def pdb_by_serial(path: Path):
    atoms = {}
    for line in path.read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        serial = int(line[6:11])
        if serial in atoms:
            raise ValueError(f"Duplicate serial {serial} in {path}")
        element = line[76:78].strip().upper()
        if not element:
            element = "".join(c for c in line[12:16].strip() if c.isalpha())[:1].upper()
        atoms[serial] = {
            "name": line[12:16].strip(),
            "chain": line[21:22].strip(),
            "element": element,
            "residue_field": line[22:26].strip(),
        }
    return atoms


def main() -> None:
    payload = json.loads(gzip.open(MAP_PATH, "rt", encoding="utf-8").read())
    r_atoms = pdb_by_serial(ROOT / "mhetase_paper_amber_R.pdb")
    p_atoms = pdb_by_serial(ROOT / "mhetase_product_geometry_candidate.pdb")
    pairs = payload["pairs"]
    errors = []
    if len(r_atoms) != 73608 or len(p_atoms) != 73608 or len(pairs) != 73608:
        errors.append(f"atom/map counts R={len(r_atoms)} P={len(p_atoms)} map={len(pairs)}; expected 73608 each")
    if set(r_atoms) != set(p_atoms):
        errors.append("R and P PDB serial inventories differ")
    if set(r_atoms) != set(range(1, 73609)):
        errors.append("R PDB serials are not exactly the contiguous 1..73608 sequence required by this map's serial ordering")
    if set(p_atoms) != set(range(1, 73609)):
        errors.append("P PDB serials are not exactly the contiguous 1..73608 sequence required by this map's serial ordering")
    r_refs, p_refs = set(), set()
    serial_map = {}
    for idx, pair in enumerate(pairs):
        if len(pair) != 2 or len(pair[0]) != 4 or len(pair[1]) != 4:
            errors.append(f"map pair {idx} is not a pair of four-field AtomReferences")
            continue
        rr, pr = pair
        if rr[0] != "R" or pr[0] != "P":
            errors.append(f"map pair {idx} has wrong state labels {rr[0]!r}/{pr[0]!r}")
        if not isinstance(rr[2], int) or not isinstance(pr[2], int):
            errors.append(f"map pair {idx} residue IDs are not integers")
        rref, pref = tuple(rr), tuple(pr)
        if rref in r_refs or pref in p_refs:
            errors.append(f"duplicate AtomReference at map pair {idx}: {rref!r} / {pref!r}")
        r_refs.add(rref); p_refs.add(pref)
        # The compressed file's order is serial-sorted; its index i corresponds to
        # PDB serial i+1 as recorded by the mapping-generation script.
        serial = idx + 1
        serial_map[serial] = (rr, pr)
        for state, ref, atom, serial_side in (("R", rr, r_atoms.get(serial), 0), ("P", pr, p_atoms.get(serial), 1)):
            if atom is None:
                errors.append(f"{state} serial {serial} missing from PDB")
                continue
            if ref[3] != atom["name"]:
                errors.append(f"{state} serial {serial}: mapped atom name {ref[3]!r} != PDB {atom['name']!r}")
            if ref[1] != atom["chain"]:
                errors.append(f"{state} serial {serial}: mapped chain {ref[1]!r} != PDB {atom['chain']!r}")
        if serial in r_atoms and serial in p_atoms and r_atoms[serial]["element"] != p_atoms[serial]["element"]:
            errors.append(f"serial {serial}: R/P element mismatch")

    expected = {
        2597: (("R", "1", 183, "C1"), ("P", "Z", 1, "C1")),
        2598: (("R", "1", 183, "O2"), ("P", "Z", 1, "O2")),
        2599: (("R", "1", 183, "O1"), ("P", "1", 183, "OG")),
        68233: (("R", "1", 20616, "O"), ("P", "Z", 1, "OH")),
        68234: (("R", "1", 20616, "H1"), ("P", "Z", 1, "HH")),
        68235: (("R", "1", 20616, "H2"), ("P", "1", 183, "HG")),
    }
    for serial, expected_pair in expected.items():
        observed = serial_map.get(serial)
        if observed is None or (tuple(observed[0]), tuple(observed[1])) != expected_pair:
            errors.append(f"reactive map serial {serial}: got {observed!r}, expected {expected_pair!r}")

    if errors:
        print(f"FAIL: {len(errors)} issue(s)")
        for error in errors[:30]:
            print(f"- {error}")
        raise SystemExit(1)
    print("PASS: R/P PDB and compressed map each contain 73,608 serial-ordered atoms")
    print("PASS: map references are unique; mapped atom names/chains match each PDB; R/P element identity matches by serial")
    print("PASS: six reaction-center atom correspondences match the declared identities")
    print("LIMIT: residue_id values were not independently reconstructed from raw PDB columns; exact OpenMM PDBFile parsing must be checked in an OpenMM-enabled environment")


if __name__ == "__main__":
    main()
