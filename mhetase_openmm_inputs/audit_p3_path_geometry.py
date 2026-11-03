"""Static geometry audit of P3 reactant-like and partially transformed snapshots.

Reports selected active-site distances only. It does not identify a transition
state, prove concertedness, or test whether the intermediate is a minimum.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(r"D:\MHETase")
P3 = ROOT / "P3_MHETase"


def read_pdb(path: Path):
    atoms = {}
    for line in path.read_text(encoding="ascii", errors="replace").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        name = line[12:16].strip()
        resname = line[17:20].strip()
        chain = line[21:22].strip()
        resid = int(line[22:26])
        xyz = tuple(float(line[a:b]) for a, b in ((30, 38), (38, 46), (46, 54)))
        key = (chain, resid, name)
        atoms[key] = {"resname": resname, "xyz_A": xyz}
    return atoms


def distance(atoms, a, b):
    try:
        xa, xb = atoms[a]["xyz_A"], atoms[b]["xyz_A"]
    except KeyError as exc:
        raise KeyError(f"Missing path-audit atom {exc.args[0]!r}") from exc
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(xa, xb)))


def main():
    initial_path = P3 / "initial_structure.pdb"
    inter_path = P3 / "intermedia_structure.pdb"
    initial, inter = read_pdb(initial_path), read_pdb(inter_path)

    # The P3 file uses local residue IDs; the original catalytic water is WAT616.
    r = {
        "C1_O1": distance(initial, ("", 183, "C1"), ("", 183, "O1")),
        "C1_O2": distance(initial, ("", 183, "C1"), ("", 183, "O2")),
        "waterO_C1": distance(initial, ("", 616, "O"), ("", 183, "C1")),
        "waterO_HisNE2": distance(initial, ("", 616, "O"), ("", 486, "NE2")),
    }
    it = {
        "C1_O1": distance(inter, ("", 183, "C1"), ("", 183, "O1")),
        "C1_O2": distance(inter, ("", 183, "C1"), ("", 183, "O2")),
        "C1_water_derived_OH": distance(inter, ("", 183, "C1"), ("", 183, "OH")),
        "HisNE2_HE2": distance(inter, ("", 486, "NE2"), ("", 486, "HE2")),
        "SerO1_HisHE2": distance(inter, ("", 183, "O1"), ("", 486, "HE2")),
    }
    result = {
        "status": "PASS_STATIC_GEOMETRY_READ",
        "inputs": {"reactant_like": str(initial_path), "partially_transformed": str(inter_path)},
        "distances_A": {"reactant_like": r, "partially_transformed": it},
        "interpretation": [
            "The partially transformed snapshot contains a proton on His486 and a shortened Ser O1-to-His H distance, consistent with a proton-relay geometry in this snapshot.",
            "C1-O2 remains carbonyl-like in the partially transformed snapshot; the geometry alone does not demonstrate a fully tetrahedral oxyanion center.",
            "A single snapshot is not proof of a transition state, a stable intermediate, concertedness, or a free-energy minimum. Use it as a structural reference for path fidelity only."
        ],
    }
    out = ROOT / "mhetase_openmm_inputs" / "p3_path_geometry_audit.json"
    out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
