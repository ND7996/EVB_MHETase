"""Inspect R reactive-pair bond graph and nonbonded exceptions from XML only."""
from __future__ import annotations

import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
XML = ROOT / "mhetase_paper_amber_R_system.xml"
PAIRS = {
    "C1-Ser225 O1 (R bond; breaks in P)": (2597 - 1, 2599 - 1),
    "water O-H2 (R bond; breaks in P)": (68233 - 1, 68235 - 1),
    "C1-water O (formed only in P)": (2597 - 1, 68233 - 1),
    "Ser O1-H2 (formed only in P)": (2599 - 1, 68235 - 1),
}


def main() -> None:
    root = ET.parse(XML).getroot()
    forces = {force.attrib.get("name"): force for force in root.find("Forces")}
    bonds = forces["HarmonicBondForce"].find("Bonds")
    edges = set()
    for bond in bonds:
        a, b = int(bond.attrib["p1"]), int(bond.attrib["p2"])
        edges.add(tuple(sorted((a, b))))
    nb = forces["NonbondedForce"]
    exceptions = {}
    for entry in nb.find("Exceptions"):
        a, b = int(entry.attrib["p1"]), int(entry.attrib["p2"])
        exceptions[tuple(sorted((a, b)))] = entry.attrib

    failures = []
    print(f"R XML reactive-site bond terms: {len(bonds)} total harmonic bonds")
    print(f"R XML nonbonded exceptions: {len(exceptions)}")
    for label, (a, b) in PAIRS.items():
        pair = tuple(sorted((a, b)))
        bonded = pair in edges
        exception = exceptions.get(pair)
        zeroed = bool(exception and float(exception["q"]) == 0.0 and float(exception["eps"]) == 0.0)
        print(f"{label}: bonded={bonded}; exception={exception}; fully_zeroed={zeroed}")
        if "R bond" in label and (not bonded or not zeroed):
            failures.append(f"Expected R-bond pair missing bond/zero exception: {label}")
        if "formed only in P" in label and (bonded or exception is not None):
            failures.append(f"Expected P-only pair unexpectedly bonded/excluded in R: {label}")
    if failures:
        for failure in failures:
            print("FAIL:", failure)
        raise SystemExit(1)
    print("PASS: R-only reactive bonds have zero nonbonded exceptions; P-only pairs are absent in R.")
    print("LIMIT: this does not validate P-state exceptions or all 1–3 paths; build and validate those from the audited P topology/System.")


if __name__ == "__main__":
    main()
