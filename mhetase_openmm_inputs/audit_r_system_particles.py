"""Audit R System particle count/mass classes against ordered PDB elements; no Context."""
from __future__ import annotations

import collections
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PDB = ROOT / "mhetase_paper_amber_R.pdb"
XML = ROOT / "mhetase_paper_amber_R_system.xml"
# These are the standard masses used in the serialized Amber/OpenMM System.
EXPECTED_MASS = {"H": 1.008, "C": 12.01, "N": 14.01, "O": 16.0, "S": 32.06,
                 "Na": 22.99, "Ca": 40.08, "Cl": 35.45, "P": 30.97, "Mg": 24.31}


def main() -> None:
    pdb_atoms = []
    for line in PDB.read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            serial = int(line[6:11])
            element = line[76:78].strip().capitalize()
            pdb_atoms.append((serial, line[12:16].strip(), element))
    errors = []
    if len(pdb_atoms) != 73608:
        errors.append(f"R PDB has {len(pdb_atoms)} atoms, expected 73608")
    if [x[0] for x in pdb_atoms] != list(range(1, len(pdb_atoms) + 1)):
        errors.append("R PDB atom records are not ordered by contiguous serial 1..N")

    root = ET.parse(XML).getroot()
    particles = root.find("Particles")
    if particles is None:
        raise SystemExit("FAIL: System XML has no Particles element")
    if len(particles) != len(pdb_atoms):
        errors.append(f"R XML has {len(particles)} particles vs PDB {len(pdb_atoms)} atoms")
    observed = collections.Counter()
    for i, (serial, atom_name, element) in enumerate(pdb_atoms):
        if element not in EXPECTED_MASS:
            errors.append(f"serial {serial} {atom_name}: unsupported element {element!r}")
            continue
        if i >= len(particles):
            break
        mass = float(particles[i].attrib["mass"])
        target = EXPECTED_MASS[element]
        observed[element] += 1
        if abs(mass - target) > 0.002:
            errors.append(f"particle {i} / serial {serial} {atom_name} ({element}): mass {mass} != expected {target}")

    constraints = root.find("Constraints")
    n_constraints = len(constraints) if constraints is not None else None
    if n_constraints != 0:
        errors.append(f"R System constraint count is {n_constraints}, audit expected 0 from prior system report")
    if errors:
        print(f"FAIL: {len(errors)} issue(s)")
        for error in errors[:30]:
            print(f"- {error}")
        raise SystemExit(1)
    print(f"PASS: {len(pdb_atoms)} ordered R PDB atoms match {len(particles)} R XML particles")
    print("PASS: every particle mass matches the Amber force-field mass class for its ordered PDB element")
    print("Element counts:", dict(sorted(observed.items())))
    print(f"R System constraints: {n_constraints}")
    print("LIMIT: equal masses and record order do not alone prove every force term is attached to the chemically correct atom; full force/topology audit is still required.")


if __name__ == "__main__":
    main()
