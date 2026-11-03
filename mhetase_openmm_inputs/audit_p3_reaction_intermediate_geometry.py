"""Static mapped-geometry comparison for P3 reactant, intermediate and product.

Reads PDB coordinates and the explicit R/I/P atom map. Computes only distances
and bond-centered angles; it does not assign connectivity, bond order, energy,
force-field parameters, or a transition-state/intermediate free-energy status.
"""
from __future__ import annotations
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path

ROOT = Path(r"D:\\MHETase")
OUT = ROOT / "mhetase_openmm_inputs"
MAP = OUT / "p3_reactant_relay_product_atom_map.json.gz"
PDBS = {
    "R": ROOT / "mhetase_P3_reactant_endpoint.pdb",
    "I": ROOT / "P3_MHETase" / "intermedia_structure.pdb",
    "P": ROOT / "mhetase_P3_product_endpoint_candidate.pdb",
}


def parse_pdb(path: Path, state: str):
    atoms = {}
    residues = {}
    conect_records = 0
    for line in path.read_text(encoding="ascii", errors="replace").splitlines():
        if line.startswith("CONECT"):
            conect_records += 1
            continue
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        key = (state, line[21:22].strip(), int(line[22:26]), line[12:16].strip())
        if key in atoms:
            raise ValueError(f"Duplicate atom key in {path}: {key}")
        atoms[key] = tuple(float(line[start:start + 8]) for start in (30, 38, 46))
        residues[key] = line[17:20].strip()
    return atoms, residues, conect_records


def distance(a, b):
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def angle(a, center, b):
    u = [x - y for x, y in zip(a, center)]
    v = [x - y for x, y in zip(b, center)]
    den = math.sqrt(sum(x * x for x in u) * sum(x * x for x in v))
    if den == 0:
        raise ValueError("Zero-length vector in angle calculation")
    cosine = max(-1.0, min(1.0, sum(x * y for x, y in zip(u, v)) / den))
    return math.degrees(math.acos(cosine))


def sha256(path: Path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    mapping = json.load(gzip.open(MAP, "rt", encoding="utf-8"))
    if mapping.get("schema") != "mhetase_p3_R_I_P_atom_map_v1":
        raise ValueError("Unexpected P3 R/I/P mapping schema")
    row_by_r = {}
    for row in mapping["rows"]:
        ref = ("R", str(row["R"][1]), int(row["R"][2]), str(row["R"][3]))
        if ref in row_by_r:
            raise ValueError(f"Duplicate R mapping reference: {ref}")
        row_by_r[ref] = row

    structures = {}
    for state, path in PDBS.items():
        if not path.is_file():
            raise FileNotFoundError(path)
        structures[state] = parse_pdb(path, state)

    base = {
        "C1": ("R", "1", 183, "C1"),
        "O1": ("R", "1", 183, "O1"),
        "O2": ("R", "1", 183, "O2"),
        "C2": ("R", "1", 183, "C2"),
        "water_O": ("R", "1", 562, "O"),
        "water_H1": ("R", "1", 562, "H1"),
        "water_H2": ("R", "1", 562, "H2"),
        "His_NE2": ("R", "1", 486, "NE2"),
    }
    refs = {state: {} for state in PDBS}
    for label, rref in base.items():
        row = row_by_r.get(rref)
        if row is None:
            raise ValueError(f"Atom map lacks required R reference {rref}")
        for state in PDBS:
            raw = row[state]
            refs[state][label] = (state, str(raw[1]), int(raw[2]), str(raw[3]))

    distances = {
        "C1_to_leaving_O1": ("C1", "O1"),
        "C1_to_persistent_carbonyl_O2": ("C1", "O2"),
        "C1_to_attacking_water_O": ("C1", "water_O"),
        "water_O_to_retained_H1": ("water_O", "water_H1"),
        "water_O_to_relay_H2": ("water_O", "water_H2"),
        "His_NE2_to_relay_H2": ("His_NE2", "water_H2"),
        "leaving_O1_to_relay_H2": ("O1", "water_H2"),
    }
    angle_ligands = ("O1", "O2", "water_O", "C2")
    report = {
        "schema": "mhetase_p3_R_I_P_reactive_geometry_audit_v1",
        "status": "STRUCTURAL_GEOMETRY_ONLY_NO_ENERGY_OR_PARAMETER_VALIDATION",
        "inputs": {
            "atom_map": str(MAP),
            "atom_map_sha256": sha256(MAP),
            "structures": {state: {"path": str(path), "sha256": sha256(path)} for state, path in PDBS.items()},
        },
        "atom_mapping": {label: {state: list(refs[state][label]) for state in PDBS} for label in base},
        "structure_metadata": {
            "atom_records": {state: len(structures[state][0]) for state in PDBS},
            "CONECT_record_lines": {state: structures[state][2] for state in PDBS},
            "connectivity_note": "The I intermediate PDB contains no CONECT records; its covalent graph is not encoded in that file.",
        },
        "distances_angstrom": {},
        "C1_centered_angles_degrees": {},
        "limitations": [
            "PDB coordinates and atom names do not prove bond order, formal charge, force constants, energy, or a metastable intermediate/transition state.",
            "The I structure is one supplied geometry, not a trajectory or a free-energy minimum/path validation.",
            "A near-ideal His NE2-H2 distance in I supports the assigned proton identity but is not evidence for its energetic stability.",
        ],
    }
    for state in PDBS:
        atoms, resnames, _conect_records = structures[state]
        mapped = refs[state]
        missing = [key for key in mapped.values() if key not in atoms]
        if missing:
            raise ValueError(f"{state} structure lacks mapped active-site atoms: {missing}")
        report["distances_angstrom"][state] = {}
        for label, (a, b) in distances.items():
            va, vb = atoms[mapped[a]], atoms[mapped[b]]
            report["distances_angstrom"][state][label] = round(distance(va, vb), 4)
        center = atoms[mapped["C1"]]
        report["C1_centered_angles_degrees"][state] = {}
        for a, b in itertools.combinations(angle_ligands, 2):
            report["C1_centered_angles_degrees"][state][f"{a}-C1-{b}"] = round(
                angle(atoms[mapped[a]], center, atoms[mapped[b]]), 2
            )
        report.setdefault("mapped_residue_names", {})[state] = {
            label: resnames[mapped[label]] for label in base
        }

    report["interpretation"] = {
        "relay_H_mapping": "R water H2 -> I His486 HE2 -> P Ser183 HG",
        "intermediate_geometry_observation": (
            "I has short His NE2-H2 and retained water O-H1 distances, while C1-water O and C1-Ser O1 are both intermediate in length. "
            "C1-O2 remains 1.225 Å in I, essentially carbonyl-like; the coordinate alone therefore does not establish an oxyanion/tetrahedral valence state."
        ),
        "evb_implication": (
            "Use I as an atom-mapped structural checkpoint for the proposed His relay and heavy-atom progression, not as an energy reference or proof of an intermediate basin. "
            "The two-state R/P model must be checked along its path for these observables; if it cannot reproduce the relay and C1-O2 response, its mechanism claim is unsupported."
        ),
    }
    out_json = OUT / "p3_R_I_P_reactive_geometry_audit.json"
    out_md = OUT / "p3_R_I_P_reactive_geometry_audit.md"
    out_json.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    lines = [
        "# P3 reactant/intermediate/product reactive-geometry audit", "",
        "**Status:** static coordinate comparison only; no energy or force-field validation.", "",
        "## Mapped reactive distances", "",
        "Distances are Å. The proton is mapped R water H2 → I His486 HE2 → P Ser183 HG.", "",
        "| Pair | R | I | P |", "|---|---:|---:|---:|",
    ]
    for label in distances:
        vals = [report["distances_angstrom"][s][label] for s in PDBS]
        lines.append(f"| {label.replace('_', ' ')} | {vals[0]:.4f} | {vals[1]:.4f} | {vals[2]:.4f} |")
    lines += ["", "## What the I geometry supports", "",
        f"- His486 NE2–H2 is {report['distances_angstrom']['I']['His_NE2_to_relay_H2']:.3f} Å in I; water O–H1 remains {report['distances_angstrom']['I']['water_O_to_retained_H1']:.3f} Å.",
        f"- C1–attacking O and C1–leaving O1 are {report['distances_angstrom']['I']['C1_to_attacking_water_O']:.3f} Å and {report['distances_angstrom']['I']['C1_to_leaving_O1']:.3f} Å, respectively: both lie between the endpoint distances.",
        f"- C1–O2 is {report['distances_angstrom']['I']['C1_to_persistent_carbonyl_O2']:.3f} Å in I, remaining carbonyl-like in this coordinate file.",
        "- The I PDB contains no CONECT records, so it does not encode a covalent graph. The mapped atom coordinates alone cannot identify bond order or formal charge.",
        "- This is one structure, not an energy-optimized path point. Its atom map supports the proton relay identity but cannot establish whether the configuration is a stable intermediate, a transition-state-like snapshot, or an unevaluated geometry.",
        "",
        "## EVB relevance", "",
        "The endpoint EVB adapter represents R and P and the four net endpoint bond changes. The mapped I geometry is an additional checkpoint for the transient His proton and the C1–O2 valence response. A two-state fit must be evaluated against these path observables; matching an activation barrier alone would not validate the paper mechanism. If a stable intermediate basin is confirmed by appropriate path energetics, revisit the diabatic-state count rather than labeling the two-state path as mechanistically validated.",
        "",
        "## Reproducibility and limits", "",
        f"Reproduce with `audit_p3_reaction_intermediate_geometry.py`. Input SHA-256 values are in `{out_json.name}`. Angles are included in the JSON. PDB coordinates contain no trusted bond-order/energy data; this audit does not run an OpenMM Context, QM calculation, minimization, dynamics, FEP, or EVB.",
        ""
    ]
    out_md.write_text("\n".join(lines), encoding="utf-8")
    print(json.dumps({"status": report["status"], "json": str(out_json), "markdown": str(out_md), "distances": report["distances_angstrom"]["I"]}, indent=2))

if __name__ == "__main__":
    main()
