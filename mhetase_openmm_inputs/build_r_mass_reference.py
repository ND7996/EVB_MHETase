"""Record exact mapped R System masses for future P System auditing.

Run with the project's OpenMM-enabled Python from the workspace root. This
deserializes XML and parses structures only; it does not create a Context.
"""
from __future__ import annotations

import gzip
import json
from collections import Counter
from pathlib import Path

import openmm
from openmm import XmlSerializer, app, unit

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(__file__).resolve().parent / "r_mapped_particle_mass_reference.json.gz"


def references(path: Path, state: str):
    pdb = app.PDBFile(str(path))
    ref_to_index = {}
    ref_to_element = {}
    for index, atom in enumerate(pdb.topology.atoms()):
        ref = (state, str(atom.residue.chain.id), int(atom.residue.id), atom.name.strip())
        if ref in ref_to_index:
            raise ValueError(f"Duplicate AtomReference: {ref}")
        ref_to_index[ref] = index
        ref_to_element[ref] = atom.element.symbol if atom.element else None
    return pdb, ref_to_index, ref_to_element


def main() -> None:
    r_pdb, r_idx, r_el = references(ROOT / "mhetase_paper_amber_R.pdb", "R")
    p_pdb, p_idx, p_el = references(ROOT / "mhetase_product_geometry_candidate.pdb", "P")
    system = XmlSerializer.deserialize((ROOT / "mhetase_paper_amber_R_system.xml").read_text())
    if system.getNumParticles() != len(r_idx) or len(r_idx) != 73608 or len(p_idx) != 73608:
        raise ValueError("Expected 73,608 particles/references in both states and R XML")
    if system.getNumConstraints() != 0:
        raise ValueError(f"Expected audited R constraint count 0; found {system.getNumConstraints()}")
    mapping = json.loads(gzip.open(ROOT / "mhetase_full_atom_mapping.json.gz", "rt", encoding="utf-8").read())
    records = []
    masses = Counter()
    seen_r, seen_p = set(), set()
    for raw_r, raw_p in mapping["pairs"]:
        rr, pr = tuple(raw_r), tuple(raw_p)
        if rr in seen_r or pr in seen_p:
            raise ValueError(f"Duplicate AtomReference in map: {rr!r} -> {pr!r}")
        seen_r.add(rr); seen_p.add(pr)
        if rr not in r_idx or pr not in p_idx:
            raise ValueError(f"Mapping reference absent from parsed PDB: {rr!r} -> {pr!r}")
        if r_el[rr] != p_el[pr]:
            raise ValueError(f"Element mismatch at mapped pair: {rr!r} -> {pr!r}")
        particle_index = r_idx[rr]
        mass = system.getParticleMass(particle_index).value_in_unit(unit.dalton)
        masses[f"{r_el[rr]}:{mass:.8f}"] += 1
        records.append({"R": list(rr), "P": list(pr), "element": r_el[rr],
                        "R_particle_index": particle_index, "R_mass_dalton": mass})
    if seen_r != set(r_idx) or seen_p != set(p_idx):
        raise ValueError("Mapping is not a complete bijection over parsed R/P PDB atom references")
    payload = {
        "status": "reference_only_for_future_P_mass_audit",
        "source_R_system_xml": str(ROOT / "mhetase_paper_amber_R_system.xml"),
        "source_R_pdb": str(ROOT / "mhetase_paper_amber_R.pdb"),
        "source_P_candidate_pdb": str(ROOT / "mhetase_product_geometry_candidate.pdb"),
        "source_atom_mapping": str(ROOT / "mhetase_full_atom_mapping.json.gz"),
        "openmm_version": openmm.__version__,
        "atom_count": len(records),
        "R_constraint_count": system.getNumConstraints(),
        "mass_histogram_by_element_and_value_dalton": dict(sorted(masses.items())),
        "mapping_semantics": "Each record maps a P reference to its corresponding R particle mass. Compare P XML mass at P_particle_index(ref) to R_mass_dalton; do not compare to OpenMM element-table masses or assume R/P indices match.",
        "records": records,
    }
    with gzip.open(OUT, "wt", encoding="utf-8") as handle:
        json.dump(payload, handle, separators=(",", ":"))
    print(f"PASS: exact OpenMM PDBFile parsing and complete unique atom map: {len(records)} R/P atom references; elements match")
    print(f"PASS: wrote {len(records)} mapped R particle masses to {OUT}")
    print("Mass histogram:", dict(sorted(masses.items())))
    print("No Context was created; no forces were evaluated.")


if __name__ == "__main__":
    main()
