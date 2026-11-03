"""Static mapped R/P particle audit for eventual OpenMM state XMLs.

This script deserializes OpenMM System XMLs and parses PDBs, but creates no
Context and evaluates no forces. It intentionally exits with a clear error
until the product-state System XML exists.
"""
from __future__ import annotations

import gzip
import json
import sys
from collections import Counter
from pathlib import Path

import openmm
from openmm import XmlSerializer, app, unit

ROOT = Path(__file__).resolve().parents[1]
PKG = Path(__file__).resolve().parent
R_PDB = ROOT / "mhetase_paper_amber_R.pdb"
P_PDB = ROOT / "mhetase_product_geometry_candidate.pdb"
R_XML = ROOT / "mhetase_paper_amber_R_system.xml"
P_XML = ROOT / "mhetase_product_geometry_candidate_system.xml"
MASS_REFERENCE = PKG / "r_mapped_particle_mass_reference.json.gz"
MAP_FILE = ROOT / "mhetase_full_atom_mapping.json.gz"
MASS_TOL_DA = 1e-6
CONSTRAINT_TOL_NM = 1e-8


def load_state_pdb(path: Path, state: str):
    pdb = app.PDBFile(str(path))
    refs, elements = {}, {}
    for index, atom in enumerate(pdb.topology.atoms()):
        ref = (state, str(atom.residue.chain.id), int(atom.residue.id), atom.name.strip())
        if ref in refs:
            raise ValueError(f"Duplicate {state} AtomReference {ref!r}")
        refs[ref] = index
        elements[ref] = atom.element.symbol if atom.element else None
    return pdb, refs, elements


def load_system(path: Path):
    if not path.is_file():
        raise FileNotFoundError(
            f"Required state System is missing: {path}\n"
            "The P state is currently geometry-only. Build and audit the product OpenMM System before this check can pass."
        )
    return XmlSerializer.deserialize(path.read_text(encoding="utf-8"))


def constraint_map(system, index_to_ref, to_r_reference):
    found = {}
    for i in range(system.getNumConstraints()):
        a, b, distance = system.getConstraintParameters(i)
        ra, rb = to_r_reference[index_to_ref[int(a)]], to_r_reference[index_to_ref[int(b)]]
        pair = tuple(sorted((ra, rb)))
        value_nm = distance.value_in_unit(unit.nanometer)
        if pair in found:
            raise ValueError(f"Duplicate constraint for mapped pair {pair!r}")
        found[pair] = value_nm
    return found


def force_inventory(system):
    return Counter(type(system.getForce(i)).__name__ for i in range(system.getNumForces()))


def main() -> int:
    for required in (R_PDB, P_PDB, R_XML, MASS_REFERENCE, MAP_FILE):
        if not required.is_file():
            print(f"FAIL: required audited input missing: {required}", file=sys.stderr)
            return 2
    if not P_XML.is_file():
        print(
            "NOT READY: product-state OpenMM System XML is absent.\n"
            f"Expected: {P_XML}\n"
            "The candidate PDB and SDFs do not constitute a parameterized P System.",
            file=sys.stderr,
        )
        return 2

    r_pdb, r_refs, r_elements = load_state_pdb(R_PDB, "R")
    p_pdb, p_refs, p_elements = load_state_pdb(P_PDB, "P")
    r_system, p_system = load_system(R_XML), load_system(P_XML)
    map_payload = json.loads(gzip.open(MAP_FILE, "rt", encoding="utf-8").read())
    mass_payload = json.loads(gzip.open(MASS_REFERENCE, "rt", encoding="utf-8").read())
    if mass_payload.get("status") != "reference_only_for_future_P_mass_audit":
        raise ValueError("R mass reference has unexpected status")
    pairs = [(tuple(a), tuple(b)) for a, b in map_payload["pairs"]]
    if len(pairs) != 73608 or len(mass_payload["records"]) != 73608:
        raise ValueError("Expected exactly 73,608 full-system mapping and mass-reference records")
    if r_system.getNumParticles() != len(r_refs) or p_system.getNumParticles() != len(p_refs):
        raise ValueError("System particle count does not match its own PDB topology")

    r_to_p, p_to_r = {}, {}
    for rr, pr in pairs:
        if rr in r_to_p or pr in p_to_r:
            raise ValueError(f"Map is not bijective at {rr!r} -> {pr!r}")
        if rr not in r_refs or pr not in p_refs:
            raise ValueError(f"Mapped reference missing from parsed PDB: {rr!r} -> {pr!r}")
        if r_elements[rr] != p_elements[pr]:
            raise ValueError(f"Mapped element mismatch: {rr!r} -> {pr!r}")
        r_to_p[rr], p_to_r[pr] = pr, rr
    if set(r_to_p) != set(r_refs) or set(p_to_r) != set(p_refs):
        raise ValueError("Full atom map does not cover both parsed PDB topologies")

    ref_masses_p = {tuple(rec["P"]): float(rec["R_mass_dalton"]) for rec in mass_payload["records"]}
    ref_masses_r = {tuple(rec["R"]): float(rec["R_mass_dalton"]) for rec in mass_payload["records"]}
    if len(ref_masses_p) != 73608 or set(ref_masses_p) != set(p_refs) or set(ref_masses_r) != set(r_refs):
        raise ValueError("Stored R mass reference does not cover every parsed P reference")
    r_mass_errors, p_mass_errors = [], []
    for ref, index in r_refs.items():
        expected = ref_masses_r[ref]
        actual = r_system.getParticleMass(index).value_in_unit(unit.dalton)
        if abs(actual - expected) > MASS_TOL_DA:
            r_mass_errors.append((ref, actual, expected))
    for ref, index in p_refs.items():
        actual = p_system.getParticleMass(index).value_in_unit(unit.dalton)
        expected = ref_masses_p[ref]
        if abs(actual - expected) > MASS_TOL_DA:
            p_mass_errors.append((ref, actual, expected))
    if r_mass_errors or p_mass_errors:
        print(f"FAIL: R mass mismatches={len(r_mass_errors)}; P mapped mass mismatches={len(p_mass_errors)}")
        for issue in (r_mass_errors + p_mass_errors)[:20]:
            print(" ", issue)
        return 1

    r_index_to_ref = {i: ref for ref, i in r_refs.items()}
    p_index_to_ref = {i: ref for ref, i in p_refs.items()}
    r_to_r = {ref: ref for ref in r_refs}
    p_to_r_ref = {pref: rref for rref, pref in pairs}
    r_constraints = constraint_map(r_system, r_index_to_ref, r_to_r)
    p_constraints = constraint_map(p_system, p_index_to_ref, p_to_r_ref)
    if set(r_constraints) != set(p_constraints):
        raise ValueError(
            f"Mapped constraint pair sets differ: R={len(r_constraints)}, P={len(p_constraints)}. "
            "Review state-specific constraint changes explicitly before proceeding."
        )
    constraint_deltas = [
        (pair, r_constraints[pair], p_constraints[pair])
        for pair in r_constraints
        if abs(r_constraints[pair] - p_constraints[pair]) > CONSTRAINT_TOL_NM
    ]
    if constraint_deltas:
        raise ValueError(f"Mapped constraint lengths differ: {constraint_deltas[:20]!r}")

    print("PASS: OpenMM", openmm.__version__, "parsed both PDBs and deserialized both System XMLs")
    print("PASS: 73,608 mapped references are bijective, present, and element-consistent")
    print(f"PASS: every P particle mass matches its mapped R mass within {MASS_TOL_DA:g} Da")
    print(f"PASS: mapped constraints agree ({len(r_constraints)} constraints; no index-order assumption)")
    print("R force inventory:", dict(force_inventory(r_system)))
    print("P force inventory:", dict(force_inventory(p_system)))
    print("LIMIT: XML particles have no atom names; provenance must show each System was built in its own PDB topology order. Equal-mass atom swaps cannot be detected from XML masses alone.")
    print("LIMIT: this does not validate force parameters, charge totals, bonded terms, exclusions, EVB terms, or mechanism fidelity.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
