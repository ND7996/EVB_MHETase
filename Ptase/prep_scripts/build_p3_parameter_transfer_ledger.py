"""Build a static P3 R-parameter to P-atom transfer ledger.

This is an audit/handoff artifact only. It does not assign product-state
parameters, create an OpenMM System, or evaluate energies.
"""
from __future__ import annotations

import gzip
import json
import os
import sys
from pathlib import Path

from openmm.app import PDBFile

ROOT = Path(r"D:\MHETase")
PKG = ROOT / "mhetase_openmm_inputs"
P3 = ROOT / "P3_MHETase"
SRC = Path(os.environ.get("EVBOPENMM_SRC", r"D:\EVBOpenMM\src")).resolve()
R_PDB = ROOT / "mhetase_P3_reactant_endpoint.pdb"
P_PDB = ROOT / "mhetase_P3_product_endpoint_candidate.pdb"
FFLD = P3 / "SMT_param.log"
MAP = ROOT / "mhetase_P3_R_to_P_mapping.json.gz"
JSON_OUT = PKG / "p3_parameter_transfer_ledger.json"
MD_OUT = PKG / "p3_parameter_transfer_ledger.md"


def atom_refs(topology, state):
    refs = {}
    for atom in topology.atoms():
        ref = (state, str(atom.residue.chain.id), str(atom.residue.id), atom.name.strip())
        if ref in refs:
            raise ValueError(f"Duplicate atom reference: {ref}")
        refs[ref] = atom
    return refs


def main():
    package_init = (SRC / "evbopenmm" / "__init__.py").resolve()
    if not package_init.is_file():
        raise FileNotFoundError(f"EVBOpenMM source checkout not found: {SRC}")
    sys.path.insert(0, str(SRC))
    import evbopenmm
    if Path(evbopenmm.__file__).resolve() != package_init:
        raise ImportError(f"Wrong EVBOpenMM import: {evbopenmm.__file__}")
    from evbopenmm.parameterizer.opls import parse_ffld

    r = PDBFile(str(R_PDB))
    p = PDBFile(str(P_PDB))
    r_atoms = atom_refs(r.topology, "R")
    p_atoms = atom_refs(p.topology, "P")
    if len(r_atoms) != 8091 or len(p_atoms) != 8091:
        raise ValueError(f"Expected 8,091 atoms in each PDB; got R={len(r_atoms)}, P={len(p_atoms)}")
    with gzip.open(MAP, "rt", encoding="utf-8") as fh:
        raw_map = json.load(fh).get("pairs")
    if not isinstance(raw_map, list) or len(raw_map) != 8091:
        raise ValueError("Expected complete 8,091-row P3 atom map")
    mapping, mapped_targets = {}, set()
    for left, right in raw_map:
        a = (str(left[0]), str(left[1]), str(left[2]), str(left[3]).strip())
        b = (str(right[0]), str(right[1]), str(right[2]), str(right[3]).strip())
        if a in mapping or b in mapped_targets:
            raise ValueError(f"Non-bijective map entry: {a} -> {b}")
        mapping[a] = b
        mapped_targets.add(b)
    if set(mapping) != set(r_atoms) or mapped_targets != set(p_atoms):
        raise ValueError("Atom map does not exactly cover the P3 R/P PDB inventories")
    for a, b in mapping.items():
        if r_atoms[a].element.symbol != p_atoms[b].element.symbol:
            raise ValueError(f"Mapped elements differ: {a} -> {b}")

    ff = parse_ffld(FFLD)
    if len(ff.atoms) != len(r_atoms):
        raise ValueError(f"FFLD/PDB count mismatch: {len(ff.atoms)} vs {len(r_atoms)}")
    r_by_index = {int(atom.index): atom for atom in r.topology.atoms()}
    ff_by_r_ref = {}
    for i, ff_atom in enumerate(ff.atoms):
        pdb_atom = r_by_index[i]
        ref = ("R", str(pdb_atom.residue.chain.id), str(pdb_atom.residue.id), pdb_atom.name.strip())
        ff_by_r_ref[ref] = ff_atom

    changed_p = {
        ref for ref, atom in p_atoms.items()
        if atom.residue.name == "TPA" or (atom.residue.name == "SER" and str(atom.residue.id) == "183")
    }
    if len(changed_p) != 28:
        raise ValueError(f"Expected product TPA17 + SER183(11) = 28 atoms, found {len(changed_p)}")
    p_to_r = {p_ref: r_ref for r_ref, p_ref in mapping.items()}
    ledger = []
    for p_ref, p_atom in sorted(p_atoms.items(), key=lambda item: item[1].index):
        r_ref = p_to_r[p_ref]
        ff_atom = ff_by_r_ref[r_ref]
        changed = p_ref in changed_p
        ledger.append({
            "P_reference": list(p_ref),
            "P_particle_index": int(p_atom.index),
            "R_reference": list(r_ref),
            "R_particle_index": int(r_atoms[r_ref].index),
            "element": p_atom.element.symbol,
            "R_ffld_atom_name": ff_atom.name,
            "R_ffld_type_id": ff_atom.opls_type,
            "R_ffld_vdw_symbol": ff_atom.vdw_symbol,
            "R_charge_e": ff_atom.charge,
            "R_sigma_angstrom": ff_atom.sigma,
            "R_epsilon_kcal_mol": ff_atom.epsilon,
            "P_parameter_action": "reparameterize_product_chemistry" if changed else "reuse_candidate_if_local_environment_and_source_match",
            "limitation": "R values are not validated product parameters" if changed else "reuse still requires full bonded/nonbonded/exclusion and force-field-source audit",
        })

    totals = {
        "R_ffld_charge_sum_e": sum(a.charge for a in ff.atoms),
        "P_rows": len(ledger),
        "product_fragment_rows_to_reparameterize": sum(x["P_parameter_action"] == "reparameterize_product_chemistry" for x in ledger),
        "unchanged_environment_reuse_candidates": sum(x["P_parameter_action"] != "reparameterize_product_chemistry" for x in ledger),
    }
    result = {
        "schema": "p3_parameter_transfer_ledger_v1",
        "scope": "static atom correspondence and R FFLD parameter inventory for P-state construction planning",
        "source_checkout": str(SRC),
    "sources": {"R_pdb": str(R_PDB), "original_P3_FFLD_source_structure": str(P3 / "initial_structure.pdb"), "P_candidate_pdb": str(P_PDB), "R_ffld_log": str(FFLD), "atom_map": str(MAP)},
        "source_force_field_label": "FFLD 4.1.0 / OPLSAA; exact source compatibility remains unresolved",
        "mapping_audit": {"R_atoms": len(r_atoms), "P_atoms": len(p_atoms), "map_rows": len(mapping), "bijective": True, "mapped_element_mismatches": 0},
        "counts": totals,
        "parameter_transfer_policy": {
            "unchanged_environment": "R charges/LJ are candidate reuse values only; reuse requires matched force-field provenance and complete term/exclusion audits.",
            "P_TPA_and_SER183": "All 28 product-fragment atoms require product-state parameter assignment/review; R values are listed only as mapped references.",
            "not_included": "This atom ledger does not provide product bonded terms, 1-4 exceptions, solvent, periodic box, OpenMM Systems, or EVB fit values."
        },
        "atoms": ledger,
    }
    JSON_OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    summary = [
        "# P3 R-to-P parameter transfer ledger",
        "",
        "Static atom-map and reactant FFLD inventory for constructing the P3 product-state System.",
        "",
        f"- R/P atoms and map rows: {len(r_atoms)} / {len(p_atoms)} / {len(mapping)}; one-to-one element-preserving map: yes",
        f"- P product atoms requiring product-chemistry parameterization: {totals['product_fragment_rows_to_reparameterize']} (TPA 17 + SER183 11)",
        f"- Other mapped atoms marked reuse candidates, conditional on local-term and source compatibility audit: {totals['unchanged_environment_reuse_candidates']}",
        f"- R FFLD total charge: {totals['R_ffld_charge_sum_e']:.6f} e (not a P-state charge check)",
        "",
        "The JSON contains one row per P atom and its mapped R/FFLD value. R values for product TPA/SER atoms are comparison references, not product assignments. Candidate reuse outside the product fragment is conditional on matching force-field provenance and a complete audit of bonded terms, exceptions, exclusions, solvent and particle order.",
        "",
        "No product parameters, OpenMM System, Context, or energies were generated.",
    ]
    MD_OUT.write_text("\n".join(summary) + "\n", encoding="utf-8")
    print(json.dumps({"status": "static_parameter_transfer_ledger_written", "counts": totals,
                      "json": str(JSON_OUT), "markdown": str(MD_OUT)}, indent=2))


if __name__ == "__main__":
    main()
