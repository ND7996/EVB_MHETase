"""Extract all P3 reactant FFLD bonded records touching the mapped product fragment.

Static term inventory only. Records are reactant-state references, not P-state
parameters; FFLD has no explicit OPLS 1-4 exception block in this report.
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
SRC = Path(os.environ.get("EVBOPENMM_SRC", r"D:\EVBOpenMM\src")).resolve()
R_PDB = ROOT / "mhetase_P3_reactant_endpoint.pdb"
P_PDB = ROOT / "mhetase_P3_product_endpoint_candidate.pdb"
FFLD = ROOT / "P3_MHETase" / "SMT_param.log"
MAP = ROOT / "mhetase_P3_R_to_P_mapping.json.gz"
JSON_OUT = PKG / "p3_reactive_region_ffld_term_audit.json"
MD_OUT = PKG / "p3_reactive_region_ffld_term_audit.md"


def refs_by_index(topology, state):
    atoms = list(topology.atoms())
    refs = {}
    for atom in atoms:
        ref = (state, str(atom.residue.chain.id), str(atom.residue.id), atom.name.strip())
        if ref in refs:
            raise ValueError(f"Duplicate {state} atom reference {ref}")
        refs[ref] = atom
    return atoms, refs


def main():
    package_init = (SRC / "evbopenmm" / "__init__.py").resolve()
    if not package_init.is_file():
        raise FileNotFoundError(f"EVBOpenMM checkout not found: {SRC}")
    sys.path.insert(0, str(SRC))
    import evbopenmm
    if Path(evbopenmm.__file__).resolve() != package_init:
        raise ImportError(f"EVBOpenMM import resolved outside checkout: {evbopenmm.__file__}")
    from evbopenmm.parameterizer.opls import parse_ffld

    r = PDBFile(str(R_PDB))
    p = PDBFile(str(P_PDB))
    r_atoms, r_refs = refs_by_index(r.topology, "R")
    _, p_refs = refs_by_index(p.topology, "P")
    ff = parse_ffld(FFLD)
    if len(r_atoms) != 8091 or len(ff.atoms) != len(r_atoms):
        raise ValueError("Expected 8,091 ordered R PDB/FFLD atoms")
    for i, atom in enumerate(r_atoms):
        if atom.element is None or ff.atoms[i].vdw_symbol[:1].upper() != atom.element.symbol.upper():
            raise ValueError(f"R PDB/FFLD element-order mismatch at particle {i}")
    ff_name_to_index = ff.index_of()
    if len(ff_name_to_index) != len(ff.atoms):
        raise ValueError("FFLD atom names are not unique; term indices would be ambiguous")

    with gzip.open(MAP, "rt", encoding="utf-8") as handle:
        map_pairs = json.load(handle).get("pairs")
    if not isinstance(map_pairs, list) or len(map_pairs) != len(r_atoms):
        raise ValueError("P3 atom map is incomplete")
    p_to_r = {}
    for left, right in map_pairs:
        r_ref = (str(left[0]), str(left[1]), str(left[2]), str(left[3]).strip())
        p_ref = (str(right[0]), str(right[1]), str(right[2]), str(right[3]).strip())
        if p_ref in p_to_r:
            raise ValueError(f"Duplicate product map reference: {p_ref}")
        p_to_r[p_ref] = r_ref
    product_refs = {
        ref for ref, atom in p_refs.items()
        if atom.residue.name == "TPA" or (atom.residue.name == "SER" and str(atom.residue.id) == "183")
    }
    if len(product_refs) != 28:
        raise ValueError(f"Expected 28 product TPA/SER atoms, found {len(product_refs)}")
    r_indices = {ref: atom.index for ref, atom in r_refs.items()}
    target_ff_indices = set()
    for p_ref in product_refs:
        r_ref = p_to_r.get(p_ref)
        if r_ref is None or r_ref not in r_indices:
            raise ValueError(f"No mapped R reference for product atom {p_ref}")
        target_ff_indices.add(r_indices[r_ref])

    def term_records(term_kind, rows):
        out = []
        for row_number, row in enumerate(rows, 1):
            n_atoms = {"bond": 2, "angle": 3, "proper": 4, "improper": 4}[term_kind]
            names = row[:n_atoms]
            try:
                indices = [ff_name_to_index[name] for name in names]
            except KeyError as exc:
                raise ValueError(f"Unknown FFLD atom name in {term_kind}: {exc}") from exc
            index_set = set(indices)
            if not index_set.intersection(target_ff_indices):
                continue
            atom_refs = []
            for index, name in zip(indices, names):
                atom = r_atoms[index]
                atom_refs.append({
                    "ffld_atom_name": name,
                    "R_particle_index": index,
                    "R_reference": ["R", str(atom.residue.chain.id), str(atom.residue.id), atom.name.strip()],
                    "R_residue_name": atom.residue.name,
                })
            out.append({
                "source_row": row_number,
                "atoms": atom_refs,
                "parameters_ffld_native_units": list(row[n_atoms:]),
                "fragment_scope": "internal_to_TPA_plus_SER183" if index_set.issubset(target_ff_indices) else "crosses_product_fragment_boundary",
            })
        return out

    terms = {
        "bonds": term_records("bond", ff.stretch),
        "angles": term_records("angle", ff.bending),
        "propers": term_records("proper", ff.proper),
        "impropers": term_records("improper", ff.improper),
    }
    counts = {
        kind: {
            "touching_product_fragment": len(records),
            "internal_to_product_fragment": sum(x["fragment_scope"] == "internal_to_TPA_plus_SER183" for x in records),
            "cross_boundary": sum(x["fragment_scope"] == "crosses_product_fragment_boundary" for x in records),
        }
        for kind, records in terms.items()
    }
    result = {
        "schema": "p3_reactive_region_ffld_term_audit_v1",
        "scope": "reactant FFLD bond/angle/torsion inventory touching atoms that become product TPA plus SER183",
        "source_checkout": str(SRC),
        "sources": {"R_endpoint_pdb": str(R_PDB), "P_candidate_pdb": str(P_PDB), "FFLD_log": str(FFLD), "R_to_P_map": str(MAP)},
        "force_field_label": "FFLD 4.1.0 / OPLSAA; exact source compatibility with the CYX patch and EVBOpenMM OPLS-AA/M remains unresolved",
        "mapped_product_fragment_atom_count": len(product_refs),
        "R_atom_order_element_check": "pass",
        "term_counts": counts,
        "terms": terms,
        "limitations": [
            "Every value is from the R FFLD log and is an inventory, not a P-state assignment.",
            "FFLD-versus-PDB topology differences, the disulfide/CYS patch, and modified-SMT bond graph must be reconciled separately.",
            "This report does not generate OPLS 1-4 exceptions, OpenMM Systems, or missing product parameters.",
            "Cross-boundary terms must be rebuilt/matched using product connectivity and compatible force-field provenance.",
        ],
    }
    JSON_OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    lines = [
        "# P3 reactive-fragment R FFLD term audit",
        "",
        "Counts of reactant FFLD bonded records that touch one or more mapped product TPA/SER183 atoms. These are R-state references only.",
        "",
        "| Term class | Touching product fragment | Internal to TPA+SER | Crosses fragment boundary |",
        "|---|---:|---:|---:|",
    ]
    for kind, label in (("bonds", "Bonds"), ("angles", "Angles"), ("propers", "Proper torsion records"), ("impropers", "Improper records")):
        c = counts[kind]
        lines.append(f"| {label} | {c['touching_product_fragment']} | {c['internal_to_product_fragment']} | {c['cross_boundary']} |")
    lines += [
        "",
        "The JSON contains each record with its atom references and native FFLD parameters. The `crosses_product_fragment_boundary` rows identify terms involving the surrounding protein and therefore needing connectivity/type review when the covalent acyl-Ser fragment becomes free TPA plus Ser.",
        "",
        "Do not copy these records wholesale into P. The R/P force-field lineage, P charge derivation, exclusions/1–4 exceptions, the Cys182–Ser183–Glu184 context, and all FFLD/PDB graph differences remain separate gates. No product parameters, OpenMM System, energy, or simulation was generated.",
    ]
    MD_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps({"status": "static_reactive_region_terms_extracted", "term_counts": counts,
                      "json": str(JSON_OUT), "markdown": str(MD_OUT)}, indent=2))


if __name__ == "__main__":
    main()
