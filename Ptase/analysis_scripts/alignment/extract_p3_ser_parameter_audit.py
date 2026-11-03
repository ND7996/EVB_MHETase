"""Extract P3 FFLD standard-Ser parameters for product-state assembly planning.

Static data audit only: this reads the P3 PDB/FFLD files and writes atom,
within-residue, and peptide-boundary parameter inventories. It does not build
or evaluate an OpenMM System and does not invent product-state parameters.
"""
from __future__ import annotations

import json
import os
import re
import sys
from collections import Counter
from pathlib import Path

from openmm.app import PDBFile

ROOT = Path(r"D:\MHETase")
P3 = ROOT / "P3_MHETase"
PACKAGE = ROOT / "mhetase_openmm_inputs"
R_PDB = P3 / "initial_structure.pdb"
FFLD_LOG = P3 / "SMT_param.log"
P_PDB = ROOT / "mhetase_P3_product_endpoint_candidate.pdb"
JSON_OUT = PACKAGE / "p3_standard_ser_parameter_audit.json"
MD_OUT = PACKAGE / "p3_standard_ser_parameter_audit.md"


def import_ffld_parser():
    source = Path(os.environ.get("EVBOPENMM_SRC", r"D:\EVBOpenMM\src")).resolve()
    package_init = (source / "evbopenmm" / "__init__.py").resolve()
    if not package_init.is_file():
        raise ImportError(f"EVBOpenMM source checkout not found: {source}")
    sys.path[:] = [entry for entry in sys.path if Path(entry or ".").resolve() != source]
    sys.path.insert(0, str(source))
    import evbopenmm

    if Path(evbopenmm.__file__).resolve() != package_init:
        raise ImportError(
            f"Imported EVBOpenMM from {evbopenmm.__file__}, expected {package_init}."
        )
    from evbopenmm.parameterizer.opls import parse_ffld

    return parse_ffld, str(package_init)


def _residue_label(atom):
    residue = atom.residue
    return (str(residue.chain.id), str(residue.id), str(residue.name))


def _atom_reference(atom):
    chain, resid, resname = _residue_label(atom)
    return f"{chain}:{resname}{resid}:{atom.name.strip()}"


def _numeric_signature(row, count):
    return tuple(round(float(x), 8) for x in row[count:])


def _canonical_atom_names(names, reversible):
    names = tuple(names)
    if reversible:
        return min(names, names[::-1])
    return names


def _build_term_inventory(ff, atoms, selected_indices, index_by_ffld_name):
    specifications = (
        ("bonds", ff.stretch, 2, True),
        ("angles", ff.bending, 3, True),
        ("propers", ff.proper, 4, True),
        ("impropers", ff.improper, 4, False),
    )
    internal = {}
    crossing = {}
    signatures = {}
    for label, rows, n_atoms, reversible in specifications:
        in_rows, cross_rows, sig_rows = [], [], []
        for row in rows:
            indices = tuple(index_by_ffld_name[name] for name in row[:n_atoms])
            overlap = set(indices) & selected_indices
            if not overlap:
                continue
            atom_names = tuple(atoms[i].name.strip() for i in indices)
            numeric = _numeric_signature(row, n_atoms)
            if set(indices).issubset(selected_indices):
                canonical = _canonical_atom_names(atom_names, reversible)
                sig_rows.append((canonical, numeric))
                in_rows.append({
                    "atoms": [_atom_reference(atoms[i]) for i in indices],
                    "ffld_parameters": list(numeric),
                })
            else:
                cross_rows.append({
                    "atoms": [_atom_reference(atoms[i]) for i in indices],
                    "ffld_parameters": list(numeric),
                    "outside_residues": sorted({
                        ":".join(_residue_label(atoms[i]))
                        for i in indices if i not in selected_indices
                    }),
                })
        internal[label] = in_rows
        crossing[label] = cross_rows
        signatures[label] = tuple(sorted(sig_rows, key=repr))
    return internal, crossing, signatures


def main():
    parse_ffld, source_path = import_ffld_parser()
    pdb = PDBFile(str(R_PDB))
    ff = parse_ffld(FFLD_LOG)
    atoms = list(pdb.topology.atoms())
    if len(atoms) != len(ff.atoms):
        raise ValueError(f"PDB/FFLD atom count mismatch: {len(atoms)} != {len(ff.atoms)}")
    ff_names = ff.index_of()
    if len(ff_names) != len(ff.atoms):
        raise ValueError("FFLD atom names are not a one-to-one index map")
    if any(
        (atom.element.symbol if atom.element else "").upper() != row.vdw_symbol[:1].upper()
        for atom, row in zip(atoms, ff.atoms)
    ):
        raise ValueError("PDB/FFLD element order mismatch; refusing parameter extraction")

    ser_residues = [r for r in pdb.topology.residues() if r.name == "SER"]
    if len(ser_residues) < 2:
        raise ValueError(f"Expected multiple canonical Ser residues, found {len(ser_residues)}")

    per_ser = []
    signature_keys = []
    atom_parameter_signatures = []
    term_profile_signatures = []
    for residue in ser_residues:
        residue_atoms = list(residue.atoms())
        residue_indices = {atom.index for atom in residue_atoms}
        atom_by_name = {atom.name.strip(): atom for atom in residue_atoms}
        if len(atom_by_name) != len(residue_atoms):
            raise ValueError(f"Duplicate atom names in SER {residue.id}")
        internal, crossing, signatures = _build_term_inventory(
            ff, atoms, residue_indices, ff_names
        )
        atom_signature = tuple(sorted(
            (name,
             ff.atoms[atom_by_name[name].index].vdw_symbol,
             round(float(ff.atoms[atom_by_name[name].index].charge), 8),
             round(float(ff.atoms[atom_by_name[name].index].sigma), 8),
             round(float(ff.atoms[atom_by_name[name].index].epsilon), 8))
            for name in atom_by_name
        ))
        term_profile = tuple((label, signatures[label]) for label in sorted(signatures))
        atom_parameter_signatures.append(atom_signature)
        term_profile_signatures.append(term_profile)
        per_ser.append({
            "reference": {"chain": str(residue.chain.id), "residue_id": str(residue.id)},
            "atom_names": sorted(atom_by_name),
            "charge_sum_e": round(sum(ff.atoms[a.index].charge for a in residue_atoms), 8),
            "internal_term_counts": {key: len(value) for key, value in internal.items()},
            "boundary_term_counts": {key: len(value) for key, value in crossing.items()},
            "atom_parameter_signature": atom_signature,
            "term_profile_signature": term_profile,
        })

    # Use SER42, whose actual peptide neighbors were checked as ALA41 and ALA43.
    # Its cross-residue terms are an inventory, not presumed transferable.
    chosen_matches = [r for r in ser_residues if str(r.id) == "42"]
    if len(chosen_matches) != 1:
        raise ValueError(f"Expected exactly one standard SER42 template, found {len(chosen_matches)}")
    chosen = chosen_matches[0]
    residue_by_index = {r.index: r for r in pdb.topology.residues()}
    neighbors = [residue_by_index.get(chosen.index - 1), residue_by_index.get(chosen.index + 1)]
    if [r.name if r else None for r in neighbors] != ["ALA", "ALA"]:
        raise ValueError("SER42 neighbor check failed; expected ALA41 and ALA43")
    chosen_indices = {atom.index for atom in chosen.atoms()}
    internal, crossing, _ = _build_term_inventory(ff, atoms, chosen_indices, ff_names)
    chosen_atoms = list(chosen.atoms())
    atom_parameters = []
    for atom in chosen_atoms:
        row = ff.atoms[atom.index]
        atom_parameters.append({
            "atom": _atom_reference(atom),
            "element": atom.element.symbol,
            "ffld_type_id": getattr(row, "type_id", None),
            "ffld_vdw_symbol": row.vdw_symbol,
            "charge_e": row.charge,
            "sigma_angstrom": row.sigma,
            "epsilon_kcal_mol": row.epsilon,
        })

    product_pdb = PDBFile(str(P_PDB))
    product_ser = [r for r in product_pdb.topology.residues()
                   if r.name == "SER" and str(r.id) == "183"]
    if len(product_ser) != 1:
        raise ValueError(f"Expected one product SER 183, found {len(product_ser)}")
    product_ser_names = sorted(atom.name.strip() for atom in product_ser[0].atoms())
    template_names = sorted(atom.name.strip() for atom in chosen.atoms())

    source_text = FFLD_LOG.read_text(encoding="utf-8", errors="replace")
    version_match = re.search(r"^\s*FFLD_VERSION\s+(\S+)", source_text, re.MULTILINE)
    result = {
        "schema": "p3_standard_ser_parameter_audit_v1",
        "scope": "static extraction of existing R-state FFLD standard-Ser parameters; not a product parameterization",
        "sources": {
            "reactant_pdb": str(R_PDB),
            "ffld_log": str(FFLD_LOG),
            "product_pdb_for_atom_inventory": str(P_PDB),
            "ffld_version_declared": version_match.group(1) if version_match else None,
            "ffld_force_field_label": "OPLSAA",
            "evbopenmm_parser": source_path,
        },
        "mapping_checks": {
            "R_pdb_atom_count": len(atoms),
            "FFLD_atom_count": len(ff.atoms),
            "element_order_match": True,
            "standard_SER_residue_count": len(ser_residues),
            "product_SER183_atom_names": product_ser_names,
            "template_SER_atom_names": template_names,
            "product_SER_matches_standard_atom_inventory": product_ser_names == template_names,
        },
        "template_consistency": {
            "distinct_standard_SER_atom_parameter_signatures": len(set(atom_parameter_signatures)),
            "distinct_standard_SER_internal_term_signatures": len(set(term_profile_signatures)),
            "all_standard_SER_atom_parameters_identical": len(set(atom_parameter_signatures)) == 1,
            "all_standard_SER_internal_terms_identical": len(set(term_profile_signatures)) == 1,
            "charge_sums_e": dict(Counter(str(round(float(x[0]), 8)) for x in
                [(sum(ff.atoms[a.index].charge for a in r.atoms()),) for r in ser_residues])),
            "residue_profiles": [{
                "reference": x["reference"],
                "charge_sum_e": x["charge_sum_e"],
                "internal_term_counts": x["internal_term_counts"],
                "boundary_term_counts": x["boundary_term_counts"],
            } for x in per_ser],
        },
        "detailed_template": {
            "reference": {"chain": str(chosen.chain.id), "residue_id": str(chosen.id), "residue_name": chosen.name},
            "atom_parameters": atom_parameters,
            "internal_terms": internal,
            "boundary_terms": crossing,
        },
        "limitations": [
            "These are existing R-state canonical-Ser terms only; no product charges or product TPA terms are derived.",
            "Boundary terms are from the selected standard Ser's actual neighbors and must be matched by atom type/connectivity before reuse at CYS182-SER183-GLU184.",
            "The full R FFLD source and the separate disulfide patch are not yet reconciled into a production force-field route.",
            "No OpenMM System, Context, energy, minimization, MD, or FEP was created or run.",
        ],
    }
    JSON_OUT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    summary = [
        "# P3 standard Ser parameter audit",
        "",
        f"- FFLD source: version {result['sources']['ffld_version_declared']} / OPLSAA",
        f"- Canonical Ser residues inspected: {len(ser_residues)}",
        f"- Product SER183 atom inventory matches standard Ser: {result['mapping_checks']['product_SER_matches_standard_atom_inventory']}",
        f"- Identical atom parameter signatures across standard Ser residues: {result['template_consistency']['all_standard_SER_atom_parameters_identical']}",
        f"- Identical internal bonded-term signatures across standard Ser residues: {result['template_consistency']['all_standard_SER_internal_terms_identical']}",
        f"- Detailed template: chain {chosen.chain.id!r}, SER {chosen.id}",
        "",
        "This is a static extraction of existing reactant FFLD data. It does not parameterize product TPA or prove that the selected peptide-boundary terms transfer to CYS182-SER183-GLU184. See the JSON for atom-by-atom terms and boundary records.",
        "",
        "No OpenMM System or simulation was built.",
    ]
    MD_OUT.write_text("\n".join(summary) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": "static_ser_template_extracted",
        "standard_SER_count": len(ser_residues),
        "product_SER_atom_inventory_matches": result["mapping_checks"]["product_SER_matches_standard_atom_inventory"],
        "all_SER_atom_parameters_identical": result["template_consistency"]["all_standard_SER_atom_parameters_identical"],
        "all_SER_internal_terms_identical": result["template_consistency"]["all_standard_SER_internal_terms_identical"],
        "json": str(JSON_OUT), "markdown": str(MD_OUT),
    }, indent=2))


if __name__ == "__main__":
    main()

