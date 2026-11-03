"""Compare P3 disulfide CYS FFLD records with EVBOpenMM's OPLS CYX data."""
from __future__ import annotations

import ast
import json
import math
import os
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

# Use the authoritative checkout rather than assuming EVBOpenMM was installed
# into the active parameterization environment.
EVB_SRC = Path(os.environ.get("EVBOPENMM_SRC", r"D:\EVBOpenMM\src")).resolve()
if not (EVB_SRC / "evbopenmm" / "__init__.py").is_file():
    raise ImportError(f"EVBOpenMM source checkout not found: {EVB_SRC}")
sys.path.insert(0, str(EVB_SRC))

from openmm import app
from evbopenmm.parameterizer.opls import parse_ffld


ROOT = Path(r"D:\MHETase")
P3 = ROOT / "P3_MHETase"
XML = Path(r"D:\EVBOpenMM\src\evbopenmm\data\opls_aam\opls-aam.xml")
PATCHES = Path(r"D:\EVBOpenMM\src\evbopenmm\data\opls_aam\opls-aam-patches.xml")
TOP = Path(r"D:\EVBOpenMM\src\evbopenmm\data\opls_aam\regenerate\top_opls_aam.inp")
PARAMS = Path(r"D:\EVBOpenMM\src\evbopenmm\data\opls_aam\regenerate\par_opls_aam.inp")
PDB = P3 / "initial_structure.pdb"
FFLD = P3 / "SMT_param.log"
CYX_REFERENCE_JSON = Path(__file__).resolve().parent / "p3_cyx_reference_system.json"


def main() -> None:
    forcefield = ET.parse(XML).getroot()
    types = {entry.get("name"): entry.attrib for entry in forcefield.find("AtomTypes")}
    nonbonded = {entry.get("type"): entry.attrib for entry in forcefield.find("NonbondedForce")}
    patches = ET.parse(PATCHES).getroot()
    residue = next(entry for entry in patches.find("Residues") if entry.get("name") == "CYX")
    cyx_atoms = []
    script_tree = ast.parse(forcefield.find("Script").text or "")
    script_values = {}
    for node in script_tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            if node.targets[0].id in {"typeToClass", "sigma", "epsilon"}:
                script_values[node.targets[0].id] = ast.literal_eval(node.value)
    if set(script_values) != {"typeToClass", "sigma", "epsilon"}:
        raise ValueError(f"Could not recover literal OPLS class/LJ source arrays: {script_values.keys()}")
    for atom in residue.findall("Atom"):
        type_id = atom.get("type")
        class_id = script_values["typeToClass"].get(type_id)
        lj = None if class_id is None else {
            "sigma_nm": script_values["sigma"][class_id * 78 + class_id],
            "epsilon_kj_mol": script_values["epsilon"][class_id * 78 + class_id],
        }
        cyx_atoms.append({
            "atom": atom.get("name"), "xml_type": type_id,
            "xml_class": types[type_id].get("class"),
            "nonbonded": nonbonded[type_id],
            "self_lj_from_opls_source_script": lj,
        })

    pdb = app.PDBFile(str(PDB))
    pdb_atoms = [{
        "name": atom.name, "resname": atom.residue.name,
        "resid": atom.residue.id, "chain": atom.residue.chain.id,
    } for atom in pdb.topology.atoms()]
    parsed = parse_ffld(FFLD)
    if len(pdb_atoms) != len(parsed.atoms):
        raise ValueError(f"PDB/FFLD atom count mismatch: {len(pdb_atoms)} != {len(parsed.atoms)}")

    disulfide_bonds = []
    for bond in pdb.topology.bonds():
        a, b = bond
        if (a.residue.name, a.name, b.residue.name, b.name) not in {
            ("CYS", "SG", "CYS", "SG"), ("CYS", "SG", "CYS", "SG")
        }:
            continue
        i, j = a.index, b.index
        disulfide_bonds.append({
            "residue_pair": [a.residue.id, b.residue.id],
            "ffld_sulfur_i": parsed.atoms[i].__dict__,
            "ffld_sulfur_j": parsed.atoms[j].__dict__,
        })

    cys_rows = []
    disulfide_local_indices: set[int] = set()
    for i, atom in enumerate(pdb_atoms):
        if atom["resname"] == "CYS" and atom["name"] in {
            "N", "H", "HN", "CA", "HA", "CB", "HB1", "HB2", "HB3", "SG", "HG1", "C", "O"
        }:
            cys_rows.append({**atom, "index": i, "ffld": parsed.atoms[i].__dict__})
    disulfide_residues = {r for pair in disulfide_bonds for r in pair["residue_pair"]}
    disulfide_local_indices = {
        i for i, atom in enumerate(pdb_atoms)
        if atom["resname"] == "CYS" and atom["resid"] in disulfide_residues
    }
    atom_index = parsed.index_of()
    relevant_ffld_terms = {
        "stretch": [t for t in parsed.stretch if any(atom_index[a] in disulfide_local_indices for a in t[:2])],
        "bending": [t for t in parsed.bending if any(atom_index[a] in disulfide_local_indices for a in t[:3])],
        "proper": [t for t in parsed.proper if any(atom_index[a] in disulfide_local_indices for a in (t[0], t[1], t[2], t[3]))],
        "improper": [t for t in parsed.improper if any(atom_index[a] in disulfide_local_indices for a in t[:4])],
    }

    reference_comparison = None
    if CYX_REFERENCE_JSON.is_file():
        reference = json.loads(CYX_REFERENCE_JSON.read_text(encoding="utf-8"))
        pdb_index = {(a["chain"], a["resid"], a["name"]): i for i, a in enumerate(pdb_atoms)}
        atom_diffs = []
        for entry in reference["atoms"]:
            chain, resid, source_name = entry["source_atom_reference"]
            idx = pdb_index[(chain, resid, source_name)]
            source = parsed.atoms[idx]
            diff = {
                "residue": f"CYS{resid}", "atom": source_name,
                "ffld_charge_e": source.charge, "cyx_charge_e": entry["charge_e"],
                "delta_charge_e": entry["charge_e"] - source.charge,
                "ffld_sigma_angstrom": source.sigma, "cyx_sigma_angstrom": entry["sigma_nm"] * 10,
                "ffld_epsilon_kcal_mol": source.epsilon, "cyx_epsilon_kcal_mol": entry["epsilon_kj_mol"] / 4.184,
            }
            if abs(diff["delta_charge_e"]) > 1e-8 or abs(diff["ffld_sigma_angstrom"]-diff["cyx_sigma_angstrom"]) > 1e-6 or abs(diff["ffld_epsilon_kcal_mol"]-diff["cyx_epsilon_kcal_mol"]) > 1e-6:
                atom_diffs.append(diff)
        reference_comparison = {
            "reference_particle_count": reference["atom_count"],
            "total_charge_delta_e_over_five_disulfide_pairs": sum(a["delta_charge_e"] for a in atom_diffs),
            "nonidentical_atom_parameters": atom_diffs,
            "limitations": reference["limitations"],
        }
        local_refs = {tuple(entry["source_atom_reference"]) for entry in reference["atoms"]}

        def ordered_key(refs, periodicity=None, phase=None):
            refs = tuple(tuple(x) for x in refs)
            reverse = tuple(reversed(refs))
            seq = min(refs, reverse)
            if periodicity is None:
                return seq
            # OPLS torsion phases are 0 or pi; normalize pi and -pi together.
            phase_class = "pi" if abs(abs(float(phase)) - math.pi) < 1e-6 else "zero"
            return (seq, int(periodicity), phase_class)

        ff_terms = {"bonds": {}, "angles": {}, "torsions": {}}
        for a, b, k, r0 in parsed.stretch:
            ia, ib = atom_index[a], atom_index[b]
            refs = [
                (pdb_atoms[ia]["chain"], pdb_atoms[ia]["resid"], pdb_atoms[ia]["name"]),
                (pdb_atoms[ib]["chain"], pdb_atoms[ib]["resid"], pdb_atoms[ib]["name"]),
            ]
            if all(x in local_refs for x in refs):
                ff_terms["bonds"].setdefault(ordered_key(refs), []).append((r0 * 0.1, k * 836.8))
        for a, b, c, k, theta in parsed.bending:
            refs = [(pdb_atoms[atom_index[x]]["chain"], pdb_atoms[atom_index[x]]["resid"], pdb_atoms[atom_index[x]]["name"]) for x in (a, b, c)]
            if all(x in local_refs for x in refs):
                ff_terms["angles"].setdefault(ordered_key(refs), []).append((math.radians(theta), k * 8.368))
        for a, b, c, d, v1, v2, v3, v4 in parsed.proper:
            refs = [(pdb_atoms[atom_index[x]]["chain"], pdb_atoms[atom_index[x]]["resid"], pdb_atoms[atom_index[x]]["name"]) for x in (a, b, c, d)]
            if all(x in local_refs for x in refs):
                for periodicity, value, phase in ((1, v1, 0.0), (2, v2, math.pi), (3, v3, 0.0), (4, v4, math.pi)):
                    if abs(value) > 1e-12:
                        key = ordered_key(refs, periodicity, phase)
                        ff_terms["torsions"].setdefault(key, []).append((value / 2 * 4.184,))

        source_terms = {"bonds": {}, "angles": {}, "torsions": {}}
        src = reference["bonded_terms_and_exceptions"]
        for term in src["bonds"]:
            source_terms["bonds"].setdefault(ordered_key(term["atoms"]), []).append((term["length_nm"], term["k_kj_mol_nm2"]))
        for term in src["angles"]:
            source_terms["angles"].setdefault(ordered_key(term["atoms"]), []).append((term["theta_rad"], term["k_kj_mol_rad2"]))
        for term in src["torsions"]:
            source_terms["torsions"].setdefault(ordered_key(term["atoms"], term["periodicity"], term["phase_rad"]), []).append((term["k_kj_mol"],))

        term_audit = {}
        for kind in ("bonds", "angles", "torsions"):
            only_source = sorted(set(source_terms[kind]) - set(ff_terms[kind]), key=str)
            only_ffld = sorted(set(ff_terms[kind]) - set(source_terms[kind]), key=str)
            differing = []
            tolerances = {"bonds": (1e-4, 1e-2), "angles": (1e-5, 1e-2), "torsions": (1e-2,)}[kind]
            for key in sorted(set(source_terms[kind]) & set(ff_terms[kind]), key=str):
                source_vals = sorted(source_terms[kind][key])
                ffld_vals = sorted(ff_terms[kind][key])
                if len(source_vals) != len(ffld_vals) or any(
                    len(sv) != len(fv) or any(abs(float(x)-float(y)) > tol for x, y, tol in zip(sv, fv, tolerances))
                    for sv, fv in zip(source_vals, ffld_vals)
                ):
                    differing.append({"atoms_and_mode": key, "cyx_source": source_vals, "ffld": ffld_vals})
            term_audit[kind] = {
                "cyx_term_count": sum(len(v) for v in source_terms[kind].values()),
                "ffld_term_count": sum(len(v) for v in ff_terms[kind].values()),
                "only_in_cyx_source_count": len(only_source),
                "only_in_ffld_count": len(only_ffld),
                "matching_key_but_different_values_count": len(differing),
                "only_in_cyx_source": only_source,
                "only_in_ffld": only_ffld,
                "different_values": differing,
            }
        reference_comparison["bonded_term_comparison_within_disulfide_residues"] = term_audit

    report = {
        "status": "SOURCE_FOUND_REQUIRES_RECONSTRUCTION_AUDIT",
        "opls_xml": str(XML),
        "opls_patches_xml": str(PATCHES),
        "opls_regenerator_topology": str(TOP),
        "opls_regenerator_parameters": str(PARAMS),
        "cyx_template_atoms": cyx_atoms,
        "cyx_template_external_bond_atoms": [x.get("atom") for x in residue.findall("ExternalBond")],
        "p3_disulfides": disulfide_bonds,
        "p3_cys_parameter_rows": cys_rows,
        "ffld_terms_touching_disulfide_residues": relevant_ffld_terms,
        "cyx_reference_vs_ffld": reference_comparison,
        "interpretation": (
            "The checked-out source includes an explicit CYX residue template and DISU patch data. "
            "This is a provenance-backed candidate source for P3 disulfides, missed by the prior audit. "
            "It does not alone prove the full FFLD System can be repaired: reconstruct each CYX template/"
            "inter-residue term and reconcile the modified SMT residue before serialization."
        ),
    }
    out = Path(__file__).resolve().parent / "p3_cyx_patch_audit.json"
    out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": report["status"],
        "p3_disulfide_count": len(report["p3_disulfides"]),
        "cyx_reference_charge_delta_e": reference_comparison["total_charge_delta_e_over_five_disulfide_pairs"] if reference_comparison else None,
        "term_comparison": {
            k: {name: report["cyx_reference_vs_ffld"]["bonded_term_comparison_within_disulfide_residues"][k][name]
                for name in ("cyx_term_count", "ffld_term_count", "only_in_cyx_source_count", "only_in_ffld_count", "matching_key_but_different_values_count")}
            for k in ("bonds", "angles", "torsions")
        } if reference_comparison else None,
        "sample_differences": {
            k: report["cyx_reference_vs_ffld"]["bonded_term_comparison_within_disulfide_residues"][k]["different_values"][:3]
            for k in ("bonds", "angles", "torsions")
        } if reference_comparison else None,
    }, indent=2))


if __name__ == "__main__":
    main()
