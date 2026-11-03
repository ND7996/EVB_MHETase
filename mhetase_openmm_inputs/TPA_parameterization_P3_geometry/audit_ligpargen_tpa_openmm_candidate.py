"""Static checker for LigParGen's generated TPA OpenMM package.

PREPARATION ONLY: this script is intentionally not run until LigParGen outputs exist
and the user authorizes that audit. It imports LigParGen's `build()` wrapper to inspect
its already-generated parameter package. It creates no Context and evaluates no energy.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import importlib
import json
import os
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SDF = ROOT / "mhetase_openmm_inputs" / "p3_TPA_product_O3_negative_geometry.sdf"
DEFAULT_MAP = Path(__file__).resolve().parent / "TPA_product_P3_geometry_atom_map.csv"
DEFAULT_INVENTORY = Path(__file__).resolve().parent / "p3_product_local_bonded_term_inventory.json"
DEFAULT_REPORT = Path(__file__).resolve().parent / "ligpargen_TPA_candidate_audit.json"
EXPECTED_Q = -1.0
CHARGE_TOL = 0.02


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def canonical_path(values):
    values = tuple(values)
    return min(values, tuple(reversed(values)))


def canonical_angle(values):
    values = tuple(values)
    return min(values, tuple(reversed(values)))


def load_expected(args):
    from rdkit import Chem
    mol = Chem.MolFromMolFile(str(args.sdf), removeHs=False, sanitize=True)
    if mol is None:
        raise ValueError(f"Could not parse SDF: {args.sdf}")
    with args.atom_map.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    rows.sort(key=lambda row: int(row["index_1based"]))
    if [int(row["index_1based"]) for row in rows] != list(range(1, len(rows) + 1)):
        raise ValueError("Atom map indices must be contiguous, one-based and ordered.")
    names = [row["atom_name"].strip() for row in rows]
    elements = [row["element"].strip().upper() for row in rows]
    if len(names) != mol.GetNumAtoms() or len(set(names)) != len(names):
        raise ValueError("SDF/map atom counts differ or mapped atom names are duplicated.")
    if not mol.HasProp("ATOM_INDEX_TO_NAME"):
        raise ValueError("SDF lacks the audited ATOM_INDEX_TO_NAME property.")
    sdf_name_map = {}
    for item in mol.GetProp("ATOM_INDEX_TO_NAME").split(";"):
        index_text, name = item.split(":", 1)
        sdf_name_map[int(index_text)] = name
    if [sdf_name_map.get(i) for i in range(1, mol.GetNumAtoms() + 1)] != names:
        raise ValueError("SDF atom-name order differs from the P3 atom-map CSV.")
    sdf_elements = [atom.GetSymbol().upper() for atom in mol.GetAtoms()]
    if sdf_elements != elements:
        raise ValueError("SDF element order differs from the P3 atom map.")
    if sum(atom.GetFormalCharge() for atom in mol.GetAtoms()) != -1:
        raise ValueError("SDF formal charge is not −1.")
    name_by_index = {i: name for i, name in enumerate(names)}
    expected_bonds = Counter(
        tuple(sorted((name_by_index[b.GetBeginAtomIdx()], name_by_index[b.GetEndAtomIdx()])))
        for b in mol.GetBonds()
    )
    inventory = json.loads(args.inventory.read_text(encoding="utf-8"))["term_inventory"]["TPA"]
    if names != inventory["atoms"]:
        raise ValueError("Atom-map order differs from the reviewed TPA term inventory.")
    return mol, rows, names, elements, expected_bonds, inventory


def load_generated_package(output_dir: Path, package_name: str):
    module_file = output_dir / "openmm.py"
    if not module_file.is_file():
        raise FileNotFoundError(
            f"Expected LigParGen package module {module_file}; use the package layout "
            "documented as `from NAME.openmm import build`."
        )
    sys.path.insert(0, str(output_dir.parent.resolve()))
    module = importlib.import_module(f"{package_name}.openmm")
    if Path(module.__file__).resolve() != module_file.resolve():
        raise ImportError(f"Imported {module.__file__}, expected {module_file}.")
    build = getattr(module, "build", None)
    if not callable(build):
        raise AttributeError("LigParGen OpenMM module has no callable build().")
    previous_cwd = Path.cwd()
    try:
        os.chdir(output_dir)
        pdb_object, system = build()
    finally:
        os.chdir(previous_cwd)
    return pdb_object, system, module_file


def main():
    ap = argparse.ArgumentParser(description="Static topology/charge audit of a LigParGen OpenMM TPA candidate.")
    ap.add_argument("--output-dir", type=Path, required=True,
                    help="LigParGen NAME directory containing openmm.py and its OpenMM files.")
    ap.add_argument("--package-name", required=True,
                    help="NAME used in the documented `from NAME.openmm import build` import.")
    ap.add_argument("--sdf", type=Path, default=DEFAULT_SDF)
    ap.add_argument("--atom-map", type=Path, default=DEFAULT_MAP)
    ap.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY)
    ap.add_argument("--report", type=Path, default=DEFAULT_REPORT)
    args = ap.parse_args()

    from openmm import HarmonicAngleForce, HarmonicBondForce, NonbondedForce, PeriodicTorsionForce
    from openmm import unit
    from openmm.app import PDBFile

    args.output_dir = args.output_dir.resolve()
    if not args.output_dir.is_dir():
        raise NotADirectoryError(args.output_dir)
    mol, map_rows, names, elements, expected_bonds, inventory = load_expected(args)
    pdb_object, system, module_file = load_generated_package(args.output_dir, args.package_name)
    if not isinstance(pdb_object, PDBFile):
        raise TypeError(f"LigParGen build() returned {type(pdb_object).__name__}; expected OpenMM PDBFile.")
    if not hasattr(system, "getNumParticles"):
        raise TypeError("LigParGen build() did not return an OpenMM System as its second value.")

    topology_atoms = list(pdb_object.topology.atoms())
    checks = {
        "sdf_atom_count_17": mol.GetNumAtoms() == 17,
        "formal_charge_minus_one": sum(a.GetFormalCharge() for a in mol.GetAtoms()) == -1,
        "system_particle_count_matches_map": system.getNumParticles() == len(map_rows),
        "pdb_atom_count_matches_map": len(topology_atoms) == len(map_rows),
    }
    observed_names = [atom.name.strip() for atom in topology_atoms]
    observed_elements = [atom.element.symbol.upper() if atom.element else None for atom in topology_atoms]
    checks["output_atom_names_and_order_match_map"] = observed_names == names
    checks["output_elements_and_order_match_map"] = observed_elements == elements

    name_at = {i: name for i, name in enumerate(names)}
    observed_bonds = Counter()
    observed_angles = Counter()
    observed_torsion_paths = set()
    bond_force_terms = []
    angle_force_counts = []
    torsion_force_counts = []
    nonbonded_forces = []
    other_forces = []
    for force in system.getForces():
        if isinstance(force, HarmonicBondForce):
            bond_force_terms.append(force.getNumBonds())
            for k in range(force.getNumBonds()):
                i, j, *_ = force.getBondParameters(k)
                observed_bonds[tuple(sorted((name_at[int(i)], name_at[int(j)])))] += 1
        elif isinstance(force, HarmonicAngleForce):
            angle_force_counts.append(force.getNumAngles())
            for k in range(force.getNumAngles()):
                i, j, l, *_ = force.getAngleParameters(k)
                observed_angles[canonical_angle((name_at[int(i)], name_at[int(j)], name_at[int(l)]))] += 1
        elif isinstance(force, PeriodicTorsionForce):
            torsion_force_counts.append(force.getNumTorsions())
            for k in range(force.getNumTorsions()):
                i, j, l, m, *_ = force.getTorsionParameters(k)
                observed_torsion_paths.add(canonical_path((name_at[int(i)], name_at[int(j)], name_at[int(l)], name_at[int(m)])))
        elif isinstance(force, NonbondedForce):
            nonbonded_forces.append(force)
        else:
            other_forces.append({"class": type(force).__name__, "name": force.getName()})

    # A ligand may encode a constrained bond instead of a harmonic bond.
    constrained_bonds = Counter()
    for k in range(system.getNumConstraints()):
        i, j, _distance = system.getConstraintParameters(k)
        constrained_bonds[tuple(sorted((name_at[int(i)], name_at[int(j)])))] += 1
    combined_bonds = observed_bonds + constrained_bonds
    checks["complete_internal_bond_graph_matches_sdf"] = combined_bonds == expected_bonds
    expected_angles = Counter(canonical_angle(row) for row in inventory["angles"])
    expected_propers = {canonical_path(row) for row in inventory["proper_torsions"]}
    checks["all_expected_angle_paths_present_no_extra"] = observed_angles == expected_angles
    checks["expected_proper_torsion_atom_paths_represented"] = expected_propers.issubset(observed_torsion_paths)

    charges = None
    total_charge = None
    if nonbonded_forces:
        charges = []
        for index in range(system.getNumParticles()):
            q, _sigma, _epsilon = nonbonded_forces[0].getParticleParameters(index)
            charges.append(float(q.value_in_unit(unit.elementary_charge)))
        total_charge = sum(charges)
    checks["single_nonbonded_charge_source"] = len(nonbonded_forces) == 1
    checks["partial_charge_total_minus_one"] = (
        total_charge is not None and abs(total_charge - EXPECTED_Q) <= CHARGE_TOL
    )

    artifact_groups = {
        "xml": list(args.output_dir.rglob("*.openmm.xml")) + list(args.output_dir.rglob("openmm.xml")),
        "pdb": list(args.output_dir.rglob("*.openmm.pdb")) + list(args.output_dir.rglob("openmm.pdb")),
        "python": list(args.output_dir.rglob("*.openmm.py")) + list(args.output_dir.rglob("openmm.py")),
    }
    artifacts = {}
    for kind, paths in artifact_groups.items():
        uniq = sorted({p.resolve() for p in paths})
        artifacts[kind] = [{"path": str(p), "sha256": sha256(p)} for p in uniq]
    checks["openmm_xml_present"] = bool(artifacts["xml"])
    checks["openmm_pdb_present"] = bool(artifacts["pdb"])
    checks["openmm_python_wrapper_present"] = bool(artifacts["python"])

    force_summary = []
    for force in system.getForces():
        row = {"class": type(force).__name__, "name": force.getName()}
        for method in ("getNumParticles", "getNumBonds", "getNumAngles", "getNumTorsions", "getNumExceptions"):
            if hasattr(force, method):
                row[method.removeprefix("getNum").lower()] = int(getattr(force, method)())
        force_summary.append(row)

    passed = all(checks.values())
    payload = {
        "schema": "mhetase_p3_ligpargen_tpa_candidate_audit_v1",
        "status": "PASS_PARTIAL_CANDIDATE_AUDIT_COMPATIBILITY_UNREVIEWED" if passed else "FAIL_OR_INCOMPLETE_CANDIDATE_AUDIT",
        "scope": "Imports LigParGen build() output and audits atom/name order, element order, bond graph, expected angle paths, expected four-atom torsion paths and net charge. It does not evaluate parameters or run a Context/energy calculation.",
        "interpretation": "A pass does not classify proper versus improper Fourier terms or their multiplicities, establish compatibility with P3 FFLD, peptide boundaries, CMAPs, 1-4/exclusion conventions or disulfide parameters, or approve a production P System.",
        "inputs": {str(path.resolve()): sha256(path.resolve()) for path in (args.sdf, args.atom_map, args.inventory, module_file)},
        "atom_map": [{"index_1based": int(r["index_1based"]), "name": r["atom_name"], "element": r["element"]} for r in map_rows],
        "expected_formal_charge": -1,
        "observed_partial_charge_sum_e": total_charge,
        "partial_charges_e_in_particle_order": charges,
        "term_inventory_counts": inventory.get("counts", {}),
        "observed_force_summary": force_summary,
        "observed_nonbonded_force_count": len(nonbonded_forces),
        "observed_angle_force_terms": sum(angle_force_counts),
        "observed_periodic_torsion_force_terms": sum(torsion_force_counts),
        "observed_unique_torsion_paths": sorted(observed_torsion_paths),
        "expected_unique_proper_torsion_paths": sorted(expected_propers),
        "observed_harmonic_angle_paths": sorted(observed_angles),
        "expected_harmonic_angle_paths": sorted(expected_angles),
        "observed_harmonic_bond_force_terms": sum(bond_force_terms),
        "observed_constraint_bonds": list(constrained_bonds),
        "other_force_classes": other_forces,
        "artifacts": artifacts,
        "checks": checks,
        "checks_all_pass": passed,
        "required_manual_review": [
            "Torsion path presence does not classify proper versus improper terms or Fourier multiplicity; confirm all 34 proper paths and eight mapped improper centers from the generated parameter records.",
            "Confirm exact OPLS-AA version and 1.14*CM1A charged-species protocol in LigParGen log/CITE.txt.",
            "Compare mapped parameters and 1-4/exclusion behavior directly with P3 FFLD and EVBOpenMM conventions.",
            "Reconcile TPA-Ser183 boundary, regenerated Ser terms, CMAPs, total charge and five disulfides.",
            "Do not infer EVB Morse, soft-pair, alpha or H12 values from this ligand audit."
        ],
    }
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": payload["status"], "checks": checks, "report": str(args.report)}, indent=2))


if __name__ == "__main__":
    main()

