from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

from openmm import app

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parent
R_PDB = PROJECT / "mhetase_P3_reactant_endpoint.pdb"
P_PDB = PROJECT / "mhetase_P3_product_endpoint_candidate.pdb"
ATOM_MAP = PROJECT / "mhetase_P3_R_to_P_mapping.json.gz"
OUT_JSON = ROOT / "p3_endpoint_bond_change_audit.json"
OUT_MD = ROOT / "p3_endpoint_bond_change_audit.md"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ref_key(ref: list) -> tuple[str, str, str]:
    return str(ref[1]), str(ref[2]), str(ref[3])


def read_pdb(path: Path):
    pdb = app.PDBFile(str(path))
    atoms = list(pdb.topology.atoms())
    ref_to_index = {}
    for atom in atoms:
        key = (atom.residue.chain.id, str(atom.residue.id), atom.name)
        if key in ref_to_index:
            raise ValueError(f"Duplicate atom reference {key} in {path}")
        ref_to_index[key] = atom.index
    edges = {
        (min(bond.atom1.index, bond.atom2.index), max(bond.atom1.index, bond.atom2.index))
        for bond in pdb.topology.bonds()
    }
    return pdb, atoms, ref_to_index, edges


def main() -> None:
    mapping = json.loads(gzip.open(ATOM_MAP, "rt", encoding="utf-8").read())
    pairs = mapping["pairs"]
    r_pdb, r_atoms, r_ref_to_index, r_edges = read_pdb(R_PDB)
    p_pdb, p_atoms, p_ref_to_index, p_edges = read_pdb(P_PDB)
    if len(r_atoms) != len(p_atoms) or len(pairs) != len(r_atoms):
        raise ValueError("R/P atom counts do not match the one-to-one map")

    r_map_index_to_ref = {}
    r_atom_to_map = {}
    p_atom_to_map = {}
    element_mismatch_count = 0
    for map_index, (r_ref, p_ref) in enumerate(pairs):
        r_key, p_key = ref_key(r_ref), ref_key(p_ref)
        if r_key not in r_ref_to_index or p_key not in p_ref_to_index:
            raise ValueError(f"Mapped reference is absent: R={r_key}; P={p_key}")
        ri, pi = r_ref_to_index[r_key], p_ref_to_index[p_key]
        r_map_index_to_ref[map_index] = r_ref
        r_atom_to_map[ri] = map_index
        p_atom_to_map[pi] = map_index
        relem = r_atoms[ri].element.symbol if r_atoms[ri].element else None
        pelem = p_atoms[pi].element.symbol if p_atoms[pi].element else None
        element_mismatch_count += relem != pelem
    if element_mismatch_count:
        raise ValueError(f"R/P element mismatch in {element_mismatch_count} mapped rows")

    def map_edges(edges: set[tuple[int, int]], atom_to_map: dict[int, int]) -> set[tuple[int, int]]:
        return {
            (min(atom_to_map[i], atom_to_map[j]), max(atom_to_map[i], atom_to_map[j]))
            for i, j in edges
        }

    r_mapped_edges = map_edges(r_edges, r_atom_to_map)
    p_mapped_edges = map_edges(p_edges, p_atom_to_map)
    broken, formed = sorted(r_mapped_edges - p_mapped_edges), sorted(p_mapped_edges - r_mapped_edges)

    def mapped_index(ref: tuple[str, str, str]) -> int:
        r_chain, r_resid, r_atom = ref
        # Find the unique stable R reference in the supplied map.
        hits = [i for i, rr in r_map_index_to_ref.items() if ref_key(rr) == ref]
        if len(hits) != 1:
            raise ValueError(f"Expected one mapped R atom for {ref}, found {len(hits)}")
        return hits[0]

    def edge_for(a: tuple[str, str, str], b: tuple[str, str, str]) -> tuple[int, int]:
        i, j = mapped_index(a), mapped_index(b)
        return (min(i, j), max(i, j))

    expected_broken = {
        edge_for(("1", "183", "C1"), ("1", "183", "O1")),
        edge_for(("1", "562", "O"), ("1", "562", "H2")),
    }
    expected_formed = {
        edge_for(("1", "183", "C1"), ("1", "562", "O")),
        edge_for(("1", "183", "O1"), ("1", "562", "H2")),
    }

    def describe(edge: tuple[int, int]) -> str:
        r_a, r_b = (ref_key(r_map_index_to_ref[i]) for i in edge)
        return f"{r_a[1]}:{r_a[2]}--{r_b[1]}:{r_b[2]}"

    disulfide_residue_pairs = [("9", "50"), ("182", "487"), ("261", "278"), ("298", "306"), ("535", "557")]
    disulfides = []
    for a, b in disulfide_residue_pairs:
        edge = edge_for(("1", a, "SG"), ("1", b, "SG"))
        disulfides.append({
            "R_refs": [["R", "1", a, "SG"], ["R", "1", b, "SG"]],
            "P_refs": [["P", "1", a, "SG"], ["P", "1", b, "SG"]],
            "present_in_R": edge in r_mapped_edges,
            "present_in_P": edge in p_mapped_edges,
        })

    if set(broken) != expected_broken or set(formed) != expected_formed:
        raise ValueError(
            "Unexpected R/P mapped graph changes: "
            f"broken={[describe(x) for x in broken]}, formed={[describe(x) for x in formed]}"
        )
    if not all(x["present_in_R"] and x["present_in_P"] for x in disulfides):
        raise ValueError("At least one disulfide edge is absent from an endpoint")

    report = {
        "schema": "p3_endpoint_bond_change_audit_v1",
        "status": "R_P_GRAPH_DIFFERS_BY_EXACTLY_FOUR_INTENDED_REACTIVE_BONDS__DISULFIDES_PRESERVED",
        "inputs": {
            "R_PDB": str(R_PDB),
            "P_PDB": str(P_PDB),
            "atom_map": str(ATOM_MAP),
            "sha256": {"R_PDB": sha256(R_PDB), "P_PDB": sha256(P_PDB), "atom_map": sha256(ATOM_MAP)},
        },
        "counts": {
            "R_atoms": len(r_atoms),
            "P_atoms": len(p_atoms),
            "mapped_atoms": len(pairs),
            "R_bonds": len(r_edges),
            "P_bonds": len(p_edges),
            "R_mapped_bonds": len(r_mapped_edges),
            "P_mapped_bonds": len(p_mapped_edges),
            "mapped_bond_changes": len(broken) + len(formed),
            "mapped_element_mismatches": element_mismatch_count,
        },
        "broken_R_to_P": [
            {"R_atom_refs": [r_map_index_to_ref[i], r_map_index_to_ref[j]], "label": describe((i, j))}
            for i, j in broken
        ],
        "formed_R_to_P": [
            {"R_atom_refs": [r_map_index_to_ref[i], r_map_index_to_ref[j]], "label": describe((i, j))}
            for i, j in formed
        ],
        "disulfides": disulfides,
        "interpretation": [
            "The structural R/P graph difference is exactly the expected concerted endpoint bond pattern: break C1-Ser O1 and water O-H2; form C1-water O and Ser O1-H2.",
            "All five disulfide edges are retained in both endpoint structures under the mapped atom references.",
            "This verifies endpoint connectivity and atom-map consistency only. It does not validate a reaction path, transition state, force-field parameters, or EVB free-energy surface.",
        ],
        "execution_boundary": "Static PDB topology/map audit only. No OpenMM System, Context, energy, force, QM, minimization, MD, FEP, or EVB calculation was run.",
    }
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    md = [
        "# P3 mapped R to P endpoint bond-change audit",
        "",
        f"**Status:** `{report['status']}`",
        "",
        f"The active dry endpoints each contain {len(r_atoms)} atoms and {len(r_edges)} bonds. After applying the supplied one-to-one atom map, the graph differs by exactly {len(broken) + len(formed)} bonds, with no mapped element mismatches.",
        "",
        "| Change | Mapped atoms |",
        "|---|---|",
    ]
    def atom_label(ref: list) -> str:
        return f"{ref[3]} (chain {ref[1]}, residue {ref[2]})"

    for item in report["broken_R_to_P"]:
        refs = item["R_atom_refs"]
        md.append(f"| Broken R to P | `{atom_label(refs[0])}` / `{atom_label(refs[1])}` |")
    for item in report["formed_R_to_P"]:
        refs = item["R_atom_refs"]
        md.append(f"| Formed R to P | `{atom_label(refs[0])}` / `{atom_label(refs[1])}` |")
    md += [
        "",
        "The expected four changes are: break C1-Ser O1 and attacking-water O-H2; form C1-attacking-water O and Ser O1-H2. All five mapped disulfide edges are present in both endpoints.",
        "",
        "This establishes endpoint graph consistency only; it does not establish proton-transfer timing, tetrahedral-intermediate energetics, parameter correctness, or EVB validity.",
        "",
        f"Reproduce with `python {Path(__file__).name}` from this directory. Input hashes are in `{OUT_JSON.name}`.",
        "",
    ]
    OUT_MD.write_text("\n".join(md), encoding="utf-8")
    print(json.dumps({"status": report["status"], "counts": report["counts"], "broken": len(broken), "formed": len(formed), "disulfides_preserved": len(disulfides), "outputs": [str(OUT_JSON), str(OUT_MD)]}, indent=2))


if __name__ == "__main__":
    main()
