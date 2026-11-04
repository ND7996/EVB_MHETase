"""Build a P3-frame product endpoint from the audited paper P geometry.

This is a static coordinate/topology construction only. It creates no force
field, OpenMM Context, minimization, or dynamics. It filters the paper-derived
73,608-atom R/P map to the 8,091 P3 atoms and rigidly aligns the candidate P
coordinates to the supplied P3 initial structure.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np
from openmm import unit
from openmm.app import PDBFile, Topology

ROOT = Path(__file__).resolve().parents[1]
P3_R_SOURCE = ROOT / "P3_MHETase" / "initial_structure.pdb"
PAPER_R = ROOT / "inputs" / "coordinates" / "mhetase_paper_amber_R.pdb"
PAPER_P = ROOT / "inputs" / "coordinates" / "mhetase_product_geometry_candidate.pdb"
FULL_MAP = ROOT / "inputs" / "coordinates" / "mhetase_full_atom_mapping.json.gz"
OUT_P = ROOT / "inputs" / "coordinates" / "mhetase_P3_product_endpoint_candidate.pdb"
OUT_R = ROOT / "inputs" / "coordinates" / "mhetase_P3_reactant_endpoint.pdb"
OUT_MAP = ROOT / "inputs" / "coordinates" / "mhetase_P3_R_to_P_mapping.json.gz"
OUT_AUDIT = ROOT / "inputs" / "coordinates" / "mhetase_P3_product_endpoint_audit.json"
P3_NON_SOLVENT_COUNT = 8088


def atom_ref(atom, state: str):
    return (state, str(atom.residue.chain.id).strip(), int(atom.residue.id), atom.name.strip())


def kabsch(source: np.ndarray, target: np.ndarray):
    """Return row-vector rotation/translation mapping source onto target."""
    source_center = source.mean(axis=0)
    target_center = target.mean(axis=0)
    covariance = (source - source_center).T @ (target - target_center)
    u, _, vt = np.linalg.svd(covariance)
    sign = np.linalg.det(u @ vt)
    correction = np.diag([1.0, 1.0, sign])
    rotation = u @ correction @ vt
    translation = target_center - source_center @ rotation
    return rotation, translation


def edge_set(topology, state: str):
    return {
        tuple(sorted((atom_ref(b.atom1, state), atom_ref(b.atom2, state))))
        for b in topology.bonds()
    }


def main():
    for path in (P3_R_SOURCE, PAPER_R, PAPER_P, FULL_MAP):
        if not path.is_file():
            raise FileNotFoundError(path)
    p3 = PDBFile(str(P3_R_SOURCE))
    r = PDBFile(str(PAPER_R))
    p = PDBFile(str(PAPER_P))
    p3_atoms = list(p3.topology.atoms())
    r_atoms = list(r.topology.atoms())
    p_atoms = list(p.topology.atoms())
    if len(p3_atoms) != 8091 or len(r_atoms) != 73608 or len(p_atoms) != 73608:
        raise ValueError(f"Unexpected input atom counts: P3={len(p3_atoms)}, R={len(r_atoms)}, P={len(p_atoms)}")

    raw_map = json.loads(gzip.open(FULL_MAP, "rt", encoding="utf-8").read())["pairs"]
    r_to_p = {tuple(rref): tuple(pref) for rref, pref in raw_map}
    r_index = {atom_ref(a, "R"): a.index for a in r_atoms}
    p_by_ref = {atom_ref(a, "P"): a for a in p_atoms}
    p3_to_r_index = list(range(P3_NON_SOLVENT_COUNT))
    r_water = {
        a.name: a.index
        for a in r_atoms
        if str(a.residue.chain.id).strip() == "1"
        and int(a.residue.id) == 20616
        and a.residue.name == "HOH"
    }
    if set(r_water) != {"O", "H1", "H2"}:
        raise ValueError(f"Could not resolve the mapped R attacking water: {r_water}")
    for name in ("O", "H1", "H2"):
        p3_index = next(a.index for a in p3_atoms if a.residue.name in {"WAT", "HOH"} and a.name == name)
        p3_to_r_index.append(r_water[name])
    if p3_to_r_index != list(range(P3_NON_SOLVENT_COUNT)) + [r_water["O"], r_water["H1"], r_water["H2"]]:
        raise ValueError("P3/Paper R cross-map unexpectedly changed atom order.")

    # Build a P3-coordinate R PDB using the complete paper R topology, filtered
    # to the 8,088 common atoms plus the catalytic water. This avoids the
    # incomplete CONECT graph in the P3 hetero-residue-only coordinate file.
    selected_r = set(p3_to_r_index)
    r_topology = Topology()
    r_chains, r_residues, r_output_atoms = {}, {}, {}
    for ri in p3_to_r_index:
        ra = r_atoms[ri]
        chain_id = str(ra.residue.chain.id).strip()
        chain = r_chains.get(chain_id)
        if chain is None:
            chain = r_topology.addChain(chain_id)
            r_chains[chain_id] = chain
        reskey = (chain_id, str(ra.residue.id), ra.residue.name, ra.residue.insertionCode)
        residue = r_residues.get(reskey)
        if residue is None:
            residue = r_topology.addResidue(ra.residue.name, chain, id=str(ra.residue.id), insertionCode=ra.residue.insertionCode)
            r_residues[reskey] = residue
        r_output_atoms[ri] = r_topology.addAtom(ra.name, ra.element, residue)
    for bond in r.topology.bonds():
        if bond.atom1.index in selected_r and bond.atom2.index in selected_r:
            r_topology.addBond(r_output_atoms[bond.atom1.index], r_output_atoms[bond.atom2.index], type=bond.type, order=bond.order)
    with OUT_R.open("w", encoding="ascii", newline="\n") as handle:
        PDBFile.writeFile(r_topology, p3.positions, handle, keepIds=True)
    p3_r_state = PDBFile(str(OUT_R))
    p3_r_atoms = list(p3_r_state.topology.atoms())
    if len(p3_r_atoms) != len(p3_atoms) or [a.name for a in p3_r_atoms] != [r_atoms[i].name for i in p3_to_r_index]:
        raise ValueError("Writing the P3-frame reactant reference changed atom inventory/order.")

    # Validate the declared first-8088 serial/order correspondence before using it.
    for i in range(P3_NON_SOLVENT_COUNT):
        pa, ra = p3_atoms[i], r_atoms[i]
        pe = pa.element.symbol if pa.element else None
        re = ra.element.symbol if ra.element else None
        if pa.name != ra.name or pe != re:
            raise ValueError(f"P3-to-paper R identity mismatch at atom {i + 1}: {pa} vs {ra}")

    p3_xyz = np.asarray(p3.positions.value_in_unit(unit.angstrom), dtype=float)
    r_xyz = np.asarray(r.positions.value_in_unit(unit.angstrom), dtype=float)
    p_xyz = np.asarray(p.positions.value_in_unit(unit.angstrom), dtype=float)

    # Fit on protein heavy atoms only. Exclude the changing SMT residue and water.
    fit_indices = [
        i for i, a in enumerate(p3_atoms[:P3_NON_SOLVENT_COUNT])
        if a.residue.name not in {"SMT", "HOH", "WAT"}
        and a.element is not None and a.element.symbol != "H"
    ]
    if len(fit_indices) < 1000:
        raise ValueError(f"Insufficient common protein atoms for alignment: {len(fit_indices)}")
    rotation, translation = kabsch(r_xyz[fit_indices], p3_xyz[fit_indices])
    fit_xyz = r_xyz[fit_indices] @ rotation + translation
    alignment_rmsd = float(np.sqrt(np.mean(np.sum((fit_xyz - p3_xyz[fit_indices]) ** 2, axis=1))))
    aligned_p_xyz = p_xyz @ rotation + translation

    # Convert each P3 atom to the exact paper-R reference, then through the
    # audited R->P mapping. This gives a bijective 8,091-particle P3 subset.
    mapped_p_atoms = []
    mapping_pairs = []
    for i, p3_atom in enumerate(p3_atoms):
        ri = p3_to_r_index[i]
        rref = atom_ref(r_atoms[ri], "R")
        p3_rref = atom_ref(p3_r_atoms[i], "R")
        pref = r_to_p.get(rref)
        if pref is None or pref not in p_by_ref:
            raise ValueError(f"P3 atom has no mapped paper product atom: {p3_atom} -> {rref} -> {pref}")
        pa = p_by_ref[pref]
        re = r_atoms[ri].element.symbol if r_atoms[ri].element else None
        pe = pa.element.symbol if pa.element else None
        if re != pe or (p3_atom.element and p3_atom.element.symbol != pe):
            raise ValueError(f"Element mismatch in P3/R/P mapping at {p3_atom}: {re}/{pe}")
        mapped_p_atoms.append(pa)
        mapping_pairs.append([list(p3_rref), list(pref)])
    if len(set(tuple(x[0]) for x in mapping_pairs)) != 8091 or len(set(tuple(x[1]) for x in mapping_pairs)) != 8091:
        raise ValueError("Filtered P3 R/P atom map is not bijective.")

    # Preserve P3 coordinates for unchanged protein atoms. Transfer only the
    # product TPA and regenerated Ser coordinates from the candidate product.
    active_refs = {("P", "Z", 1, name) for name in {
        "C1", "O2", "C2", "C3", "H3", "C4", "H4", "C5", "C6", "H6",
        "C7", "H7", "C8", "O3", "O4", "OH", "HH",
    }} | {("P", "1", 183, name) for name in {
        "N", "H", "CA", "HA", "CB", "HB2", "HB3", "OG", "HG", "C", "O",
    }}
    out_xyz_by_p_index = {}
    for i, pref_pair in enumerate(mapping_pairs):
        pref = tuple(pref_pair[1])
        pa = mapped_p_atoms[i]
        xyz = aligned_p_xyz[pa.index] if pref in active_refs else p3_xyz[i]
        out_xyz_by_p_index[pa.index] = xyz

    # Rebuild the selected product topology in its own PDB residue-contiguous
    # order. The explicit R/P atom map handles the different particle ordering.
    ordered_p_atoms = [a for a in p_atoms if a.index in out_xyz_by_p_index]
    topology = Topology()
    chain_by_id = {}
    residue_by_key = {}
    output_atoms = []
    for pa in ordered_p_atoms:
        chain_id = str(pa.residue.chain.id).strip()
        chain = chain_by_id.get(chain_id)
        if chain is None:
            chain = topology.addChain(chain_id)
            chain_by_id[chain_id] = chain
        reskey = (chain_id, str(pa.residue.id), pa.residue.name, pa.residue.insertionCode)
        residue = residue_by_key.get(reskey)
        if residue is None:
            residue = topology.addResidue(
                pa.residue.name, chain, id=str(pa.residue.id),
                insertionCode=pa.residue.insertionCode,
            )
            residue_by_key[reskey] = residue
        new_atom = topology.addAtom(pa.name, pa.element, residue)
        output_atoms.append(new_atom)
    new_by_p_index = {pa.index: output_atoms[i] for i, pa in enumerate(ordered_p_atoms)}
    selected = set(new_by_p_index)
    for bond in p.topology.bonds():
        if bond.atom1.index in selected and bond.atom2.index in selected:
            topology.addBond(new_by_p_index[bond.atom1.index], new_by_p_index[bond.atom2.index], type=bond.type, order=bond.order)

    with OUT_P.open("w", encoding="ascii", newline="\n") as handle:
        ordered_xyz = [out_xyz_by_p_index[a.index] for a in ordered_p_atoms]
        PDBFile.writeFile(topology, [xyz * unit.angstrom for xyz in ordered_xyz], handle, keepIds=True)
    with gzip.open(OUT_MAP, "wt", encoding="utf-8") as handle:
        json.dump({"schema": "mhetase_p3_R_to_P_map_v1", "source_map": str(FULL_MAP), "pairs": mapping_pairs}, handle)

    # Reparse output and verify mapped inventories and intended endpoint graph.
    rp = PDBFile(str(OUT_R))
    pp = PDBFile(str(OUT_P))
    rp_atoms = list(rp.topology.atoms())
    pp_atoms = list(pp.topology.atoms())
    if len(rp_atoms) != len(pp_atoms) or len(pp_atoms) != 8091:
        raise ValueError("Output P3 product atom count changed.")
    if len(list(pp.topology.bonds())) == 0:
        raise ValueError("Output product topology has no covalent bonds.")
    p_product_names = {a.name for a in pp_atoms if a.residue.name == "TPA"}
    p_ser_names = {a.name for a in pp_atoms if a.residue.name == "SER" and int(a.residue.id) == 183}
    if len(p_product_names) != 17 or len(p_ser_names) != 11:
        raise ValueError(f"P3 product fragment inventory mismatch: TPA={len(p_product_names)}, Ser={len(p_ser_names)}")

    r_to_p_ref = {tuple(rref): tuple(pref) for rref, pref in mapping_pairs}
    mapped_r_edges = {
        tuple(sorted((r_to_p_ref[a], r_to_p_ref[b])))
        for a, b in edge_set(rp.topology, "R")
    }
    p_edges = edge_set(pp.topology, "P")
    formed = p_edges - mapped_r_edges
    broken = mapped_r_edges - p_edges
    expected_formed = {
        tuple(sorted((("P", "Z", 1, "C1"), ("P", "Z", 1, "OH")))),
        tuple(sorted((("P", "1", 183, "OG"), ("P", "1", 183, "HG")))),
    }
    expected_broken = {
        tuple(sorted((("P", "Z", 1, "C1"), ("P", "1", 183, "OG")))),
        tuple(sorted((("P", "Z", 1, "OH"), ("P", "1", 183, "HG")))),
    }
    if formed != expected_formed or broken != expected_broken:
        raise ValueError(f"Filtered P3 endpoint bond changes differ: formed={formed}, broken={broken}")

    audit = {
        "schema": "mhetase_p3_product_endpoint_audit_v1",
        "status": "STRUCTURE_ONLY_NO_FORCEFIELD",
        "P3_R_atoms": len(p3_atoms),
        "P3_P_atoms": len(pp_atoms),
        "filtered_mapping_atoms": len(mapping_pairs),
        "protein_fit_atoms_heavy": len(fit_indices),
        "R_to_P3_alignment_RMSD_A": alignment_rmsd,
        "P3_TPA_atom_count": len(p_product_names),
        "P3_SER183_atom_count": len(p_ser_names),
        "formed_bonds": [list(pair) for pair in sorted(formed)],
        "broken_bonds": [list(pair) for pair in sorted(broken)],
        "P3_bulk_solvent_present": False,
        "coordinates": {
            "R": str(OUT_R),
            "P": str(OUT_P),
            "P_geometry_source": str(PAPER_P),
        },
        "limitations": [
            "The P3 product endpoint is a coordinate/topology mapping only; it has no product-state OpenMM System.",
            "The source P3 structures have only the catalytic water and no bulk solvent; this is not a production environment.",
            "Active-site product coordinates were taken from the paper-derived candidate and rigidly aligned into the P3 frame.",
            "No minimization, force evaluation, or dynamics was performed.",
        ],
        "mapping_file": str(OUT_MAP),
    }
    OUT_AUDIT.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()

