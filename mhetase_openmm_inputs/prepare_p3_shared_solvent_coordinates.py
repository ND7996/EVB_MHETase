"""Prepare a shared, coordinate-only solvent block for P3 R and P endpoints.

The temporary ForceField uses R FFLD charges/LJ only to let Modeller.addSolvent
estimate solute clash radii. No temporary OpenMM System is serialized or used
for energies. The resulting PDBs are not production Systems and need a later,
source-consistent solvent/ion parameter build and full audit.
"""
from __future__ import annotations

import gzip
import json
import os
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from openmm import app, unit
from openmm.app import PDBFile, PDBxFile

ROOT = Path(r"D:\MHETase")
PKG = ROOT / "mhetase_openmm_inputs"
OUT = ROOT / "P3_outputs" / "solvation_candidate"
SRC = Path(os.environ.get("EVBOPENMM_SRC", r"D:\EVBOpenMM\src")).resolve()
R_PDB = ROOT / "mhetase_P3_reactant_endpoint.pdb"
P_PDB = ROOT / "mhetase_P3_product_endpoint_candidate.pdb"
FFLD = ROOT / "P3_MHETase" / "SMT_param.log"
MAP = ROOT / "mhetase_P3_R_to_P_mapping.json.gz"
WATER_MODEL = "tip3p"
PADDING_NM = 1.0
BOX_SHAPE = "cube"
VDW_RADIUS_PER_SIGMA = 0.5612310241546865
TIP3P_WATER_RADIUS_NM = 0.3150752406575124 * VDW_RADIUS_PER_SIGMA


def ref(atom, state):
    return (state, str(atom.residue.chain.id), str(atom.residue.id), atom.name.strip())


def read_map():
    with gzip.open(MAP, "rt", encoding="utf-8") as handle:
        rows = json.load(handle).get("pairs")
    if not isinstance(rows, list) or len(rows) != 8091:
        raise ValueError("Expected the audited 8,091-atom dry P3 map")
    forward, reverse = {}, {}
    for left, right in rows:
        a = (str(left[0]), str(left[1]), str(left[2]), str(left[3]).strip())
        b = (str(right[0]), str(right[1]), str(right[2]), str(right[3]).strip())
        if a in forward or b in reverse:
            raise ValueError(f"Non-bijective dry map at {a} -> {b}")
        forward[a], reverse[b] = b, a
    return forward, reverse


def make_clash_forcefield_xml(topology, ffld, atom_rows):
    """Make per-atom templates so Modeller can obtain FFLD-based VDW radii."""
    root = ET.Element("ForceField")
    type_section = ET.SubElement(root, "AtomTypes")
    residue_section = ET.SubElement(root, "Residues")
    nb_section = ET.SubElement(root, "NonbondedForce", coulomb14scale="0.5", lj14scale="0.5")
    atom_type_names = {}
    for atom in atom_rows:
        if atom.element is None:
            raise ValueError(f"R atom lacks element: {atom.name} in {atom.residue}")
        name = f"p3atom{atom.index}"
        atom_type_names[atom.index] = name
        mass = atom.element.mass.value_in_unit(unit.dalton)
        ET.SubElement(type_section, "Type", {
            "name": name, "class": name, "element": atom.element.symbol,
            "mass": f"{mass:.9f}",
        })
        param = ffld.atoms[atom.index]
        ET.SubElement(nb_section, "Atom", {
            "type": name,
            "charge": f"{param.charge:.10f}",
            "sigma": f"{param.sigma * 0.1:.10f}",
            "epsilon": f"{param.epsilon * 4.184:.10f}",
        })

    residues = list(topology.residues())
    atom_to_residue_index = {atom.index: residue.index for residue in residues for atom in residue.atoms()}
    local_atom_numbers = {}
    template_names = {}
    for residue in residues:
        template_name = f"P3R{residue.index}"
        template_names[residue.index] = template_name
        template = ET.SubElement(residue_section, "Residue", {"name": template_name})
        residue_atoms = list(residue.atoms())
        local_atom_numbers[residue.index] = {atom.index: i for i, atom in enumerate(residue_atoms)}
        for atom in residue_atoms:
            ET.SubElement(template, "Atom", {"name": atom.name.strip(), "type": atom_type_names[atom.index]})

    for bond in topology.bonds():
        i, j = bond[0].index, bond[1].index
        ri, rj = atom_to_residue_index[i], atom_to_residue_index[j]
        if ri == rj:
            ET.SubElement(residue_section.find(f"Residue[@name='{template_names[ri]}']"), "Bond", {
                "from": str(local_atom_numbers[ri][i]), "to": str(local_atom_numbers[ri][j]),
            })
        else:
            for atom_index, residue_index in ((i, ri), (j, rj)):
                template = residue_section.find(f"Residue[@name='{template_names[residue_index]}']")
                atom_name = next(a.name.strip() for a in residues[residue_index].atoms() if a.index == atom_index)
                if not any(entry.get("atomName") == atom_name for entry in template.findall("ExternalBond")):
                    ET.SubElement(template, "ExternalBond", {"atomName": atom_name})

    return ET.tostring(root, encoding="unicode"), {
        residue: template_names[residue.index] for residue in residues
    }


def copy_residue_block(source_topology, source_positions, selected_residues):
    block = app.Topology()
    source_chains = {}
    source_atoms = {}
    selected = set(selected_residues)
    for residue in selected_residues:
        if residue.chain not in source_chains:
            source_chains[residue.chain] = block.addChain(residue.chain.id)
        new_residue = block.addResidue(residue.name, source_chains[residue.chain], residue.id, residue.insertionCode)
        for atom in residue.atoms():
            source_atoms[atom] = block.addAtom(atom.name, atom.element, new_residue, atom.id, atom.formalCharge)
    for bond in source_topology.bonds():
        if bond[0].residue in selected and bond[1].residue in selected:
            block.addBond(source_atoms[bond[0]], source_atoms[bond[1]], bond.type, bond.order)
    if source_topology.getPeriodicBoxVectors() is not None:
        block.setPeriodicBoxVectors(source_topology.getPeriodicBoxVectors())
    positions = [source_positions[atom.index] for residue in selected_residues for atom in residue.atoms()]
    return block, positions


def raw_pdb_residue_names(path):
    names = {}
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            key = (line[21:22].strip(), line[22:26].strip(), line[26:27].strip())
            names[key] = line[17:20].strip()
    return names


def pack_solvent_chains_for_pdb(topology, positions, solute_atom_count, source_pdb):
    """Split a large solvent chain to keep PDB residue IDs within four columns."""
    residue_names = raw_pdb_residue_names(source_pdb)
    packed = app.Topology()
    packed.setPeriodicBoxVectors(topology.getPeriodicBoxVectors())
    original_chains = {}
    new_atoms = {}
    old_index_order = []
    solvent_index = 0
    water_chain_ids = ("W", "X", "Y", "V", "U", "T")
    solvent_chains = {}
    for residue in topology.residues():
        atoms = list(residue.atoms())
        is_added_water = bool(atoms) and all(atom.index >= solute_atom_count for atom in atoms)
        if is_added_water:
            if residue.name.upper() not in {"HOH", "WAT", "TIP3", "TIP3P"} or len(atoms) != 3 or {a.name.strip() for a in atoms} != {"O", "H1", "H2"}:
                raise ValueError(f"Expected a three-site added water, got {residue.name} {residue.id}")
            group = solvent_index // 9000
            if group >= len(water_chain_ids):
                raise ValueError("Too many water residues to fit the configured PDB chain IDs")
            if group not in solvent_chains:
                solvent_chains[group] = packed.addChain(water_chain_ids[group])
            solvent_chain = solvent_chains[group]
            solvent_residue_id = str((solvent_index % 9000) + 1)
            name = residue.name
            chain = solvent_chain
            residue_id = solvent_residue_id
            insertion_code = ""
            solvent_index += 1
        else:
            source_key = (str(residue.chain.id or "").strip(), str(residue.id).strip(), str(residue.insertionCode or "").strip())
            name = residue_names.get(source_key)
            if not name:
                raise ValueError(f"Could not restore on-disk residue name for {source_key}")
            if residue.chain not in original_chains:
                original_chains[residue.chain] = packed.addChain(residue.chain.id)
            chain = original_chains[residue.chain]
            residue_id = residue.id
            insertion_code = residue.insertionCode
        new_residue = packed.addResidue(name, chain, residue_id, insertion_code)
        for atom in atoms:
            new_atoms[atom] = packed.addAtom(atom.name, atom.element, new_residue, atom.id, atom.formalCharge)
            old_index_order.append(atom.index)
    if old_index_order != list(range(len(old_index_order))):
        raise RuntimeError("PDB chain packing changed the original particle order")
    for bond in topology.bonds():
        packed.addBond(new_atoms[bond[0]], new_atoms[bond[1]], bond.type, bond.order)
    # PDBFile.writeFile expects a numeric array or unit-bearing positions, while
    # Modeller.positions is a Quantity iterable whose list conversion can yield
    # object dtype on this OpenMM version.
    numeric_positions_nm = np.asarray(positions.value_in_unit(unit.nanometer), dtype=float)
    return packed, numeric_positions_nm * unit.nanometer


def main():
    package_init = (SRC / "evbopenmm" / "__init__.py").resolve()
    if not package_init.is_file():
        raise FileNotFoundError(f"EVBOpenMM source checkout not found: {SRC}")
    sys.path.insert(0, str(SRC))
    import evbopenmm
    if Path(evbopenmm.__file__).resolve() != package_init:
        raise ImportError(f"EVBOpenMM import resolved outside checkout: {evbopenmm.__file__}")
    from evbopenmm.parameterizer.opls import parse_ffld

    r = PDBFile(str(R_PDB))
    p = PDBFile(str(P_PDB))
    r_atoms = list(r.topology.atoms())
    p_atoms = list(p.topology.atoms())
    if len(r_atoms) != 8091 or len(p_atoms) != 8091:
        raise ValueError("Expected 8,091 dry solute atoms in both P3 endpoint PDBs")
    ffld = parse_ffld(FFLD)
    if len(ffld.atoms) != len(r_atoms):
        raise ValueError("R FFLD and R endpoint particle counts differ")
    for i, atom in enumerate(r_atoms):
        if atom.element is None or atom.element.symbol.upper() != ffld.atoms[i].vdw_symbol[:1].upper():
            raise ValueError(f"R FFLD/PDB element ordering mismatch at particle {i}")

    forward, reverse = read_map()
    r_refs = {ref(atom, "R"): atom for atom in r_atoms}
    p_refs = {ref(atom, "P"): atom for atom in p_atoms}
    if set(forward) != set(r_refs) or set(p_refs) != set(reverse):
        raise ValueError("The audited dry map does not cover the endpoint PDB references")
    for r_ref, p_ref in forward.items():
        if r_refs[r_ref].element != p_refs[p_ref].element:
            raise ValueError(f"Element mismatch in R/P map: {r_ref} -> {p_ref}")
    p_to_r_index = {atom.index: r_refs[reverse[ref(atom, "P")]].index for atom in p_atoms}

    xml_text, residue_templates = make_clash_forcefield_xml(r.topology, ffld, r_atoms)
    with tempfile.TemporaryDirectory(prefix="p3_clash_ff_") as tmp:
        xml_path = Path(tmp) / "p3_clash_only.xml"
        xml_path.write_text(xml_text, encoding="utf-8")
        clash_ff = app.ForceField(str(xml_path))
        modeller_r = app.Modeller(r.topology, r.positions)
        modeller_r.addSolvent(
            clash_ff, model=WATER_MODEL, padding=PADDING_NM * unit.nanometer,
            boxShape=BOX_SHAPE, neutralize=False, ionicStrength=0.0 * unit.molar,
            residueTemplates=residue_templates,
        )

    pre_count = len(r_atoms)
    all_added_water_residues = [
        residue for residue in modeller_r.topology.residues()
        if residue.name.upper() in {"HOH", "WAT", "TIP3", "TIP3P"}
        and any(atom.index >= pre_count for atom in residue.atoms())
    ]
    if not all_added_water_residues:
        raise RuntimeError("OpenMM Modeller did not add any water molecules")
    p_positions_nm = np.asarray(p.positions.value_in_unit(unit.nanometer), dtype=float)
    p_positions_nm = p_positions_nm[[atom.index for atom in p_atoms]]
    vectors = modeller_r.topology.getPeriodicBoxVectors().value_in_unit(unit.nanometer)
    lengths = np.array([float(vectors[i][i]) for i in range(3)], dtype=float)
    if np.any(lengths <= 0) or any(abs(float(vectors[i][j])) > 1e-8 for i in range(3) for j in range(3) if i != j):
        raise RuntimeError("Expected an orthorhombic cube from the selected box shape")

    r_threshold_nm = np.empty(len(r_atoms), dtype=float)
    p_threshold_nm = np.empty(len(p_atoms), dtype=float)
    for atom in p_atoms:
        row = ffld.atoms[p_to_r_index[atom.index]]
        threshold = (
            TIP3P_WATER_RADIUS_NM + row.sigma * 0.1 * VDW_RADIUS_PER_SIGMA
            if row.epsilon != 0.0 else TIP3P_WATER_RADIUS_NM
        )
        # Leave a small clearance buffer so fixed-column PDB coordinate rounding
        # cannot turn a barely nonoverlapping pair into an apparent overlap.
        p_threshold_nm[atom.index] = threshold + 0.01
        r_threshold_nm[p_to_r_index[atom.index]] = threshold + 0.01
    oxygen_positions = []
    for residue in all_added_water_residues:
        oxygen = next((a for a in residue.atoms() if a.element and a.element.symbol == "O"), None)
        if oxygen is None:
            raise ValueError(f"Added water has no oxygen: residue {residue.id}")
        oxygen_positions.append(modeller_r.positions[oxygen.index].value_in_unit(unit.nanometer))
    oxygen_positions = np.asarray(oxygen_positions, dtype=float)
    r_positions_nm = np.asarray(r.positions.value_in_unit(unit.nanometer), dtype=float)[[atom.index for atom in r_atoms]]
    clash_by_water = np.zeros(len(oxygen_positions), dtype=bool)
    # Vectorize across waters in bounded chunks to avoid a Python loop over every atom/water pair.
    water_chunk = 128
    for start in range(0, len(oxygen_positions), water_chunk):
        stop = min(start + water_chunk, len(oxygen_positions))
        r_delta = r_positions_nm[None, :, :] - oxygen_positions[start:stop, None, :]
        r_delta -= lengths[None, None, :] * np.round(r_delta / lengths[None, None, :])
        r_distances = np.sqrt(np.einsum("wij,wij->wi", r_delta, r_delta))
        p_delta = p_positions_nm[None, :, :] - oxygen_positions[start:stop, None, :]
        p_delta -= lengths[None, None, :] * np.round(p_delta / lengths[None, None, :])
        p_distances = np.sqrt(np.einsum("wij,wij->wi", p_delta, p_delta))
        clash_by_water[start:stop] = np.any(r_distances < r_threshold_nm[None, :], axis=1) | np.any(p_distances < p_threshold_nm[None, :], axis=1)
    remove = [residue for residue, clashes in zip(all_added_water_residues, clash_by_water) if clashes]
    if remove:
        modeller_r.delete(remove)

    kept_waters = [
        residue for residue in modeller_r.topology.residues()
        if residue.name.upper() in {"HOH", "WAT", "TIP3", "TIP3P"}
        and any(atom.index >= pre_count for atom in residue.atoms())
    ]
    if not kept_waters:
        raise RuntimeError("No shared solvent waters remain after the R/P clash filter")
    water_topology, water_positions = copy_residue_block(modeller_r.topology, modeller_r.positions, kept_waters)
    modeller_p = app.Modeller(p.topology, p.positions)
    modeller_p.add(water_topology, water_positions)
    modeller_p.topology.setPeriodicBoxVectors(modeller_r.topology.getPeriodicBoxVectors())

    # Write coordinate-only structures and verify exact common solvent references.
    OUT.mkdir(parents=True, exist_ok=True)
    r_topology, r_positions = pack_solvent_chains_for_pdb(modeller_r.topology, modeller_r.positions, pre_count, R_PDB)
    p_topology, p_positions = pack_solvent_chains_for_pdb(modeller_p.topology, modeller_p.positions, pre_count, P_PDB)
    r_out = OUT / "mhetase_P3_R_solvated_coordinates_candidate.pdb"
    p_out = OUT / "mhetase_P3_P_solvated_coordinates_candidate.pdb"
    with r_out.open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(r_topology, r_positions, handle, keepIds=True)
    with p_out.open("w", encoding="utf-8") as handle:
        PDBFile.writeFile(p_topology, p_positions, handle, keepIds=True)

    r_check, p_check = PDBFile(str(r_out)), PDBFile(str(p_out))
    r_check_atoms, p_check_atoms = list(r_check.topology.atoms()), list(p_check.topology.atoms())
    if len(r_check_atoms) != len(p_check_atoms):
        raise RuntimeError("R/P solvated candidate particle counts differ")
    r_all, p_all = {ref(a, "R"): a for a in r_check_atoms}, {ref(a, "P"): a for a in p_check_atoms}
    if len(r_all) != len(r_check_atoms) or len(p_all) != len(p_check_atoms):
        raise RuntimeError("PDB output introduced duplicate atom references")
    r_solvent = {x for x in r_all if r_all[x].index >= 8091}
    p_solvent = {x for x in p_all if p_all[x].index >= 8091}
    r_solvent_ids = {entry[1:] for entry in r_solvent}
    p_solvent_ids = {entry[1:] for entry in p_solvent}
    if r_solvent_ids != p_solvent_ids:
        raise RuntimeError("R/P written solvent atom references are not identical")
    if len(r_solvent) != len(kept_waters) * 3:
        raise RuntimeError("Written solvent atom count is not three per retained water")

    extended_pairs = [[list(a), list(forward[a])] for a in sorted(forward, key=lambda x: r_refs[x].index)]
    for atom in r_check_atoms:
        if atom.index < 8091:
            continue
        r_ref = ref(atom, "R")
        p_ref = ("P", r_ref[1], r_ref[2], r_ref[3])
        if r_ref not in r_all or p_ref not in p_all:
            raise RuntimeError(f"Could not identify common solvent reference: {r_ref}")
        if r_all[r_ref].element != p_all[p_ref].element:
            raise RuntimeError(f"Solvent element mismatch: {r_ref}")
        extended_pairs.append([list(r_ref), list(p_ref)])

    map_out = OUT / "mhetase_P3_R_to_P_solvated_coordinate_map.json.gz"
    with gzip.open(map_out, "wt", encoding="utf-8") as handle:
        json.dump({"schema": "p3_solvated_coordinate_map_v1", "pairs": extended_pairs}, handle, separators=(",", ":"))
    manifest = {
        "schema": "p3_shared_solvent_coordinate_candidate_v1",
        "status": "COORDINATE_ONLY_NOT_PARAMETERIZED_NOT_FOR_SIMULATION",
        "method": "OpenMM Modeller.addSolvent TIP3P placement using a temporary per-atom ForceField built from P3 R FFLD only for van der Waals radii; post-filtered against both R and mapped P with the corresponding radii, periodic cubic minimum-image distances, and a 0.01 nm clearance margin. Water residues are split over W/X/Y chains with <=9000 residues per chain for fixed-column PDB identifiers; original on-disk residue names are restored before writing.",
        "source_checkout": str(SRC),
        "inputs": {"R_pdb": str(R_PDB), "P_candidate_pdb": str(P_PDB), "R_ffld_log": str(FFLD), "dry_map": str(MAP)},
        "outputs": {"R_pdb": str(r_out), "P_pdb": str(p_out), "extended_map": str(map_out)},
        "solute_atom_count_each": 8091,
        "solvent": {"model_for_coordinates": WATER_MODEL, "added_water_molecules": len(kept_waters), "removed_for_R_or_P_overlap_or_clearance": len(remove), "clearance_buffer_nm": 0.01, "box_shape": BOX_SHAPE, "padding_nm": PADDING_NM, "box_vectors_nm": [[float(x) for x in v] for v in vectors], "ions_added": 0},
        "map_audit": {"mapped_particle_count": len(extended_pairs), "added_solvent_atoms": len(r_solvent), "common_solvent_references_exact": True, "R_P_particle_counts_equal": len(r_check_atoms) == len(p_check_atoms)},
        "limitations": [
            "The helper ForceField is temporary and is used only for solvent placement radii; its OpenMM System is discarded.",
            "FFLD/OPLS force-field provenance and the CYX patch remain unreconciled; the coordinates are an initial candidate only.",
            "No ions were added because the authoritative, reconciled whole-system charge is not yet finalized.",
            "No production water/ion parameters, solute-water cross terms, bonded terms, periodic OpenMM System, energy, Context, minimization, MD, or FEP were generated.",
            "Inspect PDB output and rerun the final contact/parameter audits after production endpoint Systems are built.",
        ],
    }
    (OUT / "solvation_coordinate_candidate_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": manifest["status"], "solute_atoms": 8091,
                      "added_waters": len(kept_waters), "removed_for_R_or_P_clearance": len(remove),
                      "total_atoms_each": len(r_check_atoms), "extended_map_pairs": len(extended_pairs),
                      "R_P_solvent_references_identical": r_solvent_ids == p_solvent_ids,
                      "outputs": manifest["outputs"]}, indent=2))


if __name__ == "__main__":
    main()
