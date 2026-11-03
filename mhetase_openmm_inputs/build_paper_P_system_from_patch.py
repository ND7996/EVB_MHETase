"""Build a full P-state OpenMM System by applying a reviewed local patch to R.

This is a static serializer. It creates no Context and evaluates no energies.
It refuses template/unreviewed parameter records. The input patch must contain
all P parameters and all bonded terms touching the 28 changed atoms.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from collections import deque
from pathlib import Path

ROOT = Path(r"D:\MHETase")
HERE = Path(__file__).resolve().parent
DEFAULT_R_PDB = ROOT / "mhetase_paper_amber_R.pdb"
DEFAULT_P_PDB = ROOT / "mhetase_product_geometry_candidate.pdb"
DEFAULT_R_SYSTEM = ROOT / "mhetase_paper_amber_R_system.xml"
DEFAULT_MAPPING = ROOT / "mhetase_full_atom_mapping.json.gz"
DEFAULT_MANIFEST = HERE / "paper_R_to_P_local_patch_manifest.json"
DEFAULT_PATCH = HERE / "paper_P_product_parameter_patch.template.json"


def _finite(value, label: str) -> float:
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"{label} must be finite")
    return number


def _ref(raw, state="P"):
    if not isinstance(raw, list) or len(raw) != 4:
        raise ValueError(f"Atom reference must be [state, chain, residue, atom]: {raw!r}")
    found = (str(raw[0]), str(raw[1]), int(raw[2]), str(raw[3]).strip())
    if found[0] != state:
        raise ValueError(f"Expected a {state}-state atom reference, got {found!r}")
    return found


def _topology_indices(pdb, state):
    result = {}
    for atom in pdb.topology.atoms():
        ref = (state, str(atom.residue.chain.id), int(atom.residue.id), atom.name.strip())
        if ref in result:
            raise ValueError(f"Duplicate {state} topology atom reference: {ref!r}")
        result[ref] = atom.index
    return result


def _copy_force_header(source, target):
    target.setName(source.getName())
    target.setForceGroup(source.getForceGroup())
    setter = getattr(target, "setUsesPeriodicBoundaryConditions", None)
    if setter is not None:
        setter(source.usesPeriodicBoundaryConditions())


def _particle_index_map(r_indices, p_indices, mapping):
    if len(mapping) != len(r_indices) or len(mapping) != len(p_indices):
        raise ValueError("Atom map and endpoint coordinate inventories must have equal complete counts")
    r_to_p = {}
    p_to_r = {}
    for r_ref, p_ref in mapping.items():
        if r_ref not in r_indices or p_ref not in p_indices:
            raise ValueError(f"Mapped atom is missing from an endpoint PDB: {r_ref!r} -> {p_ref!r}")
        ri, pi = r_indices[r_ref], p_indices[p_ref]
        if ri in r_to_p or pi in p_to_r:
            raise ValueError("Atom map is not bijective at the particle-index level")
        r_to_p[ri] = pi
        p_to_r[pi] = ri
    if len(r_to_p) != len(r_indices) or len(p_to_r) != len(p_indices):
        raise ValueError("Atom map does not cover every endpoint particle")
    return r_to_p, p_to_r


def _graph_distances(topology, particle_count, patch_indices):
    adjacency = [set() for _ in range(particle_count)]
    for bond in topology.bonds():
        i, j = bond[0].index, bond[1].index
        adjacency[i].add(j)
        adjacency[j].add(i)
    pairs = {}
    for source in patch_indices:
        distances = {source: 0}
        queue = deque([source])
        while queue:
            i = queue.popleft()
            if distances[i] == 3:
                continue
            for j in adjacency[i]:
                if j not in distances:
                    distances[j] = distances[i] + 1
                    queue.append(j)
        for other, distance in distances.items():
            if other != source and distance <= 3:
                pair = tuple(sorted((source, other)))
                pairs[pair] = min(distance, pairs.get(pair, distance))
    return pairs


def _make_nonbonded(source, r_to_p, p_to_r, patch_by_index, graph_pairs, scee, scnb,
                    exception_overrides_14):
    import openmm
    from openmm import unit

    if source.getNumGlobalParameters() or source.getNumParticleParameterOffsets() or source.getNumExceptionParameterOffsets():
        raise ValueError("Nonbonded global parameters/offsets are unsupported by this patcher")
    target = openmm.NonbondedForce()
    _copy_force_header(source, target)
    target.setNonbondedMethod(source.getNonbondedMethod())
    target.setCutoffDistance(source.getCutoffDistance())
    target.setReactionFieldDielectric(source.getReactionFieldDielectric())
    target.setEwaldErrorTolerance(source.getEwaldErrorTolerance())
    target.setUseDispersionCorrection(source.getUseDispersionCorrection())
    target.setUseSwitchingFunction(source.getUseSwitchingFunction())
    target.setSwitchingDistance(source.getSwitchingDistance())
    target.setExceptionsUsePeriodicBoundaryConditions(source.getExceptionsUsePeriodicBoundaryConditions())
    if hasattr(target, "setIncludeDirectSpace"):
        target.setIncludeDirectSpace(source.getIncludeDirectSpace())
    if hasattr(target, "setReciprocalSpaceForceGroup"):
        target.setReciprocalSpaceForceGroup(source.getReciprocalSpaceForceGroup())
    if source.getNonbondedMethod() in (source.PME, source.Ewald):
        target.setPMEParameters(*source.getPMEParameters())
    if source.getNonbondedMethod() == source.LJPME:
        target.setLJPMEParameters(*source.getLJPMEParameters())
    for p_index in range(len(p_to_r)):
        r_index = p_to_r[p_index]
        if p_index in patch_by_index:
            entry = patch_by_index[p_index]
            q = _finite(entry["charge_e"], f"patch charge at P particle {p_index}")
            sigma = _finite(entry["sigma_nm"], f"patch sigma at P particle {p_index}")
            epsilon = _finite(entry["epsilon_kj_mol"], f"patch epsilon at P particle {p_index}")
            if sigma <= 0 or epsilon < 0:
                raise ValueError(f"Invalid P Lennard-Jones parameters at particle {p_index}")
            target.addParticle(q * unit.elementary_charge, sigma * unit.nanometer,
                               epsilon * unit.kilojoule_per_mole)
        else:
            target.addParticle(*source.getParticleParameters(r_index))

    old_exceptions = {}
    for k in range(source.getNumExceptions()):
        i, j, qprod, sigma, epsilon = source.getExceptionParameters(k)
        old_exceptions[tuple(sorted((r_to_p[i], r_to_p[j])))] = (qprod, sigma, epsilon)
    patch_indices = set(patch_by_index)
    regenerated = {pair: distance for pair, distance in graph_pairs.items()
                   if pair[0] in patch_indices or pair[1] in patch_indices}
    valid_override_pairs = {pair for pair, distance in regenerated.items() if distance == 3}
    unexpected_overrides = set(exception_overrides_14) - valid_override_pairs
    if unexpected_overrides:
        raise ValueError(f"Amber 1-4 overrides do not match P-graph 1-4 pairs touching patch: {sorted(unexpected_overrides)[:8]}")
    if len(regenerated) != 146:
        raise ValueError(f"Expected 146 P-graph exceptions touching the 28-atom patch; found {len(regenerated)}")
    preserved_count = 0
    for pair, parameters in old_exceptions.items():
        if pair[0] not in patch_indices and pair[1] not in patch_indices:
            target.addException(*pair, *parameters)
            preserved_count += 1
    class_counts = {"1-2": 0, "1-3": 0, "1-4": 0}
    for (i, j), distance in sorted(regenerated.items()):
        qi, si, ei = target.getParticleParameters(i)
        qj, sj, ej = target.getParticleParameters(j)
        sigma = 0.5 * (si + sj)
        if distance <= 2:
            class_counts["1-2" if distance == 1 else "1-3"] += 1
            qprod = 0.0 * unit.elementary_charge**2
            epsilon = 0.0 * unit.kilojoule_per_mole
        elif distance == 3:
            class_counts["1-4"] += 1
            qprod = qi * qj / scee
            epsilon = (ei * ej) ** 0.5 / scnb
            override = exception_overrides_14.get((i, j))
            if override is not None:
                q_scale, lj_scale = override
                qprod *= q_scale
                epsilon *= lj_scale
        else:
            raise ValueError(f"Unexpected P exception graph distance {distance}")
        target.addException(i, j, qprod, sigma, epsilon)
    return target, {"preserved_outside_patch": preserved_count,
                    "rebuilt_touching_patch": len(regenerated),
                    "rebuilt_path_classes": class_counts,
                    "explicit_1_4_overrides_applied": len(exception_overrides_14),
                    "final_exception_count": target.getNumExceptions()}


def _patch_terms(raw_terms, indices, arity, label):
    result = []
    for number, term in enumerate(raw_terms):
        if not isinstance(term, dict) or not isinstance(term.get("atoms"), list) or len(term["atoms"]) != arity:
            raise ValueError(f"Malformed {label} record {number}")
        refs = [_ref(atom) for atom in term["atoms"]]
        if not any(ref in indices for ref in refs):
            raise ValueError(f"{label} record {number} does not touch the local patch")
        try:
            particle_indices = [indices[ref] for ref in refs]
        except KeyError as exc:
            raise ValueError(f"Unknown P atom in {label} record: {exc.args[0]!r}") from exc
        if not term.get("source_id"):
            raise ValueError(f"{label} record {number} lacks parameter provenance")
        result.append((particle_indices, term))
    return result


def _copy_and_patch_forces(r_system, r_to_p, p_to_r, p_indices, patch_indices, patch, patch_particle_by_index, graph_pairs, bond_patch, angle_patch, torsion_patch):
    import openmm
    from openmm import unit

    new_system = openmm.System()
    for p_index in range(len(p_to_r)):
        mass = r_system.getParticleMass(p_to_r[p_index])
        new_system.addParticle(mass)
    new_system.setDefaultPeriodicBoxVectors(*r_system.getDefaultPeriodicBoxVectors())
    for c in range(r_system.getNumConstraints()):
        i, j, distance = r_system.getConstraintParameters(c)
        pi, pj = r_to_p[i], r_to_p[j]
        if pi not in patch_indices and pj not in patch_indices:
            new_system.addConstraint(pi, pj, distance)
    force_counts = {"HarmonicBondForce": 0, "HarmonicAngleForce": 0,
                    "PeriodicTorsionForce": 0, "CMAPTorsionForce": 0}
    for force in (r_system.getForce(i) for i in range(r_system.getNumForces())):
        if isinstance(force, openmm.NonbondedForce):
            scee = float(patch["amber_exception_scaling"]["SCEE"])
            scnb = float(patch["amber_exception_scaling"]["SCNB"])
            new_force, exception_report = _make_nonbonded(
                force, r_to_p, p_to_r, patch_particle_by_index,
                graph_pairs, scee, scnb, patch["exception_overrides_14_by_index"])
            new_system.addForce(new_force)
        elif isinstance(force, openmm.HarmonicBondForce):
            new_force = openmm.HarmonicBondForce(); _copy_force_header(force, new_force)
            for n in range(force.getNumBonds()):
                i, j, length, k = force.getBondParameters(n)
                pi, pj = r_to_p[i], r_to_p[j]
                if pi not in patch_indices and pj not in patch_indices:
                    new_force.addBond(pi, pj, length, k); force_counts["HarmonicBondForce"] += 1
            for atom_indices, term in bond_patch:
                new_force.addBond(atom_indices[0], atom_indices[1],
                                  _finite(term["length_nm"], "bond length") * unit.nanometer,
                                  _finite(term["k_kj_mol_nm2"], "bond force constant") * unit.kilojoule_per_mole / unit.nanometer**2)
            new_system.addForce(new_force)
        elif isinstance(force, openmm.HarmonicAngleForce):
            new_force = openmm.HarmonicAngleForce(); _copy_force_header(force, new_force)
            for n in range(force.getNumAngles()):
                i, j, k, theta, fc = force.getAngleParameters(n)
                pi, pj, pk = r_to_p[i], r_to_p[j], r_to_p[k]
                if not ({pi, pj, pk} & patch_indices):
                    new_force.addAngle(pi, pj, pk, theta, fc); force_counts["HarmonicAngleForce"] += 1
            for atom_indices, term in angle_patch:
                new_force.addAngle(*atom_indices,
                                   _finite(term["theta_rad"], "angle theta") * unit.radian,
                                   _finite(term["k_kj_mol_rad2"], "angle force constant") * unit.kilojoule_per_mole / unit.radian**2)
            new_system.addForce(new_force)
        elif isinstance(force, openmm.PeriodicTorsionForce):
            new_force = openmm.PeriodicTorsionForce(); _copy_force_header(force, new_force)
            for n in range(force.getNumTorsions()):
                i, j, k, l, periodicity, phase, fc = force.getTorsionParameters(n)
                atom_indices = [r_to_p[x] for x in (i, j, k, l)]
                if not (set(atom_indices) & patch_indices):
                    new_force.addTorsion(*atom_indices, periodicity, phase, fc); force_counts["PeriodicTorsionForce"] += 1
            for atom_indices, term in torsion_patch:
                new_force.addTorsion(*atom_indices, int(term["periodicity"]),
                                     _finite(term["phase_rad"], "torsion phase") * unit.radian,
                                     _finite(term["k_kj_mol"], "torsion force constant") * unit.kilojoule_per_mole)
            new_system.addForce(new_force)
        elif isinstance(force, openmm.CMAPTorsionForce):
            if patch["cmap_review"]["status"] != "reviewed_preserve_R_backbone_maps":
                raise ValueError("CMAP terms touching Ser183 require explicit reviewed preservation or replacement")
            new_force = openmm.CMAPTorsionForce(); _copy_force_header(force, new_force)
            for map_index in range(force.getNumMaps()):
                size, energy = force.getMapParameters(map_index)
                new_force.addMap(size, energy)
            for n in range(force.getNumTorsions()):
                map_index, *atoms = force.getTorsionParameters(n)
                new_force.addTorsion(map_index, *[r_to_p[x] for x in atoms])
                force_counts["CMAPTorsionForce"] += 1
            new_system.addForce(new_force)
        elif isinstance(force, openmm.CMMotionRemover):
            new_force = openmm.CMMotionRemover(force.getFrequency())
            _copy_force_header(force, new_force)
            new_system.addForce(new_force)
        else:
            raise TypeError(f"Unsupported R System force class: {type(force).__name__}")
    return new_system, force_counts, exception_report


def _verify_patch_force_coverage(system, pdb, patch_indices, graph_pairs):
    """Check local harmonic bond coverage without creating a Context or evaluating energy."""
    import openmm
    from collections import Counter

    graph_edges = {tuple(sorted((bond[0].index, bond[1].index)))
                   for bond in pdb.topology.bonds()}
    force_bonds = Counter()
    for force_i in range(system.getNumForces()):
        force = system.getForce(force_i)
        if isinstance(force, openmm.HarmonicBondForce):
            for term_i in range(force.getNumBonds()):
                i, j, *_ = force.getBondParameters(term_i)
                force_bonds[tuple(sorted((i, j)))] += 1
    required_local_edges = {edge for edge in graph_edges
                            if edge[0] in patch_indices or edge[1] in patch_indices}
    missing = sorted(edge for edge in required_local_edges if force_bonds[edge] == 0)
    duplicates = sorted(edge for edge in required_local_edges if force_bonds[edge] > 1)
    extra = sorted(edge for edge in force_bonds
                   if (edge[0] in patch_indices or edge[1] in patch_indices)
                   and edge not in required_local_edges)
    if missing or duplicates or extra:
        raise ValueError(f"P local harmonic-bond coverage mismatch: missing={missing[:8]}, duplicate={duplicates[:8]}, extra={extra[:8]}")
    return {"P_graph_edges_touching_patch": len(required_local_edges),
            "each_covered_once": True,
            "P_graph_exception_pairs_touching_patch": len(graph_pairs),
            "angle_torsion_coverage": "reviewed_patch_inventory_required; not inferable from PDB connectivity"}


def build(args):
    import openmm
    from openmm import app, unit
    from mhetase_reactive_pair_override import load_full_atom_mapping

    patch = json.loads(args.patch.read_text(encoding="utf-8"))
    if patch.get("schema") != "mhetase_paper_amber_P_local_patch_v1":
        raise ValueError("Unsupported product parameter patch schema")
    if patch.get("status") != "reviewed_ready":
        raise RuntimeError("P patch is blocked; product parameters and term provenance require review")
    if patch.get("review", {}).get("status") != "reviewed_pass":
        raise RuntimeError("Patch needs an explicit reviewed_pass record")

    scaling = patch.get("amber_exception_scaling", {})
    zero_scale_status = scaling.get("zero_scale_disposition")
    if zero_scale_status not in ("reviewed_no_1_4_pair_overrides", "reviewed_with_1_4_pair_overrides"):
        raise RuntimeError("Amber's four zero-scale torsion records need explicit pair-level review before rebuilding exceptions")
    raw_overrides = scaling.get("exception_overrides_14", [])
    if zero_scale_status == "reviewed_no_1_4_pair_overrides" and raw_overrides:
        raise ValueError("Patch declares no 1-4 overrides but supplies override records")
    if zero_scale_status == "reviewed_with_1_4_pair_overrides" and not raw_overrides:
        raise ValueError("Patch declares explicit 1-4 overrides but supplies none")

    r_pdb = app.PDBFile(str(args.r_pdb)); p_pdb = app.PDBFile(str(args.p_pdb))
    r_system = openmm.XmlSerializer.deserialize(args.r_system.read_text(encoding="utf-8"))
    r_indices = _topology_indices(r_pdb, "R"); p_indices = _topology_indices(p_pdb, "P")
    r_to_p, p_to_r = _particle_index_map(r_indices, p_indices, load_full_atom_mapping(args.mapping))
    if r_system.getNumParticles() != len(r_indices) or len(p_indices) != 73608:
        raise ValueError("R System/PDB/P PDB particle counts do not match the audited 73,608-atom contract")

    patch_atoms = patch.get("particles", [])
    if len(patch_atoms) != 28:
        raise ValueError(f"Patch must define exactly 28 local atoms; found {len(patch_atoms)}")
    patch_refs = [_ref(item["P_reference"]) for item in patch_atoms]
    if len(set(patch_refs)) != 28 or set(patch_refs) - set(p_indices):
        raise ValueError("Patch P references are duplicated or absent from the product PDB")
    patch_indices = {p_indices[ref] for ref in patch_refs}
    graph_pairs = _graph_distances(p_pdb.topology, len(p_indices), patch_indices)
    if sum(1 for pair in graph_pairs if pair[0] in patch_indices or pair[1] in patch_indices) != 146:
        raise ValueError("PDB connectivity does not reproduce the audited 146 P-graph exceptions touching the patch")
    for p_ref, p_index in p_indices.items():
        r_atom = r_pdb.topology.atom(p_to_r[p_index])
        p_atom = p_pdb.topology.atom(p_index)
        if p_atom.element is None or r_atom.element is None or p_atom.element.symbol != r_atom.element.symbol:
            raise ValueError(f"Mapped element mismatch at {p_ref!r}")
    patch_particle_by_index = {}
    for entry, ref in zip(patch_atoms, patch_refs):
        atom = p_pdb.topology.atom(p_indices[ref])
        r_atom = r_pdb.topology.atom(p_to_r[p_indices[ref]])
        if atom.element is None or r_atom.element is None or atom.element.symbol != r_atom.element.symbol:
            raise ValueError(f"Mapped element mismatch at P patch atom {ref!r}")
        if entry.get("element") != atom.element.symbol:
            raise ValueError(f"Patch element label mismatch for {ref!r}")
        if not entry.get("parameter_source_id"):
            raise ValueError(f"Patch particle lacks parameter source ID: {ref!r}")
        for key in ("charge_e", "sigma_nm", "epsilon_kj_mol"):
            if entry.get(key) is None:
                raise ValueError(f"Patch particle lacks reviewed {key}: {ref!r}")
        patch_particle_by_index[p_indices[ref]] = entry

    exception_overrides_14_by_index = {}
    for number, item in enumerate(raw_overrides):
        refs = item.get("P_atoms")
        if not isinstance(refs, list) or len(refs) != 2:
            raise ValueError(f"Malformed Amber 1-4 override record {number}")
        pair_refs = [_ref(ref) for ref in refs]
        if pair_refs[0] == pair_refs[1] or any(ref not in p_indices for ref in pair_refs):
            raise ValueError(f"Invalid P atom pair in Amber 1-4 override {number}")
        pair = tuple(sorted(p_indices[ref] for ref in pair_refs))
        if pair in exception_overrides_14_by_index:
            raise ValueError(f"Duplicate Amber 1-4 override pair {pair!r}")
        if not item.get("source_id"):
            raise ValueError(f"Amber 1-4 override {number} lacks source provenance")
        q_scale = _finite(item["charge_scale"], "1-4 charge scale")
        lj_scale = _finite(item["lj_scale"], "1-4 LJ scale")
        if q_scale < 0 or lj_scale < 0:
            raise ValueError("1-4 exception override scales must be nonnegative")
        exception_overrides_14_by_index[pair] = (q_scale, lj_scale)
    patch["exception_overrides_14_by_index"] = exception_overrides_14_by_index

    # The local product charge is conserved at -1 e: TPA=-1 and regenerated Ser=0.
    tpa_q = sum(float(item["charge_e"]) for item in patch_atoms if item["fragment"] == "TPA")
    ser_q = sum(float(item["charge_e"]) for item in patch_atoms if item["fragment"] == "SER183")
    if abs(tpa_q + 1.0) > 1e-5 or abs(ser_q) > 1e-5:
        raise ValueError(f"P local charges fail closure: TPA={tpa_q}, Ser183={ser_q}")

    terms = patch.get("forces", {})
    bond_patch = _patch_terms(terms.get("bonds", []), p_indices, 2, "bond")
    angle_patch = _patch_terms(terms.get("angles", []), p_indices, 3, "angle")
    torsion_patch = _patch_terms(terms.get("torsions", []), p_indices, 4, "torsion")
    completeness = patch.get("term_inventory", {})
    if completeness.get("status") != "reviewed_complete":
        raise ValueError("Patch bonded-term inventory is not marked reviewed_complete")
    for kind, actual in (("bonds", len(bond_patch)), ("angles", len(angle_patch)), ("torsions", len(torsion_patch))):
        if int(completeness.get("counts", {}).get(kind, -1)) != actual:
            raise ValueError(f"Reviewed {kind} count does not equal supplied records")

    r_box = r_system.getDefaultPeriodicBoxVectors()
    p_box = p_pdb.topology.getPeriodicBoxVectors()
    if p_box is None:
        raise ValueError("Product PDB lacks periodic box vectors")
    for i in range(3):
        for j in range(3):
            delta = abs(p_box[i][j].value_in_unit(unit.nanometer) - r_box[i][j].value_in_unit(unit.nanometer))
            if delta > 0.0005:
                raise ValueError(f"PDB/System periodic box mismatch at [{i},{j}]: {delta} nm")

    new_system, force_counts, exception_report = _copy_and_patch_forces(
        r_system, r_to_p, p_to_r, p_indices, patch_indices, patch,
        patch_particle_by_index, graph_pairs, bond_patch, angle_patch, torsion_patch)
    force_coverage = _verify_patch_force_coverage(new_system, p_pdb, patch_indices, graph_pairs)
    if new_system.getNumParticles() != len(p_indices):
        raise ValueError("Serialized P System particle count differs from the P PDB")
    # Product total charge must be exactly conserved against the reproduced R System.
    nb_forces = [new_system.getForce(i) for i in range(new_system.getNumForces())
                 if isinstance(new_system.getForce(i), openmm.NonbondedForce)]
    if len(nb_forces) != 1:
        raise ValueError("Expected exactly one NonbondedForce in the product System")
    p_charge = sum(nb_forces[0].getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
                   for i in range(nb_forces[0].getNumParticles()))
    r_nb = next(r_system.getForce(i) for i in range(r_system.getNumForces())
                if isinstance(r_system.getForce(i), openmm.NonbondedForce))
    r_charge = sum(r_nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
                   for i in range(r_nb.getNumParticles()))
    if abs(p_charge - r_charge) > 1e-5:
        raise ValueError(f"Full endpoint charge changed: R={r_charge:.8f} e, P={p_charge:.8f} e")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(openmm.XmlSerializer.serialize(new_system), encoding="utf-8")
    report = {
        "schema": "mhetase_paper_amber_P_system_build_report_v1",
        "status": "serialized_static_P_system_requires_independent_review",
        "P_pdb": str(args.p_pdb), "R_system_xml": str(args.r_system),
        "patch_input": str(args.patch), "P_system_xml": str(args.output),
        "particle_count": new_system.getNumParticles(), "force_count": new_system.getNumForces(),
        "force_records_copied_outside_patch": force_counts,
        "nonbonded_exception_rebuild": exception_report,
        "local_force_coverage": force_coverage,
        "R_total_charge_e": r_charge, "P_total_charge_e": p_charge,
        "local_patch_atom_count": len(patch_indices), "local_TPA_charge_e": tpa_q,
        "local_Ser183_charge_e": ser_q,
        "box_source": "exact deposited R System vectors; P PDB box checked within coordinate precision",
        "limitations": [
            "Static serialization only; no Context, energy/force evaluation, minimization or dynamics.",
            "This builder does not generate or validate product parameters; it consumes a reviewed patch record.",
            "CMAP terms are preserved from R only after the patch record explicitly reviews that disposition.",
            "Independent force/exception/constraint diff and XML round-trip review are required before EVB use.",
        ],
    }
    args.output.with_suffix(".build_report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--r-pdb", type=Path, default=DEFAULT_R_PDB)
    parser.add_argument("--p-pdb", type=Path, default=DEFAULT_P_PDB)
    parser.add_argument("--r-system", type=Path, default=DEFAULT_R_SYSTEM)
    parser.add_argument("--mapping", type=Path, default=DEFAULT_MAPPING)
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--patch", type=Path, default=DEFAULT_PATCH)
    parser.add_argument("--output", type=Path, default=ROOT / "mhetase_product_geometry_candidate_system.xml")
    parser.add_argument("--build", action="store_true", help="Explicitly permit static System serialization after all gates pass")
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    if manifest.get("schema") != "mhetase_full_system_R_to_P_local_patch_manifest_v1":
        raise ValueError("Unsupported R-to-P patch manifest")
    if not args.build:
        raise RuntimeError("No P System serialized; pass --build only after the complete patch is reviewed")
    report = build(args)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
