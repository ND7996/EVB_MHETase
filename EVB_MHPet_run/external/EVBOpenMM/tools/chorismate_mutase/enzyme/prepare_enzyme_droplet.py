"""Build a SCAAS spherical-droplet PreparedBundle for the BsCM ENZYME + chorismate.

Droplet analogue of build_enzyme_bundle.py (which builds the periodic PME bundle).
Reuses the same enzyme chemistry (protein ff14SB + SUB OpenFF/RESP, QM Morse, soft-pair)
but solvates a water SPHERE (SCAAS) centered on the substrate instead of a periodic box.

PERIPHERY TREATMENT (freeze + neutralize), per the SCAAS/Q recipe:
  * The full trimer is kept; enable_scaas (runtime) freezes atoms beyond R (200 kcal/A^2)
    and soft-restrains the outer shell (10 kcal/A^2). No truncation.
  * BARE CHARGES OUTSIDE THE SPHERE ARE NEUTRALIZED here at prep time: every environment
    (protein) residue whose CENTROID lies outside R with |net charge| > threshold has its
    monopole removed (compensating charge redistributed onto its outside atoms -> residue
    net = 0). The centroid test catches both fully-outside residues AND boundary-straddling
    charged side chains whose charged group sits outside the sphere (a residue anchored at
    the surface but reaching outward would otherwise leave a bare +/-1 monopole outside).
    This handles ionizable side chains AND chain termini uniformly. Water and the reactive
    substrate (SUB) are never touched; residues centred INSIDE the sphere keep their charges
    (they sit in the solvated shell / sampled region) and their in-sphere atoms are never edited.

The neutralization edits each per-state System's NonbondedForce in place; serialize() then
writes those edited charges into states/<state>/state_system.xml (verified post-write).

Usage (local, openff env):
    python prepare_enzyme_droplet.py --output-dir bundle_enzyme_droplet_30A \
        --inputs-dir . --radius-a 30 --cutoff-nm 2.0
"""
from __future__ import annotations
import argparse, json, sys
from pathlib import Path
import numpy as np
import openmm
from openmm import app, unit

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
sys.path.insert(0, str(REPO_ROOT / "src"))
sys.path.insert(0, str(HERE.parent))          # chorismate_config
sys.path.insert(0, str(HERE))                  # build_enzyme_bundle helpers
from evbopenmm.prep import EVBPreparation                    # noqa: E402
from evbopenmm.forces.nonbonded_partition import find_nonbonded_force  # noqa: E402
import chorismate_config as cfg                              # noqa: E402
from build_enzyme_bundle import (                            # noqa: E402
    enzyme_state_inputs, enzyme_atom_mapping, enzyme_morse_map)

SOLVENT_NAMES = {"HOH", "WAT", "H2O", "TIP3", "TIP3P", "SOL", "NA", "CL",
                 "NA+", "CL-", "K", "K+"}


def _residue_key(atom):
    r = atom.residue
    return (r.chain.id, r.id, r.name)


def neutralize_system_outside_sphere(system, topology, positions_nm, center_nm, radius_nm, *,
                                     reactive_names, solvent_names=SOLVENT_NAMES,
                                     threshold_e=0.1):
    """Remove the net monopole of every ENVIRONMENT residue whose CENTROID lies outside the
    sphere, editing `system`'s NonbondedForce in place. Returns a report dict.

    A residue qualifies iff (a) its name is not reactive and not solvent, and (b) its geometric
    centroid is farther than radius_nm from center_nm. This catches both fully-outside residues
    AND boundary-straddling charged side chains whose charged group sits outside the sphere
    (e.g. an Arg/Lys/Asp/Glu anchored at the surface but reaching outward) -- otherwise those
    leave a bare +/-1 monopole outside the droplet. Residues centred INSIDE the sphere are part
    of the sampled region and keep their charges untouched.

    For qualifying residues with |net charge| > threshold_e, the compensating charge is
    redistributed onto the residue's OUTSIDE atoms only (net -> 0) so that any in-sphere atoms
    of a straddling residue keep their exact force-field charge. Operates on a deserialized
    System so it is immune to the build_state_systems() caching/rebuild behaviour.
    """
    center = np.asarray(center_nm, float)
    reactive = {n.strip().upper() for n in reactive_names}
    solvent = {n.strip().upper() for n in solvent_names}
    pos = np.asarray(positions_nm, float)
    R_A = radius_nm * 10.0
    nb = find_nonbonded_force(system)
    assert nb.getNumParticles() == pos.shape[0] == topology.getNumAtoms(), \
        f"count mismatch nb={nb.getNumParticles()} pos={pos.shape[0]} topo={topology.getNumAtoms()}"

    res_atoms = {}
    for atom in topology.atoms():
        res_atoms.setdefault(_residue_key(atom), []).append(atom.index)

    neutralized, charge_removed, n_outside = [], 0.0, 0
    for (chain, rid, rname), idxs in res_atoms.items():
        if rname.strip().upper() in reactive or rname.strip().upper() in solvent:
            continue
        d = np.linalg.norm(pos[idxs] - center, axis=1) * 10.0            # per-atom, nm -> A
        centroid_d = float(np.linalg.norm(pos[idxs].mean(0) - center) * 10.0)
        if centroid_d <= R_A:
            continue                                                     # residue centre inside -> keep
        n_outside += 1
        qs = [nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in idxs]
        net = float(sum(qs))
        if abs(net) <= threshold_e:
            continue
        outside = [i for i, di in zip(idxs, d) if di > R_A] or list(idxs)
        shift = net / len(outside)                                       # redistribute onto outside atoms
        for i in outside:
            q, sig, eps = nb.getParticleParameters(i)
            nb.setParticleParameters(
                i, (q.value_in_unit(unit.elementary_charge) - shift) * unit.elementary_charge, sig, eps)
        neutralized.append({"chain": chain, "resid": rid, "resname": rname,
                            "net_e": round(net, 4), "n_atoms": len(idxs),
                            "n_outside_atoms": len(outside), "centroid_r_a": round(centroid_d, 1)})
        charge_removed += net

    return {"n_residues_outside": n_outside, "n_neutralized": len(neutralized),
            "net_charge_removed_e": round(charge_removed, 4), "residues": neutralized,
            "radius_a": R_A, "center_nm": [round(float(c), 4) for c in center]}


def substrate_center_nm(evb, reactive_name="SUB"):
    ref = evb._evb_system_source_state
    topo = evb._states[ref].topology
    pos = np.asarray([[v.x, v.y, v.z] for v in evb._states[ref].positions], float)
    idx = [a.index for a in topo.atoms() if a.residue.name.strip().upper() == reactive_name]
    if not idx:
        raise RuntimeError(f"no atoms found for reactive residue {reactive_name!r}")
    return pos[idx].mean(0)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--inputs-dir", type=Path, default=HERE)
    ap.add_argument("--radius-a", type=float, default=30.0)
    ap.add_argument("--cutoff-nm", type=float, default=2.0)
    ap.add_argument("--sphere-buffer-a", type=float, default=2.0)
    ap.add_argument("--constraints", choices=["none", "hbonds", "hangles"], default="hbonds")
    ap.add_argument("--neutralize-threshold-e", type=float, default=0.1)
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args()

    out = a.output_dir; out.mkdir(parents=True, exist_ok=True)
    cache = out / "openff_cache"; cache.mkdir(exist_ok=True)
    cso = {}
    if a.constraints == "hbonds":
        cso["constraints"] = app.HBonds
    elif a.constraints == "hangles":
        cso["constraints"] = app.HAngles

    prep = EVBPreparation(
        state_inputs=enzyme_state_inputs(a.inputs_dir),
        atom_mapping=enzyme_atom_mapping(a.inputs_dir),
        ligand_charges=dict(cfg.LIGAND_CHARGES),
        ligand_sdf_files=cfg.ligand_sdf_files(),
        reactive_morse_parameters=enzyme_morse_map(),
        softpair_parameters_by_atom_type=dict(cfg.SOFTPAIR_PARAMETERS),
        parameterization_output=cache,
        auto_build_forces=False,
        create_system_options=cso,
        verbose=a.verbose,
    )
    print("[enz.droplet] building EVB system (protein ff14SB + SUB OpenFF/RESP)...", flush=True)
    evb = prep.build_system()
    rep = evb.check_forcefield_consistency(raise_on_mismatch=False)
    print(f"[enz.droplet] ff-consistency: {rep['n_atoms']} atoms, {rep['n_reactive_atoms']} reactive, "
          f"consistent={rep['consistent']}", flush=True)

    center = substrate_center_nm(evb, "SUB")
    print(f"[enz.droplet] sphere center (SUB centroid) = {np.round(center,3)} nm; radius = {a.radius_a} A", flush=True)
    sol = evb.solvate_scaas_sphere_states(
        solvent_radius_angstrom=a.radius_a, center=openmm.Vec3(*center) * unit.nanometer,
        model="tip3p", sphere_buffer_angstrom=a.sphere_buffer_a,
        neutralize=False, ionic_strength=None, rebuild_forces=False)
    counts = {k: int(v) for k, v in sol.get("state_atom_counts", {}).items()}
    print(f"[enz.droplet] solvated sphere: atoms/state = {counts}", flush=True)

    prep.atom_mapping = cfg.complete_atom_mapping(evb, enzyme_atom_mapping(a.inputs_dir))
    bundle = prep.serialize(evb, output_directory=out, write_bundle_json=True)

    # ---- neutralize bare charges outside the sphere, editing the WRITTEN state XMLs ----
    # (post-serialize edit is immune to build_state_systems() cache/rebuild behaviour)
    radius_nm = a.radius_a / 10.0
    nrep = None
    for entry in bundle.prepared_states:
        s = entry.state_name
        xmlp = Path(entry.system_xml_path)
        system = openmm.XmlSerializer.deserialize(xmlp.read_text())
        pos = [[v.x, v.y, v.z] for v in evb._states[s].positions]
        rep = neutralize_system_outside_sphere(
            system, evb._states[s].topology, pos, center, radius_nm,
            reactive_names={"SUB"}, threshold_e=a.neutralize_threshold_e)
        xmlp.write_text(openmm.XmlSerializer.serialize(system))
        if nrep is None:
            nrep = rep
    print(f"[enz.droplet] periphery neutralization: {nrep['n_neutralized']} charged residues "
          f"of {nrep['n_residues_outside']} fully-outside; net charge removed = "
          f"{nrep['net_charge_removed_e']} e", flush=True)

    # ---- verify the written XML carries the neutralized charges ----
    verify = _verify_written_charges(out, evb, center, radius_nm)
    print(f"[enz.droplet] post-serialize verify: {verify}", flush=True)

    meta = {
        "solvation_mode": "scaas_sphere",
        "sphere_radius_angstrom": float(a.radius_a),
        "sphere_center_nm": [float(c) for c in center],
        "nonbonded_cutoff_nm": float(a.cutoff_nm),
        "reference_state": evb._evb_system_source_state,
        "state_atom_counts": counts,
        "water_model": "tip3p",
        "periphery": "freeze+neutralize",
        "neutralization": {k: nrep[k] for k in
                           ("n_residues_outside", "n_neutralized", "net_charge_removed_e")},
    }
    (out / "scaas_metadata.json").write_text(json.dumps(meta, indent=2, sort_keys=True))
    (out / "neutralization_report.json").write_text(json.dumps(nrep, indent=2, sort_keys=True))
    print(f"[enz.droplet] bundle -> {out/'parameter_bundle.json'}  meta -> scaas_metadata.json", flush=True)
    for entry in bundle.prepared_states:
        print(f"  state '{entry.state_name}' -> {entry.system_xml_path}")


def _verify_written_charges(out, evb, center, radius_nm):
    """Re-read one written state_system.xml and confirm every env residue whose centroid is
    outside the sphere now integrates to ~0 net charge (no bare monopoles outside)."""
    ref = evb._evb_system_source_state
    xmlp = list((out / "states").glob(f"{ref}/*.xml"))
    if not xmlp:
        return "no state xml found"
    system = openmm.XmlSerializer.deserialize(xmlp[0].read_text())
    nb = find_nonbonded_force(system)
    topo = evb._states[ref].topology
    pos = np.asarray([[v.x, v.y, v.z] for v in evb._states[ref].positions], float)
    R_A = radius_nm * 10.0
    res_atoms = {}
    for atom in topo.atoms():
        res_atoms.setdefault(_residue_key(atom), []).append(atom.index)
    worst = 0.0
    for (chain, rid, rname), idxs in res_atoms.items():
        if rname.strip().upper() in ({"SUB"} | SOLVENT_NAMES):
            continue
        if float(np.linalg.norm(pos[idxs].mean(0) - center) * 10.0) <= R_A:
            continue
        net = sum(nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in idxs)
        worst = max(worst, abs(net))
    return f"max |net charge| over centroid-outside env residues = {worst:.4f} e (want ~0)"


if __name__ == "__main__":
    main()
