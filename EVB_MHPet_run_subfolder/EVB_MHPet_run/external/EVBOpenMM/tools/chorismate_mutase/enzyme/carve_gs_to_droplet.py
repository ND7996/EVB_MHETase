"""Carve a SCAAS spherical droplet out of a BsCM ground-state PERIODIC (PME) frame and serialize it
as a droplet PreparedBundle that ``run_enzyme_droplet_fep.py`` can seed from.

Pipeline (per frame) -- PATH A, validated end-to-end 2026-08-05 (build+carve+serialize+reload):
  1. rebuild the periodic enzyme EVBSystem via the PARAMETERIZATION path (EVBPreparation), feeding the
     bundle's OWN states/{reactant,product}/prepared.cif as pre-solvated state_inputs -> SUB is
     parameterized AND the 42389-atom order matches the GS frame exactly (no re-solvation). This is
     REQUIRED: carve rebuilds the per-state systems for the carved atom set, which a from_prepared_bundle
     evb cannot do (it carries prebuilt systems but no residue parameterization).
  2. (DEFAULT PATH -- no extra computation.) The force field is AUTO-READ from the GS bundle's
     parameter_bundle.json (a cheap JSON read) and the matching ligand parameterization is selected, so the
     carve is sampled-consistent by construction with nothing to verify. Carving proceeds straight through.
     OPT-IN belt-and-braces: pass --verify-ff to additionally rebuild + compare the reconstructed SUB
     (per-atom charge + LJ sigma/epsilon) against the bundle's OWN stored systems (an extra build; use it
     when you override --force-field or suspect the config). --verify-ff WARNS by default; add --strict-ff
     to make a mismatch a hard error.
  3. read one GS DCD frame, re-image around the SUB centroid, inject into every state.
  4. carve_scaas_sphere_states(R, center=SUB centroid, rebuild_forces=False).
  5. serialize with the SAME EVBPreparation (base FF systems + prepared.cif + carved atom_mapping), then
     neutralize bare charges outside R; also drop seed_positions.npy + scaas_metadata.json.

The FF + ligand parameterization are AUTO-SELECTED to match the GS bundle's recorded force_field
(opls-aam -> OPLS ffld + oplsaam charges; amber14 -> RESP), so the carved droplet is sampled-consistent
by construction; the guard is the belt-and-braces check on top.

Forward FEP (lambda 1->0) seeds from REACTANT-frame droplets; reverse (0->1) from PRODUCT-frame droplets.
alpha/H12 for the FEP are 112.0 / 42.0 kcal/mol (run_enzyme_droplet_fep.py defaults, water-droplet Aqvist
calib job 43069864) -- recorded in scaas_metadata for provenance; set at FEP run time, not here.

Notes: re-imaging assumes an ORTHORHOMBIC box (GS cell is cubic). R must be <= min(box)/2 (asserted).
Run LOCALLY -- carve is a PREP step needing OpenFF; ship the carved droplets to MN5 for the FEP runtime.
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
sys.path.insert(0, str(HERE))                  # build_enzyme_bundle, prepare_enzyme_droplet
from evbopenmm import EVBSystem                                              # noqa: E402
from evbopenmm.prep import PreparedBundle, EVBPreparation                    # noqa: E402
from evbopenmm.system import EVBState                                        # noqa: E402
import chorismate_config as cfg                                             # noqa: E402
from build_enzyme_bundle import enzyme_morse_map                            # noqa: E402
from prepare_enzyme_droplet import neutralize_system_outside_sphere, substrate_center_nm    # noqa: E402

ALPHA_KCAL, H12_KCAL = 112.0, 42.0             # provenance only (FEP-runtime args)
# per-atom SUB tolerances for the FF/charge guard (params come from the same source -> should be ~exact)
TOL_Q, TOL_SIGMA, TOL_EPS = 5.0e-3, 1.0e-3, 1.0e-2   # e, nm, kJ/mol


# ------------------------------------------------------------------------------------------------
# bundle introspection + Path A construction
# ------------------------------------------------------------------------------------------------
def _bundle_force_field(bundle_path: Path) -> str:
    """The force field the GS bundle was actually sampled with (parameter_bundle.json)."""
    d = json.loads((bundle_path / "parameter_bundle.json").read_text())
    ff = d.get("force_field_name") or d.get("force_field")
    if isinstance(ff, dict):
        ff = ff.get("name")
    if not ff:
        raise RuntimeError(f"no force_field recorded in {bundle_path}/parameter_bundle.json")
    return str(ff)


def _state_cifs(bundle_path: Path) -> dict:
    cifs = {s: str(bundle_path / "states" / s / "prepared.cif") for s in ("reactant", "product")}
    for s, p in cifs.items():
        if not Path(p).exists():
            raise RuntimeError(f"missing solvated state CIF for '{s}': {p}")
    return cifs


def _full_cif_atom_mapping(cifs: dict) -> dict:
    """Identity mapping over ALL atoms (protein+SUB+water+ions), zipped by atom order. Reactant and
    product CIFs share atom order (same solvation, differing only in SUB internal bonds)."""
    def refs(state, cif):
        return [(state, a.residue.chain.id, int(a.residue.id), a.name)
                for a in app.PDBxFile(cif).topology.atoms()]
    r, p = refs("reactant", cifs["reactant"]), refs("product", cifs["product"])
    if len(r) != len(p):
        raise RuntimeError(f"CIF atom counts differ: reactant {len(r)} vs product {len(p)}")
    if len(set(r)) != len(r):
        raise RuntimeError("reactant CIF atom refs are not unique -- cannot build identity mapping")
    return dict(zip(r, p))


def _ligand_inputs_for_ff(force_field: str):
    """Return (ligand_sdf_files, ligand_ffld_files) matching the GS bundle's force field, exactly as
    prepare_chorismate_bundle.py builds them (opls-aam -> OPLS ffld+charges; amber14 -> RESP)."""
    if force_field == "opls-aam":
        return cfg.ligand_sdf_files_opls(), cfg.ligand_ffld_files()
    if force_field == "amber14":
        return cfg.ligand_sdf_files(), None
    raise RuntimeError(f"unsupported force field '{force_field}' (expected opls-aam or amber14)")


def build_pathA(cifs: dict, mapping: dict, force_field: str, constraints: str, cache: Path):
    """Build the periodic enzyme EVBSystem from the bundle's solvated CIFs (parameterizing SUB, matching
    atom order). Returns (evb, prep). The SAME prep is reused for serialize."""
    cso = {}
    if constraints == "hbonds":
        cso["constraints"] = app.HBonds
    elif constraints == "hangles":
        cso["constraints"] = app.HAngles
    sdf, ffld = _ligand_inputs_for_ff(force_field)
    cache.mkdir(parents=True, exist_ok=True)
    prep = EVBPreparation(
        state_inputs=cifs,
        atom_mapping=mapping,
        ligand_charges=dict(cfg.LIGAND_CHARGES),
        ligand_sdf_files=sdf,
        ligand_ffld_files=ffld,
        force_field=force_field,
        reactive_morse_parameters=enzyme_morse_map(),
        softpair_parameters_by_atom_type=dict(cfg.SOFTPAIR_PARAMETERS),
        parameterization_output=cache,
        auto_build_forces=False,
        create_system_options=cso,
    )
    evb = prep.build_system()
    return evb, prep


# ------------------------------------------------------------------------------------------------
# FF / charge mismatch guard (the safety net)
# ------------------------------------------------------------------------------------------------
def _sub_nb_params(system: openmm.System, topology) -> dict:
    """{atom_index: (charge_e, sigma_nm, epsilon_kJ)} for every SUB atom in `system`."""
    nb = max((f for f in system.getForces() if isinstance(f, openmm.NonbondedForce)),
             key=lambda f: f.getNumParticles())
    out = {}
    for a in topology.atoms():
        if a.residue.name == "SUB":
            q, s, e = nb.getParticleParameters(a.index)
            out[a.index] = (q.value_in_unit(unit.elementary_charge),
                            s.value_in_unit(unit.nanometer),
                            e.value_in_unit(unit.kilojoule_per_mole))
    return out


def guard_reconstruction_matches_bundle(evb: EVBSystem, bundle_path: Path, strict: bool) -> dict:
    """Compare the reconstructed SUB per-atom (charge, sigma, epsilon) against the GS bundle's OWN stored
    per-state systems. On mismatch beyond tolerance it WARNS loudly and continues (the caller may know what
    they are doing); pass strict=True to raise instead. Surfaces a wrong FF or a swapped ligand-charge set
    (RESP<->OPLS) rather than letting it slip through silently."""
    pb = PreparedBundle.from_parameter_bundle_json(bundle_path / "parameter_bundle.json", base_dir=bundle_path)
    bundle_xmls = pb.state_system_xml_paths()
    recon = evb._get_state_systems()
    worst = {"dq": 0.0, "dsigma": 0.0, "deps": 0.0, "where": None}
    for state in evb.state_names:
        top = evb._states[state].topology
        bsys = openmm.XmlSerializer.deserialize(Path(bundle_xmls[state]).read_text())
        bpar = _sub_nb_params(bsys, top)
        rpar = _sub_nb_params(recon[state], top)
        if set(bpar) != set(rpar):
            raise RuntimeError(f"SUB atom-index set differs between reconstruction and bundle in '{state}'")
        for i in bpar:
            (qb, sb, eb), (qr, sr, er) = bpar[i], rpar[i]
            dq, ds, de = abs(qb - qr), abs(sb - sr), abs(eb - er)
            for key, val, ref in (("dq", dq, worst["dq"]), ("dsigma", ds, worst["dsigma"]), ("deps", de, worst["deps"])):
                if val > ref:
                    worst[key] = val
                    if key == "dq":
                        worst["where"] = (state, i, f"q bundle={qb:+.4f} recon={qr:+.4f}")
    ok = worst["dq"] <= TOL_Q and worst["dsigma"] <= TOL_SIGMA and worst["deps"] <= TOL_EPS
    msg = (f"FF/CHARGE GUARD: max SUB |dq|={worst['dq']:.2e} e (tol {TOL_Q}), "
           f"|dsigma|={worst['dsigma']:.2e} nm (tol {TOL_SIGMA}), |deps|={worst['deps']:.2e} kJ/mol "
           f"(tol {TOL_EPS}); worst charge atom: {worst['where']}")
    if not ok:
        full = ("FORCE-FIELD / CHARGE MISMATCH -- the parameters used to rebuild this droplet do NOT match "
                f"the ground-state bundle that was actually sampled.\n  {msg}\n  Carving with a different FF "
                "or ligand-charge set (e.g. RESP vs OPLS) than the GS run would corrupt the FEP unless this "
                "is deliberate. Continuing anyway; pass --strict-ff to make this a hard error.")
        if strict:
            raise RuntimeError(full)
        print(f"[carve][WARNING] {full}", flush=True)
    else:
        print(f"[carve] {msg} -> OK (reconstruction matches the sampled bundle)", flush=True)
    return worst


# ------------------------------------------------------------------------------------------------
# frame handling + carve
# ------------------------------------------------------------------------------------------------
_SOLV_RES = {"HOH", "WAT", "TIP3", "SOD", "CLA", "NA", "CL", "POT", "K"}


def _read_frame_nm(dcd: Path, topology_pdb: Path, index: int):
    """Return (positions_nm (N,3) float, box_lengths_nm (3,) float) for one DCD frame, PROPERLY IMAGED.

    The GS complex is a multi-chain assembly (BsCM homotrimer + SUB at a subunit interface) and the raw
    DCD is wrapped, so a solute straddling a periodic boundary gives a bogus centroid and a misplaced
    (under-solvated) carve sphere. Fix: mdtraj image_molecules anchored on ONE protein chain makes the
    whole complex whole and images the other chains + SUB + waters to their nearest image relative to it
    -- so the SUB centroid is correct and the sphere is water-filled. (Same step that de-artifacted the
    VMD view.) After this the coordinates are non-periodic-consistent; no further per-atom re-imaging.
    """
    import mdtraj as md
    fr = md.load_frame(str(dcd), index=index, top=str(topology_pdb))
    if fr.unitcell_lengths is None:
        raise RuntimeError("frame has no box vectors -- cannot re-image")
    # Anchor on SUB: image_molecules makes every molecule whole and shifts the protein chains + waters +
    # ions to their nearest image AROUND THE LIGAND. SUB sits at a subunit interface, so anchoring on a
    # protein chain would leave SUB off-centre in the imaging box and split its surrounding waters across
    # the far face (-> under-solvated sphere). Anchoring on SUB centres the neighbourhood the carve needs.
    anchor = set(a for a in fr.topology.atoms if a.residue.name == "SUB")
    if anchor:
        fr.image_molecules(inplace=True, anchor_molecules=[anchor])
    xyz = np.asarray(fr.xyz[0], float)                                       # nm, imaged
    box = np.asarray(fr.unitcell_lengths[0], float)                         # nm, orthorhombic
    return xyz, box


def _inject_frame(evb: EVBSystem, positions_nm: np.ndarray) -> None:
    """Overwrite EVERY state's positions with this frame (EVBState is a frozen dataclass -> new instance)
    and rebuild the modellers."""
    q = tuple(openmm.Vec3(float(r[0]), float(r[1]), float(r[2])) for r in positions_nm)
    for s in evb.state_names:
        st = evb._states[s]
        n = st.topology.getNumAtoms()
        if n != len(q):
            raise RuntimeError(f"frame has {len(q)} atoms but state '{s}' topology has {n}")
        new = EVBState(path=st.path, topology=st.topology, positions=q)
        evb._states[s] = new
        setattr(evb, s, new)
    evb._build_residue_targets()


def _sub_centroid_nm(evb: EVBSystem) -> np.ndarray:
    return np.asarray(substrate_center_nm(evb, "SUB"), float)


def carve_one_frame(evb: EVBSystem, prep: EVBPreparation, mapping: dict, xyz_nm, box_nm,
                    radius_a: float, cutoff_nm: float, out_dir: Path, neutralize_threshold_e: float):
    half_min_box = float(box_nm.min()) / 2.0
    if radius_a / 10.0 > half_min_box - 0.1:
        raise RuntimeError(
            f"R={radius_a} A exceeds min(box)/2={half_min_box*10:.1f} A -- PBC images would contaminate "
            "the carve. Shrink R or use a bigger GS box.")

    _inject_frame(evb, xyz_nm)                              # xyz already imaged in _read_frame_nm
    center = _sub_centroid_nm(evb)                          # correct now (complex is whole)

    summary = evb.carve_scaas_sphere_states(
        solvent_radius_angstrom=radius_a,
        center=openmm.Vec3(*center) * unit.nanometer,
        rebuild_forces=False,
    )
    counts = {k: int(v) for k, v in summary.get("state_atom_counts", {}).items()}

    # serialize the carved droplet with the SAME prep. The atom_mapping MUST be regenerated over the
    # CARVED (renumbered, water-dropped) topology -- reusing the pre-carve full-CIF map would carry stale
    # water refs that from_prepared_bundle (the FEP loader) rejects. complete_atom_mapping({}) builds a
    # fresh full identity map from the carved topology (protein/SUB-by-name/water/ions all map identity).
    prep.atom_mapping = cfg.complete_atom_mapping(evb, {})
    bundle = prep.serialize(evb, output_directory=out_dir, write_bundle_json=True)

    # neutralize bare charges outside the sphere in the written XMLs
    radius_nm = radius_a / 10.0
    nrep = None
    for entry in bundle.prepared_states:
        s = entry.state_name
        xmlp = Path(entry.system_xml_path)
        system = openmm.XmlSerializer.deserialize(xmlp.read_text())
        pos = [[v.x, v.y, v.z] for v in evb._states[s].positions]
        rep = neutralize_system_outside_sphere(
            system, evb._states[s].topology, pos, center, radius_nm,
            reactive_names={"SUB"}, threshold_e=neutralize_threshold_e)
        xmlp.write_text(openmm.XmlSerializer.serialize(system))
        nrep = nrep or rep

    meta = {
        "solvation_mode": "scaas_sphere_carved",
        "sphere_radius_angstrom": float(radius_a),
        "sphere_center_nm": [float(c) for c in center],
        "nonbonded_cutoff_nm": float(cutoff_nm),
        "reference_state": evb._evb_system_source_state,
        "state_atom_counts": counts,
        "water_model": "tip3p",
        "periphery": "freeze+neutralize",
        "carved_from": "ground-state PBC frame",
        "fep_alpha_kcal_mol": ALPHA_KCAL, "fep_h12_kcal_mol": H12_KCAL,
        "n_water_dropped": int(summary["n_water_dropped"]),
        "n_ions_replaced_with_water": int(summary["n_ions_replaced_with_water"]),
        "neutralization": {k: nrep[k] for k in
                           ("n_residues_outside", "n_neutralized", "net_charge_removed_e")} if nrep else {},
    }
    (out_dir / "scaas_metadata.json").write_text(json.dumps(meta, indent=2, sort_keys=True))
    if nrep is not None:   # standard enzyme-droplet artifact; also lets verify_droplet_solvation auto-detect
        (out_dir / "neutralization_report.json").write_text(
            json.dumps({k: (float(v) if isinstance(v, (int, float)) else v) for k, v in nrep.items()},
                       indent=2, default=str))

    src = evb._evb_system_source_state
    seed = np.asarray([[v.x, v.y, v.z] for v in evb._states[src].positions], float)
    np.save(out_dir / "seed_positions.npy", seed)
    return counts, meta


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--gs-dcd", type=Path, required=True, help="ground-state periodic DCD")
    p.add_argument("--gs-topology", type=Path, required=True, help="topology.pdb written next to the DCD")
    p.add_argument("--periodic-bundle", type=Path, required=True, help="bundle_periodic_opls_enz dir")
    p.add_argument("--endpoint", choices=["reactant", "product"], required=True,
                   help="which diabat this GS run sampled (forward FEP seeds from reactant frames)")
    p.add_argument("--frame-index", type=int, default=None, help="carve a single frame")
    p.add_argument("--stride", type=int, default=None, help="carve every Nth frame instead")
    p.add_argument("--first-frame", type=int, default=0, help="with --stride: first frame to carve")
    p.add_argument("--radius-angstrom", type=float, default=30.0)      # matches prepare_enzyme_droplet
    p.add_argument("--cutoff-nm", type=float, default=2.0)
    p.add_argument("--constraints", choices=["none", "hbonds", "hangles"], default="hbonds")
    p.add_argument("--neutralize-threshold-e", type=float, default=0.1)
    p.add_argument("--force-field", default="auto",
                   help="'auto' (default) reads the GS bundle's recorded FF; pass opls-aam/amber14 to "
                        "override -- a disagreement with the bundle is WARNED (not blocked) unless --strict-ff.")
    p.add_argument("--verify-ff", action="store_true",
                   help="OPT-IN: rebuild + compare the reconstructed SUB (charge+LJ) against the bundle's "
                        "stored systems. Off by default so the carve isn't delayed -- the FF is already "
                        "auto-matched from the bundle. Use when overriding --force-field or to double-check.")
    p.add_argument("--strict-ff", action="store_true",
                   help="make an FF override / --verify-ff mismatch a HARD error instead of a warning")
    p.add_argument("--out-dir", type=Path, required=True, help="parent dir; one subdir per carved frame")
    a = p.parse_args()

    # resolve + assert the force field against what the GS bundle was sampled with
    bundle_ff = _bundle_force_field(a.periodic_bundle)
    if a.force_field == "auto":
        force_field = bundle_ff
    else:
        force_field = a.force_field
        if force_field != bundle_ff:
            note = (f"you requested --force-field {force_field} but the GS bundle was sampled with "
                    f"'{bundle_ff}' -- the carved droplet will NOT match the ground state unless deliberate.")
            if a.strict_ff:
                raise SystemExit(f"[carve] FF MISMATCH: {note} (remove --strict-ff to proceed anyway)")
            print(f"[carve][WARNING] FF override: {note} Continuing.", flush=True)
    print(f"[carve] GS bundle force field = '{bundle_ff}'; carving with '{force_field}'", flush=True)

    cifs = _state_cifs(a.periodic_bundle)
    mapping = _full_cif_atom_mapping(cifs)
    cache = a.out_dir / "openff_cache"

    import mdtraj as md
    n_frames = int(md.load(str(a.gs_dcd), top=str(a.gs_topology)).n_frames)
    if a.frame_index is not None:
        indices = [a.frame_index]
    elif a.stride is not None:
        indices = list(range(a.first_frame, n_frames, a.stride))
    else:
        raise SystemExit("give --frame-index or --stride")
    print(f"[carve] {len(indices)} frame(s) of {n_frames} from {a.gs_dcd.name} "
          f"(endpoint={a.endpoint}, R={a.radius_angstrom} A)", flush=True)

    a.out_dir.mkdir(parents=True, exist_ok=True)

    # ---- OPT-IN verification only (--verify-ff): an extra pristine build + per-atom SUB compare.
    #      The default path skips this entirely so nothing extra is computed -- the FF is already
    #      auto-matched from the bundle above. ----
    if a.verify_ff:
        evb0, _ = build_pathA(cifs, mapping, force_field, a.constraints, cache)
        guard_reconstruction_matches_bundle(evb0, a.periodic_bundle, a.strict_ff)
        del evb0
    else:
        print("[carve] FF auto-matched from bundle; skipping per-atom verification "
              "(pass --verify-ff to double-check).", flush=True)

    for i in indices:
        frame_dir = a.out_dir / f"{a.endpoint}_frame{i:05d}"
        frame_dir.mkdir(parents=True, exist_ok=True)
        xyz, box = _read_frame_nm(a.gs_dcd, a.gs_topology, i)
        evb, prep = build_pathA(cifs, mapping, force_field, a.constraints, cache)   # fresh (carve mutates)
        counts, meta = carve_one_frame(
            evb, prep, mapping, xyz, box, a.radius_angstrom, a.cutoff_nm, frame_dir,
            a.neutralize_threshold_e)
        print(f"[carve] frame {i:5d} -> {frame_dir.name}: atoms/state={counts} "
              f"water_dropped={meta['n_water_dropped']} ion->water={meta['n_ions_replaced_with_water']}",
              flush=True)
    print(f"[carve] DONE -> {a.out_dir}", flush=True)


if __name__ == "__main__":
    main()
