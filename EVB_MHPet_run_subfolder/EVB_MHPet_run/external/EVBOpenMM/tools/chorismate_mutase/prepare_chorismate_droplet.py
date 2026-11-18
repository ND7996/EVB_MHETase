"""Build-once-locally: write a SCAAS spherical-droplet PreparedBundle for the cluster.

Droplet analogue of prepare_chorismate_bundle.py. Needs OpenFF (local openmm env);
the bundle it writes reconstructs on MN5 with only OpenMM(+CUDA)+evbopenmm via
EVBSystem.from_prepared_bundle + chorismate_config.finish_droplet_forces + enable_scaas
(no OpenFF at runtime). A scaas_metadata.json sidecar carries the sphere center/radius
+ nonbonded cutoff so the runtime needs no chemistry stack.

Usage (local, openff env):
    python prepare_chorismate_droplet.py --output-dir bundle_droplet_3R4R \
        --inputs-dir evb_inputs_3R4R --radius-a 18.0 --cutoff-nm 4.0
"""
from __future__ import annotations
import argparse, json, sys
from pathlib import Path
from openmm import unit

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from evbopenmm.prep import EVBPreparation  # noqa: E402
import chorismate_config as cfg  # noqa: E402


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--inputs-dir", type=Path, default=Path("evb_inputs_3R4R"))
    p.add_argument("--radius-a", type=float, default=18.0, help="droplet radius (Angstrom)")
    p.add_argument("--cutoff-nm", type=float, default=4.0, help="CutoffNonPeriodic cutoff; >= droplet diameter")
    p.add_argument("--constraints", choices=["none", "hbonds", "hangles"], default="hbonds")
    p.add_argument("--force-field", choices=["amber14", "opls-aam"], default="amber14",
                   help="amber14 = RESP-charge SDFs (legacy). opls-aam = genuine full OPLS: OPLS "
                        "protein + OPLS ligand LJ/bonded (ffld override) + preset OPLS charges.")
    p.add_argument("--verbose", action="store_true")
    a = p.parse_args()

    cfg.INPUTS = a.inputs_dir
    out = a.output_dir; out.mkdir(parents=True, exist_ok=True)
    cache = out / "openff_cache"; cache.mkdir(parents=True, exist_ok=True)

    from openmm import app
    cso = {}
    if a.constraints == "hbonds":
        cso["constraints"] = app.HBonds
    elif a.constraints == "hangles":
        cso["constraints"] = app.HAngles

    opls = a.force_field == "opls-aam"
    prep = EVBPreparation(
        state_inputs=cfg.state_inputs(),
        atom_mapping=cfg.solute_atom_mapping(),
        ligand_charges=dict(cfg.LIGAND_CHARGES),
        ligand_sdf_files=cfg.ligand_sdf_files_opls() if opls else cfg.ligand_sdf_files(),
        ligand_ffld_files=cfg.ligand_ffld_files() if opls else None,
        force_field="opls-aam" if opls else "amber14",
        reactive_morse_parameters=cfg.morse_map(),
        softpair_parameters_by_atom_type=dict(cfg.SOFTPAIR_PARAMETERS),
        parameterization_output=cache,
        auto_build_forces=False,          # cluster loader rebuilds via finish_droplet_forces
        verbose=a.verbose,
        create_system_options=cso,
    )
    evb = prep.build_system()
    sol = evb.solvate_scaas_sphere_states(
        solvent_radius_angstrom=a.radius_a, model="tip3p",
        sphere_buffer_angstrom=2.0, neutralize=False, ionic_strength=None,
        rebuild_forces=False)

    prep.atom_mapping = cfg.complete_atom_mapping(evb, cfg.solute_atom_mapping())
    bundle = prep.serialize(evb, output_directory=out, write_bundle_json=True)

    center_nm = [float(x) for x in sol["sphere_center_nm"]]
    meta = {
        "solvation_mode": "scaas_sphere",
        "sphere_radius_angstrom": float(a.radius_a),
        "sphere_center_nm": center_nm,
        "nonbonded_cutoff_nm": float(a.cutoff_nm),
        "reference_state": evb._evb_system_source_state,
        "state_atom_counts": {k: int(v) for k, v in sol.get("state_atom_counts", {}).items()},
        "water_model": "tip3p",
        "force_field": a.force_field,
    }
    (out / "scaas_metadata.json").write_text(json.dumps(meta, indent=2, sort_keys=True))
    print(f"[cm.droplet] bundle -> {out/'parameter_bundle.json'}")
    print(f"[cm.droplet] scaas_metadata: radius={a.radius_a} A center_nm={[round(c,3) for c in center_nm]} "
          f"cutoff={a.cutoff_nm} nm atoms={meta['state_atom_counts']}")
    for entry in bundle.prepared_states:
        print(f"  state '{entry.state_name}' -> {entry.system_xml_path}")


if __name__ == "__main__":
    main()
