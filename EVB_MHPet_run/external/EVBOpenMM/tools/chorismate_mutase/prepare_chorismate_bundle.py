"""Pre-parameterize the chorismate->prephenate EVB system once, locally, and
write a periodic-PME PreparedBundle for the cluster.

This is the **build-once-locally** step. It needs the OpenFF/RDKit stack
(EVBOpenMM's ``[openff]`` extra) to parameterize the two diabatic states from
their per-state SDFs and embed the RESP charges. The bundle it writes is shipped
to MN5, where ``run_chorismate_replica.py`` loads it via
``EVBSystem.from_prepared_bundle`` -- needing only OpenMM(+CUDA) + ``evbopenmm``,
**no OpenFF** (which segfaults on MN5).

Built with ``auto_build_forces=False`` so the cluster loader rebuilds the force
surface in periodic mode (see ``chorismate_config.finish_periodic_forces``). A
``pme_metadata.json`` sidecar carries the box vectors + cutoff so the runtime
needs no chemistry stack.

Usage (local, openff env)::

    python prepare_chorismate_bundle.py --output-dir bundle_periodic \
        --padding-nm 1.2 --cutoff-nm 1.0
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from openmm import app, unit

REPO_ROOT = Path(__file__).resolve().parents[2]
SRC = REPO_ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from evbopenmm.prep import EVBPreparation  # noqa: E402

import chorismate_config as cfg  # noqa: E402


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output-dir", type=Path, required=True,
                   help="Periodic bundle directory (parameter_bundle.json + pme_metadata.json).")
    p.add_argument("--padding-nm", type=float, default=1.2,
                   help="Solvent padding for the periodic box.")
    p.add_argument("--cutoff-nm", type=float, default=1.0,
                   help="Real-space nonbonded cutoff (PME handles long range).")
    p.add_argument("--constraints", choices=["none", "hbonds", "hangles"], default="none",
                   help="Bond constraints baked into the per-state systems (HBonds enables 1-2 fs; "
                        "reactive heavy-atom Morse bonds stay flexible).")
    p.add_argument("--inputs-dir", type=Path, default=None,
                   help="Override chorismate_config.INPUTS (reactant/product.pdb + SDFs + RESP). "
                        "Use evb_inputs_3R4R for the corrected-stereo aqueous comparison.")
    p.add_argument("--force-field", choices=["amber14", "opls-aam"], default="amber14",
                   help="amber14 = RESP-charge SDFs (legacy). opls-aam = genuine full OPLS: OPLS "
                        "protein + OPLS ligand LJ/bonded (ffld override) + preset OPLS charges.")
    p.add_argument("--verbose", action="store_true")
    return p.parse_args()


def main() -> None:
    args = parse_args()
    if args.inputs_dir is not None:
        cfg.INPUTS = args.inputs_dir          # geometry + params source for cfg.state_inputs/ligand_sdf_files
        print(f"[cm.prepare] INPUTS overridden -> {cfg.INPUTS}")
    output_dir: Path = args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    cache = output_dir / "openff_cache"
    cache.mkdir(parents=True, exist_ok=True)

    create_system_options = {}
    if args.constraints == "hbonds":
        create_system_options["constraints"] = app.HBonds
    elif args.constraints == "hangles":
        create_system_options["constraints"] = app.HAngles

    opls = args.force_field == "opls-aam"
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
        auto_build_forces=False,  # cluster loader rebuilds in periodic mode
        verbose=args.verbose,
        create_system_options=create_system_options,
    )

    evb_system = prep.build_system()
    solvation = evb_system.solvate_periodic_box_states(
        padding=args.padding_nm * unit.nanometer,
        neutralize=True,
        nonbonded_cutoff=args.cutoff_nm,
        rebuild_forces=False,
    )

    # Waters/ions were added; extend the mapping to all atoms before serialize.
    prep.atom_mapping = cfg.complete_atom_mapping(evb_system, cfg.solute_atom_mapping())
    bundle = prep.serialize(evb_system, output_directory=output_dir, write_bundle_json=True)

    ref_state = evb_system._evb_system_source_state
    box = evb_system._states[ref_state].topology.getPeriodicBoxVectors()
    box_nm = [[float(box[i][j].value_in_unit(unit.nanometer)) for j in range(3)] for i in range(3)]

    metadata_path = output_dir / "pme_metadata.json"
    metadata_path.write_text(
        json.dumps(
            {
                "electrostatics_mode": solvation.get("electrostatics_mode", "per_state"),
                "ewald_error_tolerance": float(solvation.get("ewald_error_tolerance", 5e-4)),
                "nonbonded_cutoff_nm": float(args.cutoff_nm),
                "padding_nm": float(args.padding_nm),
                "box_vectors_nm": box_nm,
                "net_charge_e": float(solvation.get("net_charge_e", 0.0)),
                "reference_state": ref_state,
            },
            indent=2,
            sort_keys=True,
        )
    )

    print(f"[cm.prepare] periodic bundle written: {output_dir / 'parameter_bundle.json'}")
    print(f"[cm.prepare] box (nm diag): {[round(box_nm[i][i], 2) for i in range(3)]}  cutoff={args.cutoff_nm} nm")
    print(f"[cm.prepare] net charge (e): {solvation.get('net_charge_e', 0.0)}")
    print(f"[cm.prepare] pme metadata: {metadata_path}")
    for entry in bundle.prepared_states:
        print(f"  state '{entry.state_name}' -> {entry.system_xml_path}")


if __name__ == "__main__":
    main()
