"""Build the BsCM enzyme + chorismate 2-state EVB system (periodic PME bundle).

Reuses the aqueous chemistry (Morse / soft-pair / per-state SDFs+RESP from
chorismate_config) but on the assembled enzyme complexes reactant.pdb/product.pdb
(protein ff14SB + SUB ligand on chain L). First validates the build with
check_forcefield_consistency (protein/solvent FF identical across diabatic states),
then optionally solvates + serializes the periodic bundle.
"""
from __future__ import annotations
import argparse
import json
import sys
from pathlib import Path

from openmm import app, unit

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
sys.path.insert(0, str(REPO_ROOT / "src"))
sys.path.insert(0, str(HERE.parent))          # chorismate_config
from evbopenmm.prep import EVBPreparation       # noqa: E402
from evbopenmm.models import MorseBondParameter  # noqa: E402
import chorismate_config as cfg                  # noqa: E402


def enzyme_state_inputs(inputs_dir=HERE):
    return {"reactant": str(inputs_dir / "reactant.pdb"), "product": str(inputs_dir / "product.pdb")}


def enzyme_atom_mapping(inputs_dir=HERE):
    """Identity map over ALL atoms (protein + SUB), zipped by atom order (both PDBs
    share protein coords + SUB atom names)."""
    def refs(state, pdb):
        return [(state, a.residue.chain.id, int(a.residue.id), a.name)
                for a in app.PDBFile(pdb).topology.atoms()]
    return dict(zip(refs("reactant", str(inputs_dir / "reactant.pdb")),
                    refs("product", str(inputs_dir / "product.pdb"))))


def enzyme_morse_map():
    """Same QM Morse params as aqueous, but SUB is on chain L here (not A)."""
    P = lambda n: ("product", "L", 1, n)
    return {
        (P("C4"), P("O3")): MorseBondParameter(r0_nm=0.1437, de_kj_mol=212.9, alpha_per_nm=24.07),
        (P("C2"), P("C6")): MorseBondParameter(r0_nm=0.1565, de_kj_mol=293.7, alpha_per_nm=18.57),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output-dir", type=Path, default=HERE / "bundle_enzyme")
    ap.add_argument("--inputs-dir", type=Path, default=HERE,
                    help="Dir with reactant.pdb/product.pdb (e.g. a docked-pose subdir).")
    ap.add_argument("--padding-nm", type=float, default=1.2)
    ap.add_argument("--cutoff-nm", type=float, default=1.0)
    ap.add_argument("--constraints", choices=["none", "hbonds", "hangles"], default="none",
                    help="Bond constraints baked into the per-state systems (-> scaffold merges the "
                         "common X-H constraints; reactive heavy-atom bonds stay flexible). "
                         "hbonds enables 1-2 fs; pair with --hydrogen-mass-amu for 4 fs.")
    ap.add_argument("--hydrogen-mass-amu", type=float, default=0.0,
                    help="Hydrogen mass repartitioning target (e.g. 4.0). 0 = off. Mass is pulled "
                         "from the bonded heavy atom; reactive atoms carry no H so are untouched.")
    ap.add_argument("--solvate", action="store_true", help="also solvate + serialize the bundle")
    args = ap.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    cache = args.output_dir / "openff_cache"; cache.mkdir(exist_ok=True)

    create_system_options = {}
    if args.constraints == "hbonds":
        create_system_options["constraints"] = app.HBonds
    elif args.constraints == "hangles":
        create_system_options["constraints"] = app.HAngles
    if args.hydrogen_mass_amu > 0.0:
        create_system_options["hydrogenMass"] = args.hydrogen_mass_amu * unit.dalton

    prep = EVBPreparation(
        state_inputs=enzyme_state_inputs(args.inputs_dir),
        atom_mapping=enzyme_atom_mapping(args.inputs_dir),
        ligand_charges=dict(cfg.LIGAND_CHARGES),
        ligand_sdf_files=cfg.ligand_sdf_files(),
        reactive_morse_parameters=enzyme_morse_map(),
        softpair_parameters_by_atom_type=dict(cfg.SOFTPAIR_PARAMETERS),
        parameterization_output=cache,
        auto_build_forces=False,
        create_system_options=create_system_options,
    )
    print("[enz] building EVB system (protein ff14SB + SUB OpenFF/RESP)...", flush=True)
    evb = prep.build_system()
    print(f"[enz] built: states={evb.state_names}", flush=True)

    # FF-consistency guard: protein/solvent params identical across diabatic states
    report = evb.check_forcefield_consistency(raise_on_mismatch=False)
    print(f"[enz] ff-consistency: {report['n_atoms']} atoms, {report['n_reactive_atoms']} reactive, "
          f"consistent={report['consistent']}", flush=True)
    if not report["consistent"]:
        print("  first mismatch:", (report["state_mismatches"] + report["reference_mismatches"])[0])

    if not args.solvate:
        print("[enz] build-only (skip solvation). Re-run with --solvate to write the bundle.")
        return

    solv = evb.solvate_periodic_box_states(
        padding=args.padding_nm * unit.nanometer, neutralize=True,
        nonbonded_cutoff=args.cutoff_nm, rebuild_forces=False)
    prep.atom_mapping = cfg.complete_atom_mapping(evb, enzyme_atom_mapping())
    prep.serialize(evb, output_directory=args.output_dir, write_bundle_json=True)
    box = evb._states[evb._evb_system_source_state].topology.getPeriodicBoxVectors()
    box_nm = [[float(box[i][j].value_in_unit(unit.nanometer)) for j in range(3)] for i in range(3)]
    (args.output_dir / "pme_metadata.json").write_text(json.dumps({
        "electrostatics_mode": solv.get("electrostatics_mode", "per_state"),
        "ewald_error_tolerance": float(solv.get("ewald_error_tolerance", 5e-4)),
        "nonbonded_cutoff_nm": float(args.cutoff_nm), "padding_nm": float(args.padding_nm),
        "box_vectors_nm": box_nm, "net_charge_e": float(solv.get("net_charge_e", 0.0)),
        "reference_state": evb._evb_system_source_state}, indent=2, sort_keys=True))
    print(f"[enz] bundle written: {args.output_dir}  box(nm diag)={[round(box_nm[i][i],1) for i in range(3)]}  "
          f"net_charge={solv.get('net_charge_e', 0.0)}")


if __name__ == "__main__":
    main()
