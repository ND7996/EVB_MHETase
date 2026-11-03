"""Full-system MHETase mapping-FEP runner using the checked-out EVBOpenMM API.

The runner is fail-closed: it requires a reviewed config, audited R/P PDB/System
pairs, a complete map and a reviewed EVB fit record, plus the explicit --run flag.
No force-field preparation or parameter guessing is performed here.
"""
from __future__ import annotations
import argparse
import json
import math
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = Path(os.environ.get("EVBOPENMM_SRC", r"D:\EVBOpenMM\src"))
for item in (SOURCE, HERE):
    if str(item) not in sys.path:
        sys.path.insert(0, str(item))
from build_mhetase_evb import build_mhetase_evb_from_parameter_record


def resolve(base: Path, value: str) -> Path:
    path = Path(value).expanduser()
    return (base / path).resolve() if not path.is_absolute() else path.resolve()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=HERE / "mhetase_mapping_fep_run.template.json")
    parser.add_argument("--run", action="store_true", help="Explicitly permit mapping-FEP sampling after all gates pass.")
    args = parser.parse_args()
    config_path = args.config.resolve()
    config = json.loads(config_path.read_text(encoding="utf-8"))
    if config.get("schema") != "mhetase_mapping_fep_run_v1":
        raise ValueError("Unsupported mapping-FEP config schema")
    if config.get("status") != "reviewed_ready":
        raise RuntimeError("Config is blocked until structures, Systems, EVB fit, and sampling protocol are reviewed")
    if not args.run:
        raise RuntimeError("No sampling launched. Pass --run only after review and authorization.")

    base = config_path.parent
    inputs = {name: resolve(base, value) for name, value in config["inputs"].items()}
    required = ("r_pdb", "p_pdb", "r_system", "p_system", "mapping", "qm_region", "parameters")
    for name in required:
        if name not in inputs or not inputs[name].is_file():
            raise FileNotFoundError(f"Missing required {name} input: {inputs.get(name)}")

    import openmm
    from openmm import app, unit
    parsed = {}
    water_names = set(config.get("water_residue_names", ["HOH", "WAT", "SOL", "TIP3", "TIP3P"]))
    min_waters = int(config.get("minimum_bulk_water_molecules", 100))
    if min_waters < 1:
        raise ValueError("minimum_bulk_water_molecules must be positive")
    for label in ("r", "p"):
        pdb = app.PDBFile(str(inputs[f"{label}_pdb"]))
        system = openmm.XmlSerializer.deserialize(inputs[f"{label}_system"].read_text(encoding="utf-8"))
        atoms = list(pdb.topology.atoms())
        if len(atoms) != system.getNumParticles():
            raise ValueError(f"{label.upper()} System particle count does not match PDB atoms")
        water_residues = {atom.residue.index for atom in atoms if atom.residue.name in water_names}
        if len(water_residues) < min_waters:
            raise ValueError(f"{label.upper()} has {len(water_residues)} water residues; {min_waters} required")
        if not system.usesPeriodicBoundaryConditions():
            raise ValueError(f"{label.upper()} System is not periodic")
        parsed[label] = (pdb, system)

    rbox = [[v.value_in_unit(unit.nanometer) for v in vector] for vector in parsed["r"][1].getDefaultPeriodicBoxVectors()]
    pbox = [[v.value_in_unit(unit.nanometer) for v in vector] for vector in parsed["p"][1].getDefaultPeriodicBoxVectors()]
    if any(abs(float(rbox[i][j]) - float(pbox[i][j])) > 1e-5 for i in range(3) for j in range(3)):
        raise ValueError("R/P periodic boxes differ; reconcile to a common EVB box")

    sampling = config["sampling"]
    schedule = sampling["lambda_schedule"]
    if len(schedule) < 3 or schedule[0] != {"R": 1.0, "P": 0.0} or schedule[-1] != {"R": 0.0, "P": 1.0}:
        raise ValueError("Lambda schedule must include pure R and pure P endpoints and at least one interior window")
    for window in schedule:
        rlam, plam = float(window["R"]), float(window["P"])
        if min(rlam, plam) < 0 or max(rlam, plam) > 1 or abs(rlam + plam - 1) > 1e-8:
            raise ValueError(f"Invalid complementary lambda weights: {window}")
    for key in ("temperature_kelvin", "timestep_fs", "friction_per_ps", "equilibration_steps_per_window", "production_steps_per_window", "sample_interval_steps", "n_gap_bins", "min_points_per_bin"):
        value = sampling.get(key)
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value <= 0:
            raise ValueError(f"sampling.{key} must be a reviewed positive number")
    seeds = sampling.get("replica_seeds", [])
    if not seeds or len(set(seeds)) != len(seeds) or any(type(seed) is not int or seed < 0 for seed in seeds):
        raise ValueError("Provide unique nonnegative integer replica seeds")
    properties = sampling.get("platform_properties", {})
    if not isinstance(properties, dict):
        raise ValueError("platform_properties must be an object")
    out_root = resolve(base, config["output_directory"])
    scaffold_path = resolve(base, config["scaffold_output"])

    # The builder validates atom mapping/topology and serializes the force scaffold;
    # run_mapping_fep_evb_profile then performs actual sampling.
    evb = build_mhetase_evb_from_parameter_record(
        parameter_record_path=inputs["parameters"],
        r_pdb=inputs["r_pdb"], p_pdb=inputs["p_pdb"],
        r_system_xml=inputs["r_system"], p_system_xml=inputs["p_system"],
        output_system_xml=scaffold_path,
        mapping_path=inputs["mapping"], qm_region_path=inputs["qm_region"],
    )
    record = json.loads(inputs["parameters"].read_text(encoding="utf-8"))
    calibration = record["hamiltonian_calibration"]
    alpha = float(calibration["diabatic_offset_P_kcal_mol"]) - float(calibration["diabatic_offset_R_kcal_mol"])
    hij = float(calibration["coupling_RP_kcal_mol"])
    if not math.isfinite(alpha) or not math.isfinite(hij) or hij <= 0:
        raise ValueError("Invalid reviewed state offset or coupling in fit record")

    platform_name = sampling.get("platform_name")
    platform = openmm.Platform.getPlatformByName(platform_name) if platform_name else None
    for seed in seeds:
        out = out_root / f"replica_{seed}"
        if out.exists() and any(out.iterdir()):
            raise FileExistsError(f"Refusing to overwrite nonempty output directory: {out}")
        out.mkdir(parents=True, exist_ok=True)
        evb.run_mapping_fep_evb_profile(
            lambda_schedule=schedule,
            equilibration_steps=int(sampling["equilibration_steps_per_window"]),
            production_steps=int(sampling["production_steps_per_window"]),
            sample_interval=int(sampling["sample_interval_steps"]),
            n_gap_bins=int(sampling["n_gap_bins"]),
            min_points_per_bin=int(sampling["min_points_per_bin"]),
            alpha_kcal_mol=alpha, hij_kcal_mol=hij,
            temperature=float(sampling["temperature_kelvin"]),
            timestep=float(sampling["timestep_fs"]),
            friction=float(sampling["friction_per_ps"]), random_seed=seed,
            platform=platform, platform_properties=properties,
            output_directory=out,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
