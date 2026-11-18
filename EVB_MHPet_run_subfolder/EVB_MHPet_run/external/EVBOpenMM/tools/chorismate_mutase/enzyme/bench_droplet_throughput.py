"""Minimal steady-state throughput bench for the SCAAS enzyme droplet (OPLS). Loads the bundle,
enables SCAAS at lambda=1, HMR 2 fs, warms up, then times a fixed MD block and prints ns/day.
Used to measure single-replica GPU utilization and multi-replica-per-GPU packing efficiency."""
import argparse, json, sys, time
from pathlib import Path
import openmm
from openmm import app, unit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "src")); sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE))
from evbopenmm import EVBSystem                       # noqa: E402
from evbopenmm.prep import PreparedBundle             # noqa: E402
import chorismate_config as cfg                       # noqa: E402
from run_enzyme_droplet_fep import enzyme_morse_map   # noqa: E402


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--bundle", type=Path, required=True)
    p.add_argument("--warmup-steps", type=int, default=1000)
    p.add_argument("--timed-steps", type=int, default=4000)
    p.add_argument("--timestep-fs", type=float, default=2.0)
    p.add_argument("--tag", default="")
    a = p.parse_args()

    meta = json.loads((a.bundle / "scaas_metadata.json").read_text())
    bundle = PreparedBundle.from_parameter_bundle_json(a.bundle / "parameter_bundle.json", base_dir=a.bundle)
    evb = EVBSystem.from_prepared_bundle(
        bundle, softpair_parameters_by_atom_type=dict(cfg.SOFTPAIR_PARAMETERS),
        reactive_morse_parameters=enzyme_morse_map(), reactive_residue_names={"SUB"})
    cfg.finish_droplet_forces(evb, meta, morse_map_override=enzyme_morse_map())
    scaffold = evb._evb_system_scaffold
    evb.apply_hydrogen_mass_repartitioning(3.0)
    center = openmm.Vec3(*meta["sphere_center_nm"]) * unit.nanometer
    evb.enable_scaas(solvent_radius_angstrom=float(meta["sphere_radius_angstrom"]), center=center,
                     temperature=300.0, radial_wall_type="q6_morse",
                     polarisation_force_kcal_mol_rad2=5.0, pol_update_steps=100, backend="cpp")
    top = evb._modellers[evb._evb_system_source_state].topology
    integ = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 5.0 / unit.picosecond, a.timestep_fs * unit.femtosecond)
    plat = openmm.Platform.getPlatformByName("CUDA"); props = {"Precision": "mixed"}
    sim = app.Simulation(top, scaffold, integ, plat, props)
    sim.context.setPositions(evb.evb_initial_positions)
    evb.set_state_lambdas(sim, 1.0)
    sim.minimizeEnergy(maxIterations=2000)
    sim.minimizeEnergy(tolerance=10 * unit.kilojoule_per_mole / unit.nanometer)  # clear OPLS clash
    evb.attach_scaas(sim, initialize=True)
    sim.context.setVelocitiesToTemperature(300.0 * unit.kelvin, 1)
    integ.setStepSize(0.5 * unit.femtosecond); sim.step(1000)          # gentle settle
    integ.setStepSize(a.timestep_fs * unit.femtosecond); sim.step(a.warmup_steps)
    t0 = time.time(); sim.step(a.timed_steps); dt = time.time() - t0
    ns = a.timed_steps * a.timestep_fs * 1e-6
    nsday = ns / dt * 86400
    print(f"[bench{a.tag}] {a.timed_steps} steps in {dt:.1f}s  ->  {a.timed_steps/dt:.0f} steps/s  {nsday:.1f} ns/day", flush=True)


if __name__ == "__main__":
    main()
