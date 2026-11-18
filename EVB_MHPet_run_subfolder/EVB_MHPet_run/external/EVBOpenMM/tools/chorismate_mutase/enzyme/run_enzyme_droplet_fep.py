"""BsCM enzyme SCAAS-droplet EVB mapping-FEP (freeze+neutralize periphery).

Enzyme analogue of ../run_droplet_fep.py: identical SCAAS runtime (finish_droplet_forces
+ enable_scaas: q6_morse radial wall on water, shell_fix_force freezes protein beyond R
and soft-restrains the outer shell), but uses the ENZYME Morse map (SUB on chain L) and
the enzyme droplet bundle. alpha/H12 are the WATER-calibrated values transferred with no
refit; they are post-hoc analysis params (no force) so a single value is fine for sampling.
"""
import argparse, json, sys
from pathlib import Path
import openmm
from openmm import app, unit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "src"))
sys.path.insert(0, str(HERE.parent))   # chorismate_config
sys.path.insert(0, str(HERE))          # enzyme_morse_map
from evbopenmm import EVBSystem                       # noqa: E402
from evbopenmm.prep import PreparedBundle             # noqa: E402
import chorismate_config as cfg                       # noqa: E402


def enzyme_morse_map():
    """QM Morse params for the enzyme (SUB on chain L). Defined inline (not imported from
    build_enzyme_bundle) so the FEP runtime never touches EVBPreparation/OpenFF, which the
    MN5 runtime env deliberately lacks. Import MorseBondParameter lazily, like chorismate_config."""
    from evbopenmm.models import MorseBondParameter
    P = lambda n: ("product", "L", 1, n)
    return {
        (P("C4"), P("O3")): MorseBondParameter(r0_nm=0.1437, de_kj_mol=212.9, alpha_per_nm=24.07),
        (P("C2"), P("C6")): MorseBondParameter(r0_nm=0.1565, de_kj_mol=293.7, alpha_per_nm=18.57),
    }


# HMR is now the library primitive EVBSystem.apply_hydrogen_mass_repartitioning() (validated,
# unit-tested); the old local apply_hmr helper was promoted upstream and removed here.


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--bundle", type=Path, required=True)
    p.add_argument("--lambda-start", type=float, default=1.0)
    p.add_argument("--lambda-end", type=float, default=0.0)
    p.add_argument("--lambda-step", type=float, default=-0.05)
    p.add_argument("--window-eq-ns", type=float, default=0.2)
    p.add_argument("--window-prod-ns", type=float, default=0.4)
    p.add_argument("--timestep-fs", type=float, default=1.0)
    p.add_argument("--hmass", type=float, default=0.0,
                   help="hydrogen-mass repartition target amu (e.g. 3.0 for 2 fs). 0 = off.")
    p.add_argument("--alpha-kcal-mol", type=float, default=112.0)  # water-droplet Aqvist calib (job 43069864, noc bundle)
    p.add_argument("--hij-kcal-mol", type=float, default=42.0)
    p.add_argument("--minimize-steps", type=int, default=500)
    p.add_argument("--solute-channel-cutoff-nm", type=float, default=None,
                   help="raise ONLY the per-state solute<->environment nonbonded cutoff to this "
                        "value (nm), leaving env<->env at the bundle cutoff. Removes the "
                        "reacting-dianion truncation (Wilkins/Brandsdal-style no-cutoff reacting "
                        "fragment). None = unchanged (bundle default 2.0 nm).")
    p.add_argument("--equilibrate-ns", type=float, default=0.0,
                   help="extra pre-FEP equilibration at lambda-start (graded heat-up handled upstream if 0)")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--seed-positions", type=Path, default=None,
                   help="NPY of full-system positions (nm) from a converged ground-state "
                        "equilibration (run_groundstate_droplet.py). If given, start from these "
                        "and SKIP the graded heat-up (the seed is already equilibrated) -- matches "
                        "the PME run_fep_replica.py protocol.")
    p.add_argument("--run-dir", type=Path, required=True)
    p.add_argument("--save-trajectory-ps", type=float, default=20.0,
                   help="write a continuous coordinates.dcd across all FEP windows every N ps "
                        "(+ topology.pdb) for endpoint decomposition / geometry inspection. "
                        "ON BY DEFAULT (20 ps) -- the geometry is the diagnostic; pass 0 to disable.")
    a = p.parse_args()

    meta = json.loads((a.bundle / "scaas_metadata.json").read_text())
    bundle = PreparedBundle.from_parameter_bundle_json(a.bundle / "parameter_bundle.json", base_dir=a.bundle)
    evb = EVBSystem.from_prepared_bundle(
        bundle, softpair_parameters_by_atom_type=dict(cfg.SOFTPAIR_PARAMETERS),
        reactive_morse_parameters=enzyme_morse_map(), reactive_residue_names={"SUB"})
    cfg.finish_droplet_forces(evb, meta, morse_map_override=enzyme_morse_map())
    scaffold = evb._evb_system_scaffold
    if a.solute_channel_cutoff_nm is not None:
        # Raise ONLY the per-state solute<->environment channels (CustomNonbondedForce with
        # an interaction group) to a longer cutoff so the reacting -2 dianion is not truncated
        # within the droplet -- matches Wilkins/Brandsdal (reacting fragment sees the whole
        # system). The shared env<->env force (0 interaction groups) is left at the bundle
        # cutoff: it cancels in the EVB gap and keeps cost unchanged (solute channel is 24xN).
        nch = 0
        for f in scaffold.getForces():
            if isinstance(f, openmm.CustomNonbondedForce) and f.getNumInteractionGroups() > 0:
                f.setCutoffDistance(a.solute_channel_cutoff_nm * unit.nanometer); nch += 1
        print(f"[enz.dfep] raised {nch} solute-channel cutoffs -> {a.solute_channel_cutoff_nm} nm "
              f"(env-env stays {meta['nonbonded_cutoff_nm']} nm)", flush=True)
    nhmr = evb.apply_hydrogen_mass_repartitioning(a.hmass) if (a.hmass and a.hmass > 0) else 0
    if nhmr:
        print(f"[enz.dfep] HMR: {nhmr} H -> {a.hmass} amu (2 fs enabled)", flush=True)

    center = openmm.Vec3(*meta["sphere_center_nm"]) * unit.nanometer
    evb.enable_scaas(solvent_radius_angstrom=float(meta["sphere_radius_angstrom"]), center=center,
                     temperature=300.0, radial_wall_type="q6_morse",
                     polarisation_force_kcal_mol_rad2=5.0, pol_update_steps=100, backend="cpp")
    print(f"[enz.dfep] SCAAS enabled: R={meta['sphere_radius_angstrom']}A center={meta['sphere_center_nm']} "
          f"periphery={meta.get('periphery')} neutralized={meta.get('neutralization')}", flush=True)

    top = evb._modellers[evb._evb_system_source_state].topology
    integ = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 5.0 / unit.picosecond, a.timestep_fs * unit.femtosecond)
    integ.setRandomNumberSeed(int(a.seed))
    try:
        plat = openmm.Platform.getPlatformByName("CUDA"); props = {"Precision": "mixed"}
    except Exception:
        plat = openmm.Platform.getPlatformByName("CPU"); props = {}
    sim = app.Simulation(top, scaffold, integ, plat, props)
    if a.seed_positions is not None:
        import numpy as np
        pos = np.load(a.seed_positions)
        sim.context.setPositions(pos * unit.nanometer)
        print(f"[enz.dfep] seeded from converged GS positions {a.seed_positions.name} "
              f"(pre-equilibrated -> skipping heat-up)", flush=True)
    else:
        sim.context.setPositions(evb.evb_initial_positions)
    evb.set_state_lambdas(sim, a.lambda_start)
    if a.seed_positions is None:
        sim.minimizeEnergy(maxIterations=a.minimize_steps)
        # run to convergence to clear steric clashes (OPLS sigma on a tight pocket can start at
        # large positive energy; a fixed-iteration minimize leaves a hot spot that NaNs the heat-up)
        sim.minimizeEnergy(tolerance=10 * unit.kilojoule_per_mole / unit.nanometer)
    evb.attach_scaas(sim, initialize=True)

    # Graded heat-up at lambda_start BEFORE the FEP. A straight 300 K slam NaNs the enzyme
    # droplet (the stiff reactive Morse coordinate + tightly packed pocket blow up); the
    # aqueous droplet tolerates it but the protocol requires staged heat-up. Restart the whole
    # ramp at half timestep once if a stage goes non-finite (self-contained NaN guard).
    min_state = sim.context.getState(getPositions=True, getVelocities=True)
    STAGES = [(50.0, 2.0), (150.0, 2.0), (300.0, 10.0)]

    def _finite():
        e = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        return e == e and abs(e) < 1e12

    def _heatup(dt_fs):
        integ.setStepSize(dt_fs * unit.femtosecond)
        for T, ps in STAGES:
            integ.setTemperature(T * unit.kelvin)
            sim.context.setVelocitiesToTemperature(T * unit.kelvin, int(a.seed))
            n = max(1, int(ps * 1000 / dt_fs))
            for _ in range(0, n, 1000):
                sim.step(min(1000, n - _))
                if not _finite():
                    raise FloatingPointError(f"NaN during heat-up at {T} K")
        print(f"[enz.dfep] graded heat-up OK at dt={dt_fs} fs "
              f"(E={sim.context.getState(getEnergy=True).getPotentialEnergy()})", flush=True)

    if a.seed_positions is None:
        try:
            _heatup(a.timestep_fs)
        except (FloatingPointError, openmm.OpenMMException) as exc:
            # OpenMM raises OpenMMException("Particle coordinate is NaN") straight out of step()
            # before the _finite() guard runs, so catch it too. Re-minimize aggressively from the
            # captured pre-heat state, then ramp at 0.5 fs.
            print(f"[enz.dfep] {exc} -> re-minimize + restart heat-up at 0.5 fs", flush=True)
            sim.context.setState(min_state)
            sim.minimizeEnergy(tolerance=5 * unit.kilojoule_per_mole / unit.nanometer)
            evb.attach_scaas(sim, initialize=True)
            _heatup(0.5)
    else:
        sim.context.setVelocitiesToTemperature(300.0 * unit.kelvin, int(a.seed))
    integ.setStepSize(a.timestep_fs * unit.femtosecond)
    integ.setTemperature(300.0 * unit.kelvin)
    if a.equilibrate_ns > 0:
        sim.step(int(a.equilibrate_ns * 1e6 / a.timestep_fs))

    a.run_dir.mkdir(parents=True, exist_ok=True)
    eq_steps = int(a.window_eq_ns * 1e6 / a.timestep_fs)
    prod_steps = int(a.window_prod_ns * 1e6 / a.timestep_fs)
    traj_kwargs = {}
    if a.save_trajectory_ps > 0:
        with open(a.run_dir / "topology.pdb", "w") as fh:
            app.PDBFile.writeFile(top, sim.context.getState(getPositions=True).getPositions(), fh)
        traj_kwargs = dict(coordinate_report_interval_ps=a.save_trajectory_ps,
                           coordinate_report_file=str(a.run_dir / "coordinates.dcd"),
                           coordinate_topology_file=str(a.run_dir / "topology.pdb"))
        print(f"[enz.dfep] saving continuous trajectory every {a.save_trajectory_ps} ps", flush=True)
    print(f"[enz.dfep] FEP lambda {a.lambda_start}->{a.lambda_end} step {a.lambda_step}; "
          f"{a.window_eq_ns}+{a.window_prod_ns} ns/window; alpha={a.alpha_kcal_mol} H12={a.hij_kcal_mol}", flush=True)
    evb.run_mapping_fep_evb_profile(
        simulation=sim, lambda_start=a.lambda_start, lambda_end=a.lambda_end, lambda_step=a.lambda_step,
        equilibration_steps=eq_steps, production_steps=prod_steps, sample_interval=100, skip_samples=0,
        n_gap_bins=40, min_points_per_bin=10,
        alpha_kcal_mol=a.alpha_kcal_mol, hij_kcal_mol=a.hij_kcal_mol,
        temperature=300.0, timestep=a.timestep_fs, friction=5.0,
        random_seed=int(a.seed), output_directory=str(a.run_dir), pre_equilibration=False, **traj_kwargs)
    print(f"[enz.dfep] DONE -> {a.run_dir}", flush=True)


if __name__ == "__main__":
    main()
