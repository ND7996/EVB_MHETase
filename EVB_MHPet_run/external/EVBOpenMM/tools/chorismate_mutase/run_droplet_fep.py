"""Aqueous chorismate SCAAS-droplet EVB mapping-FEP, with an optional DECOUPLED
water-water cutoff. Solute (per-state) channel stays at the bundle's 2.0nm cutoff
(needed for EVB-gap fidelity); the shared water-water channel can be swapped to a
stock openmm.NonbondedForce (reaction field) at a SHORTER cutoff -- it cancels in
the gap (proven) so this is calibration-safe IN PRINCIPLE; this run tests whether
the sampled barrier actually moves.

--ww-cutoff-nm None  -> baseline (shared stays CustomNonbondedForce at solute cutoff)
--ww-cutoff-nm 1.2   -> decoupled (shared -> stock NB RF at 1.2nm)
"""
import argparse, json, sys
from pathlib import Path
import numpy as np, openmm
from openmm import app, unit
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src")); sys.path.insert(0, str(HERE))
from evbopenmm import EVBSystem
from evbopenmm.prep import PreparedBundle
import chorismate_config as cfg


def swap_shared_to_stock(scaffold, ww_cutoff_nm, rf_dielectric):
    """Replace the shared env-env CustomNonbondedForce with a stock NonbondedForce
    (RF) at a (shorter) cutoff. Returns the new force's group; raises if not found."""
    idx = shared = None
    for i, f in enumerate(scaffold.getForces()):
        if isinstance(f, openmm.CustomNonbondedForce) and f.getNumInteractionGroups() == 0:
            idx, shared = i, f; break
    if shared is None:
        raise RuntimeError("shared env-env CustomNonbondedForce not found")
    fg = shared.getForceGroup()
    nb = openmm.NonbondedForce()
    nb.setNonbondedMethod(openmm.NonbondedForce.CutoffNonPeriodic)
    nb.setCutoffDistance(ww_cutoff_nm * unit.nanometer)
    nb.setReactionFieldDielectric(rf_dielectric)
    nb.setUseDispersionCorrection(False)
    for i in range(shared.getNumParticles()):
        sigma, epsilon, charge, qm = shared.getParticleParameters(i)
        nb.addParticle(charge * unit.elementary_charge, sigma * unit.nanometer, epsilon * unit.kilojoule_per_mole)
    for k in range(shared.getNumExclusions()):
        i, j = shared.getExclusionParticles(k); nb.addException(i, j, 0.0, 0.0, 0.0)
    nb.setForceGroup(fg)
    scaffold.removeForce(idx); scaffold.addForce(nb)
    return fg


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--bundle", type=Path, required=True)
    p.add_argument("--inputs-dir", type=Path, default=Path("evb_inputs_3R4R"))
    p.add_argument("--solute-cutoff-nm", type=float, default=None, help="override the bundle's solute/per-state cutoff (keep fixed across configs)")
    p.add_argument("--ww-cutoff-nm", type=float, default=None, help="shorter water-water cutoff (stock NB RF); None=baseline")
    p.add_argument("--solute-channel-cutoff-nm", type=float, default=None,
                   help="raise ONLY the per-state solute<->environment cutoff to this value (nm), "
                        "leaving water-water at the bundle cutoff. Removes the reacting-dianion "
                        "truncation (Wilkins/Brandsdal no-cutoff fragment). None = unchanged.")
    p.add_argument("--rf-dielectric", type=float, default=78.3)
    p.add_argument("--lambda-start", type=float, default=1.0)
    p.add_argument("--lambda-end", type=float, default=0.0)
    p.add_argument("--lambda-step", type=float, default=-0.05)
    p.add_argument("--window-eq-ns", type=float, default=0.2)
    p.add_argument("--window-prod-ns", type=float, default=0.4)
    p.add_argument("--timestep-fs", type=float, default=1.0)
    p.add_argument("--hmass", type=float, default=0.0,
                   help="hydrogen-mass repartition target amu (e.g. 3.0 for 2 fs). 0 = off. "
                        "Uses the library EVBSystem.apply_hydrogen_mass_repartitioning.")
    p.add_argument("--alpha-kcal-mol", type=float, default=104.0)
    p.add_argument("--hij-kcal-mol", type=float, default=52.0)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--run-dir", type=Path, required=True)
    p.add_argument("--save-trajectory-ps", type=float, default=20.0,
                   help="write a continuous coordinates.dcd across all FEP windows every N ps "
                        "(+ topology.pdb + window_schedule.json) for geometry / dispersion inspection. "
                        "ON BY DEFAULT (20 ps) -- the geometry is the diagnostic; pass 0 to disable.")
    p.add_argument("--solute-com-k", type=float, default=5.0,
                   help="solute-COM restraint force constant (kcal/mol/A^2); keeps the reacting solute "
                        "at the sphere centre. 0 = off (drifts to boundary). Validated default 5.0 "
                        "pins COM to ~0.6 A RMS (measured == sqrt(3kT/k)); reaction is internal so COM "
                        "restraint does not touch the reaction coordinate.")
    p.add_argument("--solute-com-r0", type=float, default=0.0,
                   help="flat-bottom radius (A). Default 0 = pure harmonic to centre (validated); "
                        ">0 leaves an unrestrained inner zone of radius r0 (found too loose at r0=8).")
    a = p.parse_args()

    meta = json.loads((a.bundle / "scaas_metadata.json").read_text())
    if a.solute_cutoff_nm is not None:
        meta["nonbonded_cutoff_nm"] = float(a.solute_cutoff_nm)
    cfg.INPUTS = a.inputs_dir
    bundle = PreparedBundle.from_parameter_bundle_json(a.bundle / "parameter_bundle.json", base_dir=a.bundle)
    evb = EVBSystem.from_prepared_bundle(bundle, softpair_parameters_by_atom_type=dict(cfg.SOFTPAIR_PARAMETERS),
                                         reactive_morse_parameters=cfg.morse_map(), reactive_residue_names={"SUB"})
    cfg.finish_droplet_forces(evb, meta)   # solute + shared both at meta cutoff (2.0)
    scaffold = evb._evb_system_scaffold

    if a.solute_channel_cutoff_nm is not None:
        # Raise ONLY the per-state solute<->environment channels (interaction-group
        # CustomNonbondedForce) so the reacting -2 dianion is not truncated within the
        # droplet; the shared water-water force (0 interaction groups) stays at the bundle
        # cutoff (cancels in the gap, keeps cost flat). Wilkins/Brandsdal-style no-cutoff fragment.
        nch = 0
        for f in scaffold.getForces():
            if isinstance(f, openmm.CustomNonbondedForce) and f.getNumInteractionGroups() > 0:
                f.setCutoffDistance(a.solute_channel_cutoff_nm * unit.nanometer); nch += 1
        print(f"[dfep] raised {nch} solute-channel cutoffs -> {a.solute_channel_cutoff_nm} nm "
              f"(water-water stays {meta['nonbonded_cutoff_nm']} nm)", flush=True)

    if a.ww_cutoff_nm is not None:
        fg = swap_shared_to_stock(scaffold, a.ww_cutoff_nm, a.rf_dielectric)
        evb._shared_nonbonded_force = None
        print(f"[dfep] DECOUPLED: shared water-water -> stock NB RF @ {a.ww_cutoff_nm}nm (group {fg}); solute stays {meta['nonbonded_cutoff_nm']}nm", flush=True)
    else:
        print(f"[dfep] BASELINE: shared water-water = CustomNonbondedForce @ {meta['nonbonded_cutoff_nm']}nm", flush=True)

    if a.hmass and a.hmass > 0:
        n = evb.apply_hydrogen_mass_repartitioning(a.hmass)   # library HMR, in place on scaffold
        print(f"[dfep] HMR: {n} H -> {a.hmass} amu ({a.timestep_fs} fs enabled)", flush=True)

    center = openmm.Vec3(*meta["sphere_center_nm"]) * unit.nanometer
    evb.enable_scaas(solvent_radius_angstrom=float(meta["sphere_radius_angstrom"]), center=center,
                     temperature=300.0, radial_wall_type="q6_morse",
                     polarisation_force_kcal_mol_rad2=5.0, pol_update_steps=100, backend="cpp",
                     solute_com_restraint_kcal_mol_a2=a.solute_com_k,
                     solute_com_restraint_radius_angstrom=a.solute_com_r0)

    top = evb._modellers[evb._evb_system_source_state].topology
    integ = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 5.0 / unit.picosecond, a.timestep_fs * unit.femtosecond)
    integ.setRandomNumberSeed(int(a.seed))
    try: plat = openmm.Platform.getPlatformByName("CUDA"); props = {"Precision": "mixed"}
    except Exception: plat = openmm.Platform.getPlatformByName("CPU"); props = {}
    sim = app.Simulation(top, scaffold, integ, plat, props)
    sim.context.setPositions(evb.evb_initial_positions)
    evb.set_state_lambdas(sim, a.lambda_start)
    sim.context.setVelocitiesToTemperature(300 * unit.kelvin, int(a.seed))
    sim.minimizeEnergy(maxIterations=2000)
    sim.minimizeEnergy(tolerance=10 * unit.kilojoule_per_mole / unit.nanometer)  # clear OPLS clash for 2 fs
    evb.attach_scaas(sim, initialize=True)
    if a.hmass and a.hmass > 0:   # gentle 0.5 fs settle before the FEP so window-0 doesn't blow up at 2 fs
        integ.setStepSize(0.5 * unit.femtosecond); sim.step(1000)
        integ.setStepSize(a.timestep_fs * unit.femtosecond)

    a.run_dir.mkdir(parents=True, exist_ok=True)
    eq_steps = int(a.window_eq_ns * 1e6 / a.timestep_fs)
    prod_steps = int(a.window_prod_ns * 1e6 / a.timestep_fs)
    traj_kwargs = {}
    if a.save_trajectory_ps > 0:
        with open(a.run_dir / "topology.pdb", "w") as fh:
            app.PDBFile.writeFile(top, sim.context.getState(getPositions=True).getPositions(), fh)
        # frame -> window map is deterministic from the schedule; dump it so analysis is foolproof
        n_windows = int(round(abs(a.lambda_end - a.lambda_start) / abs(a.lambda_step))) + 1
        json.dump({"eq_steps": eq_steps, "prod_steps": prod_steps, "n_windows": n_windows,
                   "timestep_fs": a.timestep_fs, "save_trajectory_ps": a.save_trajectory_ps,
                   "lambda_start": a.lambda_start, "lambda_end": a.lambda_end, "lambda_step": a.lambda_step,
                   "sample_interval_steps": 100},
                  open(a.run_dir / "window_schedule.json", "w"), indent=2)
        traj_kwargs = dict(coordinate_report_interval_ps=a.save_trajectory_ps,
                           coordinate_report_file=str(a.run_dir / "coordinates.dcd"),
                           coordinate_topology_file=str(a.run_dir / "topology.pdb"))
        print(f"[dfep] saving continuous trajectory every {a.save_trajectory_ps} ps", flush=True)
    print(f"[dfep] FEP lambda {a.lambda_start}->{a.lambda_end} step {a.lambda_step}; {a.window_eq_ns}+{a.window_prod_ns} ns/window", flush=True)
    evb.run_mapping_fep_evb_profile(
        simulation=sim, lambda_start=a.lambda_start, lambda_end=a.lambda_end, lambda_step=a.lambda_step,
        equilibration_steps=eq_steps, production_steps=prod_steps, sample_interval=100, skip_samples=0,
        n_gap_bins=40, min_points_per_bin=10,
        alpha_kcal_mol=a.alpha_kcal_mol, hij_kcal_mol=a.hij_kcal_mol,
        temperature=300.0, timestep=a.timestep_fs, friction=5.0,
        random_seed=int(a.seed), output_directory=str(a.run_dir), pre_equilibration=False, **traj_kwargs)
    print(f"[dfep] DONE -> {a.run_dir}", flush=True)


if __name__ == "__main__":
    main()
