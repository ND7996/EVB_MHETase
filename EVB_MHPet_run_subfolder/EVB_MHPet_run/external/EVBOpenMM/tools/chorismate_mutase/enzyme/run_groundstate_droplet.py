"""Droplet-aware GROUND-STATE equilibration for the BsCM enzyme SCAAS droplet -- the missing
pre-equilibration that the PME enzyme protocol has (200 ns plain-MM per endpoint) but the
droplet FEP skipped. Runs a long plain-MM trajectory at ONE fixed diabatic endpoint
(reactant = lambda 1, product = lambda 0) with the SCAAS wall engaged (so the water sphere
holds) and the frozen+neutralized periphery, then saves the converged final positions to seed
the mapping-FEP -- exactly analogous to run_groundstate_replica.py (periodic) +
generate_groundstate_jobs.py.

Usage:
  run_groundstate_droplet.py --bundle bundle_enzyme_droplet_30A_noc --state reactant \
      --production-ns 200 --equilibration-ns 1 --seed 1 --run-dir runs_gs_droplet/reactant_s1
"""
import argparse, json, sys
from pathlib import Path
import numpy as np
import openmm
from openmm import app, unit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "src"))
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE))
from evbopenmm import EVBSystem                       # noqa: E402
from evbopenmm.prep import PreparedBundle             # noqa: E402
import chorismate_config as cfg                       # noqa: E402


def enzyme_morse_map():
    from evbopenmm.models import MorseBondParameter
    P = lambda n: ("product", "L", 1, n)
    return {
        (P("C4"), P("O3")): MorseBondParameter(r0_nm=0.1437, de_kj_mol=212.9, alpha_per_nm=24.07),
        (P("C2"), P("C6")): MorseBondParameter(r0_nm=0.1565, de_kj_mol=293.7, alpha_per_nm=18.57),
    }


def apply_hmr(system, topology, hmass_amu):
    """Runtime hydrogen-mass repartitioning: move (hmass-1) amu from each bonded heavy atom to
    its H, enabling a 2 fs timestep without a bundle rebuild. Reactive atoms carry no H so are
    untouched. Validated stable with SCAAS at 2 fs (both endpoints + TS crossing)."""
    if not hmass_amu or hmass_amu <= 0:
        return 0
    elem = [a.element for a in topology.atoms()]
    bonds = []
    for f in system.getForces():
        if isinstance(f, openmm.HarmonicBondForce):
            for b in range(f.getNumBonds()):
                i, j, *_ = f.getBondParameters(b); bonds.append((i, j))
    n = 0
    for i, j in bonds:
        for h, heavy in ((i, j), (j, i)):
            if (elem[h] is not None and elem[h].atomic_number == 1
                    and elem[heavy] is not None and elem[heavy].atomic_number > 1
                    and system.getParticleMass(h).value_in_unit(unit.amu) < 1.5):
                add = hmass_amu - system.getParticleMass(h).value_in_unit(unit.amu)
                system.setParticleMass(h, hmass_amu * unit.amu)
                system.setParticleMass(
                    heavy, (system.getParticleMass(heavy).value_in_unit(unit.amu) - add) * unit.amu)
                n += 1
    return n


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--bundle", type=Path, required=True)
    p.add_argument("--state", choices=["reactant", "product", "mid"], required=True,
                   help="reactant=lambda1, product=lambda0, mid=lambda0.5 (or set --lambda explicitly)")
    p.add_argument("--lambda", dest="lam_override", type=float, default=None,
                   help="explicit mapping lambda to equilibrate at (overrides --state); e.g. 0.5 for the crossing")
    p.add_argument("--production-ns", type=float, default=200.0)
    p.add_argument("--equilibration-ns", type=float, default=1.0)
    p.add_argument("--timestep-fs", type=float, default=1.0)
    p.add_argument("--hmass", type=float, default=0.0,
                   help="hydrogen-mass repartition target amu (e.g. 3.0 for 2 fs). 0 = off.")
    p.add_argument("--save-ps", type=float, default=100.0)
    p.add_argument("--minimize-steps", type=int, default=2000)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--run-dir", type=Path, required=True)
    a = p.parse_args()
    lam = a.lam_override if a.lam_override is not None else {"reactant": 1.0, "product": 0.0, "mid": 0.5}[a.state]
    a.run_dir.mkdir(parents=True, exist_ok=True)

    meta = json.loads((a.bundle / "scaas_metadata.json").read_text())
    bundle = PreparedBundle.from_parameter_bundle_json(a.bundle / "parameter_bundle.json", base_dir=a.bundle)
    evb = EVBSystem.from_prepared_bundle(
        bundle, softpair_parameters_by_atom_type=dict(cfg.SOFTPAIR_PARAMETERS),
        reactive_morse_parameters=enzyme_morse_map(), reactive_residue_names={"SUB"})
    cfg.finish_droplet_forces(evb, meta, morse_map_override=enzyme_morse_map())
    scaffold = evb._evb_system_scaffold
    top = evb._modellers[evb._evb_system_source_state].topology
    nhmr = evb.apply_hydrogen_mass_repartitioning(a.hmass) if (a.hmass and a.hmass > 0) else 0
    if nhmr:
        print(f"[gs.droplet] HMR: {nhmr} H -> {a.hmass} amu (2 fs enabled)", flush=True)
    center = openmm.Vec3(*meta["sphere_center_nm"]) * unit.nanometer
    evb.enable_scaas(solvent_radius_angstrom=float(meta["sphere_radius_angstrom"]), center=center,
                     temperature=300.0, radial_wall_type="q6_morse",
                     polarisation_force_kcal_mol_rad2=5.0, pol_update_steps=100, backend="cpp")

    top = evb._modellers[evb._evb_system_source_state].topology
    integ = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 5.0 / unit.picosecond, a.timestep_fs * unit.femtosecond)
    integ.setRandomNumberSeed(int(a.seed))
    try:
        plat = openmm.Platform.getPlatformByName("CUDA"); props = {"Precision": "mixed"}
    except Exception:
        plat = openmm.Platform.getPlatformByName("CPU"); props = {}
    sim = app.Simulation(top, scaffold, integ, plat, props)
    sim.context.setPositions(evb.evb_initial_positions)
    evb.set_state_lambdas(sim, lam)
    sim.minimizeEnergy(maxIterations=a.minimize_steps)
    evb.attach_scaas(sim, initialize=True)

    # graded heat-up over the equilibration window (50/150/300 K), NaN-guarded
    min_state = sim.context.getState(getPositions=True, getVelocities=True)
    eq_steps = int(a.equilibration_ns * 1e6 / a.timestep_fs)

    def _finite():
        e = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        return e == e and abs(e) < 1e12

    def _heatup(dt_fs):
        integ.setStepSize(dt_fs * unit.femtosecond)
        chunk = max(1, eq_steps // 6)
        for T in (50.0, 150.0, 300.0):
            integ.setTemperature(T * unit.kelvin)
            sim.context.setVelocitiesToTemperature(T * unit.kelvin, int(a.seed))
            done = 0
            while done < 2 * chunk:
                n = min(1000, 2 * chunk - done); sim.step(n); done += n
                if not _finite():
                    raise FloatingPointError(f"NaN during heat-up at {T} K")

    try:
        _heatup(a.timestep_fs)
    except FloatingPointError as exc:
        print(f"[gs.droplet] {exc} -> restart heat-up at 0.5 fs", flush=True)
        sim.context.setState(min_state); evb.attach_scaas(sim, initialize=True); _heatup(0.5)
    integ.setStepSize(a.timestep_fs * unit.femtosecond); integ.setTemperature(300.0 * unit.kelvin)
    print(f"[gs.droplet] state={a.state} lambda={lam}; heat-up done; production {a.production_ns} ns "
          f"@ {a.timestep_fs} fs", flush=True)

    with open(a.run_dir / "topology.pdb", "w") as fh:
        app.PDBFile.writeFile(top, sim.context.getState(getPositions=True).getPositions(), fh)
    save_every = int(a.save_ps * 1000 / a.timestep_fs)
    sim.reporters.append(app.DCDReporter(str(a.run_dir / "coordinates.dcd"), save_every))
    sim.reporters.append(app.StateDataReporter(sys.stdout, save_every, step=True,
                         potentialEnergy=True, temperature=True, speed=True, elapsedTime=True))
    prod_steps = int(a.production_ns * 1e6 / a.timestep_fs)
    sim.step(prod_steps)

    pos = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    np.save(a.run_dir / "final_positions_nm.npy", np.asarray(pos, float))
    (a.run_dir / "gs_meta.json").write_text(json.dumps(
        {"state": a.state, "lambda": lam, "production_ns": a.production_ns,
         "equilibration_ns": a.equilibration_ns, "timestep_fs": a.timestep_fs, "seed": a.seed}, indent=2))
    print(f"[gs.droplet] DONE -> {a.run_dir}/final_positions_nm.npy", flush=True)


if __name__ == "__main__":
    main()
