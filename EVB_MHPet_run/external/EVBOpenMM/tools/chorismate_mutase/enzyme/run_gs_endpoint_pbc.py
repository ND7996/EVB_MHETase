"""Ground-state ENDPOINT MD (periodic PME) at 2 fs, for FEP-seed generation.

Samples the enzyme conformational ensemble on ONE EVB diabat endpoint -- reactant
(lambda=1) or product (lambda=0) -- unforced (no reactive-distance wall), so the enzyme
populates its own near-attack / product-relaxed conformations. Decorrelated frames from
these long trajectories then seed the mapping-FEP replicas (fixes the single-pose scatter).

2 fs is enabled by ``restrict_integration_to_endpoint(regular_ff=True)``: the reactive Morse
(heavy-atom C4-O3 / C2-C6) is integrated as a harmonic matched at its minimum (k=2*De*alpha^2),
which is stable at 2 fs where the dissociative Morse NaN's; the endpoint ensemble stays
FF-faithful (near r0 harmonic == Morse) and any later analysis uses the exact Morse. HBonds
constraints (baked into the bundle) handle the non-reactive X-H at 2 fs. Validated in
enzyme/test_2fs_regular_ff.py (both endpoints STABLE 50 ps @ 2 fs).

    python run_gs_endpoint_pbc.py --bundle-path bundle_periodic_opls_enz --endpoint reactant \
        --run-dir runs_gs/react_s1 --seed 1 --production-ns 200
"""
from __future__ import annotations
import argparse, json, sys
from pathlib import Path

import openmm
from openmm import app, unit

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
sys.path.insert(0, str(REPO_ROOT / "src"))
sys.path.insert(0, str(HERE.parent))            # chorismate_config
sys.path.insert(0, str(HERE))                   # (local)

from evbopenmm import EVBSystem                     # noqa: E402
from evbopenmm.prep import PreparedBundle           # noqa: E402
from evbopenmm.models import MorseBondParameter     # noqa: E402
import chorismate_config as cfg                      # noqa: E402


def enzyme_morse_map() -> dict:
    P = lambda n: ("product", "L", 1, n)
    return {
        (P("C4"), P("O3")): MorseBondParameter(r0_nm=0.1437, de_kj_mol=212.9, alpha_per_nm=24.07),
        (P("C2"), P("C6")): MorseBondParameter(r0_nm=0.1565, de_kj_mol=293.7, alpha_per_nm=18.57),
    }


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bundle-path", type=Path, required=True)
    p.add_argument("--inputs-dir", type=Path, default=HERE)
    p.add_argument("--run-dir", type=Path, required=True)
    p.add_argument("--endpoint", choices=["reactant", "product"], required=True,
                   help="reactant -> lambda=1 diabat; product -> lambda=0 diabat")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--production-ns", type=float, default=200.0)
    p.add_argument("--report-ps", type=float, default=100.0, help="DCD + log interval (seed pool granularity)")
    p.add_argument("--checkpoint-ps", type=float, default=10.0,
                   help="restart-checkpoint interval; on a 2 fs NaN the run reloads the last good "
                        "checkpoint (this far back at most) with fresh velocities and retries. Finer "
                        "than --report-ps so each retry re-does little work (decoupled from DCD writes).")
    p.add_argument("--max-restarts", type=int, default=5000,
                   help="max velocity-reassignment retries before giving up on a checkpoint chunk")
    p.add_argument("--timestep-fs", type=float, default=2.0)
    p.add_argument("--restraint-kcal", type=float, default=100.0,
                   help="heavy-atom positional restraint constant during equilibration (kcal/mol/A^2)")
    p.add_argument("--heat-ps", type=float, default=150.0,
                   help="total restrained NVT heating 5->300 K (at 1 fs)")
    p.add_argument("--release-ps", type=float, default=100.0,
                   help="total restraint-release time at 300 K (quartic K->0, at 1 fs)")
    p.add_argument("--ramp-ps", type=float, default=20.0, help="(deprecated; superseded by --heat-ps)")
    p.add_argument("--equilibration-ns", type=float, default=0.1,
                   help="final unrestrained 300 K hold before production")
    p.add_argument("--equil-dt-fs", type=float, default=1.0,
                   help="timestep for the restrained equilibration (default 1 fs; set 2.0 to equilibrate "
                        "at the production timestep so the system reaches a 2 fs steady state)")
    p.add_argument("--temperature-k", type=float, default=300.0)
    p.add_argument("--friction-ps", type=float, default=1.0)
    p.add_argument("--hmass", type=float, default=0.0,
                   help="optional HMR amu (HBonds already enable 2 fs; 0 = off)")
    p.add_argument("--minimize-iterations", type=int, default=5000)
    p.add_argument("--platform", default="CUDA")
    p.add_argument("--precision", default="mixed", choices=["mixed", "double", "single"],
                   help="CUDA precision; 'double' tests whether the product 2 fs NaN is a mixed-precision artifact")
    return p.parse_args()


def main() -> None:
    a = parse_args()
    a.run_dir.mkdir(parents=True, exist_ok=True)
    cfg.INPUTS = a.inputs_dir
    cfg.morse_map = enzyme_morse_map
    lam = 1.0 if a.endpoint == "reactant" else 0.0

    bundle = PreparedBundle.from_parameter_bundle_json(
        a.bundle_path / "parameter_bundle.json", base_dir=a.bundle_path)
    evb = EVBSystem.from_prepared_bundle(
        bundle, softpair_parameters_by_atom_type=dict(cfg.SOFTPAIR_PARAMETERS),
        reactive_morse_parameters=enzyme_morse_map(), reactive_residue_names={"SUB"})
    pme_meta = json.loads((a.bundle_path / "pme_metadata.json").read_text())
    cfg.finish_periodic_forces(evb, pme_meta)
    # NO reactive-distance wall: ground-state sampling stays unforced.

    top = evb._modellers[evb._evb_system_source_state].topology
    scaffold = evb._evb_system_scaffold
    integ = openmm.LangevinMiddleIntegrator(
        a.temperature_k * unit.kelvin, a.friction_ps / unit.picosecond, a.timestep_fs * unit.femtosecond)
    integ.setRandomNumberSeed(int(a.seed))
    try:
        plat = openmm.Platform.getPlatformByName(a.platform); props = {"Precision": a.precision}
    except Exception:
        plat = openmm.Platform.getPlatformByName("CPU"); props = {}
    sim = app.Simulation(top, scaffold, integ, plat, props)
    # Each endpoint must start from ITS OWN diabat geometry: the product endpoint's harmonic
    # holds C2-C6 bonded (r0=1.565 A), so starting from the reactant pose (C2-C6 ~5 A) snaps
    # the bond shut and NaNs. Both prepared states share atom order with the scaffold.
    if a.endpoint == "product":
        pos = app.PDBxFile(str(a.bundle_path / "states" / "product" / "prepared.cif")).positions
    else:
        pos = evb.evb_initial_positions
    sim.context.setPositions(pos)

    # --- heavy-atom positional restraints (prepare_proteins protocol) ---------------------------
    # Pin protein + ligand heavy atoms to the INPUT pose, then RESTRAINED-minimize and heat, so the
    # solvent/box relax around a fixed solute (pose-preserving, no strained start); release the
    # restraint gradually (quartic K*(1-t)^4). The restart net stays as a belt-and-suspenders
    # backstop for the residual intrinsic 2 fs marginality (verified not a static-strain artifact).
    from openmm.app.element import hydrogen as _H
    _SOLV = {"HOH", "WAT", "TIP3", "NA", "CL", "SOD", "CLA", "K", "POT"}
    kref = float(a.restraint_kcal) * 4.184 * 100.0                # kcal/mol/A^2 -> kJ/mol/nm^2
    posres = openmm.CustomExternalForce("kpr*periodicdistance(x,y,z,x0,y0,z0)^2")
    posres.addGlobalParameter("kpr", 0.0)
    for _pn in ("x0", "y0", "z0"):
        posres.addPerParticleParameter(_pn)
    _ref = sim.context.getState(getPositions=True).getPositions()   # the INPUT endpoint pose
    _npr = 0
    for at in top.atoms():
        if at.element is not None and at.element != _H and (at.residue.name or "").strip().upper() not in _SOLV:
            posres.addParticle(at.index, _ref[at.index].value_in_unit(unit.nanometer)); _npr += 1
    scaffold.addForce(posres)
    sim.context.reinitialize(preserveState=True)

    evb.set_state_lambdas(sim, lam)
    # RESTRAINED minimize (heavy atoms pinned to the input pose; minimize uses the exact Morse
    # diabat -- the regular_ff harmonic is excluded from minimizeEnergy). Two-stage to clear any
    # OPLS pocket hot spot.
    sim.context.setParameter("kpr", kref)
    sim.minimizeEnergy(maxIterations=a.minimize_iterations)
    sim.minimizeEnergy(tolerance=10 * unit.kilojoule_per_mole / unit.nanometer)
    if a.hmass and a.hmass > 0:
        evb.apply_hydrogen_mass_repartitioning(a.hmass)
    evb.set_state_lambdas(sim, lam)

    def _finite() -> bool:
        e = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        return e == e and abs(e) < 1e12

    def _stepped(n: int) -> None:
        for i in range(0, n, 1000):
            sim.step(min(1000, n - i))
            if not _finite():
                raise FloatingPointError("NaN during equilibration")

    def _restrained_equilibrate(dt_fs: float) -> None:
        integ.setStepSize(dt_fs * unit.femtosecond)
        # restrained NVT heating 5 -> 300 K with heavy atoms pinned (real Morse; stable at 1 fs)
        sim.context.setParameter("kpr", kref)
        sim.context.setVelocitiesToTemperature(5.0 * unit.kelvin, int(a.seed))
        n_heat = 30
        per = max(1, int((a.heat_ps * 1000 / n_heat) / dt_fs))
        for i in range(n_heat):
            integ.setTemperature((5.0 + (a.temperature_k - 5.0) * i / (n_heat - 1)) * unit.kelvin)
            _stepped(per)
        # gradual restraint release at 300 K (quartic), then a final unrestrained hold
        integ.setTemperature(a.temperature_k * unit.kelvin)
        n_rel = 20
        per = max(1, int((a.release_ps * 1000 / n_rel) / dt_fs))
        for i in range(n_rel):
            sim.context.setParameter("kpr", kref * (1 - i / max(n_rel - 1, 1)) ** 4)
            _stepped(per)
        sim.context.setParameter("kpr", 0.0)
        _stepped(max(1, int(a.equilibration_ns * 1e6 / dt_fs)))

    print(f"[gs.{a.endpoint}] seed={a.seed} lambda={lam}; {_npr} heavy-atom posres "
          f"(k={a.restraint_kcal} kcal/mol/A^2); restrained equilibration at 1 fs", flush=True)
    min_state = sim.context.getState(getPositions=True, getVelocities=True)
    try:
        _restrained_equilibrate(a.equil_dt_fs)
    except (FloatingPointError, openmm.OpenMMException) as exc:
        print(f"[gs.{a.endpoint}] {exc} -> re-minimize + re-equilibrate at 0.5 fs", flush=True)
        sim.context.setState(min_state)
        sim.minimizeEnergy(tolerance=5 * unit.kilojoule_per_mole / unit.nanometer)
        _restrained_equilibrate(0.5)

    # production: switch to the endpoint harmonic (regular_ff) + 2 fs
    integ.setStepSize(a.timestep_fs * unit.femtosecond)
    integ.setTemperature(a.temperature_k * unit.kelvin)
    mask = evb.restrict_integration_to_endpoint(sim, regular_ff=True)
    e = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    print(f"[gs.{a.endpoint}] equilibrated ({a.heat_ps} ps restrained heat + {a.release_ps} ps release + "
          f"{a.equilibration_ns} ns hold @{a.equil_dt_fs:g}fs; regular_ff mask={mask:#x}, E={e:.0f} kJ/mol); "
          f"starting {a.production_ns} ns production @ {a.timestep_fs} fs "
          f"(checkpoint {a.checkpoint_ps} ps, max {a.max_restarts} restarts)", flush=True)

    report_steps = max(1, int(round(a.report_ps / (a.timestep_fs / 1000.0))))
    checkpoint_steps = max(1, int(round(a.checkpoint_ps / (a.timestep_fs / 1000.0))))
    checkpoint_steps = min(checkpoint_steps, report_steps)   # never coarser than the DCD interval
    prod_steps = int(round(a.production_ns * 1e6 / a.timestep_fs))
    dcd_path = a.run_dir / f"gs_{a.endpoint}.dcd"
    with (a.run_dir / "topology.pdb").open("w") as fh:
        app.PDBFile.writeFile(
            top, sim.context.getState(getPositions=True, enforcePeriodicBox=True).getPositions(), fh)

    # Production with a checkpoint-restart net (the "keep 2 fs, retry the seed" strategy). 2 fs is
    # stochastically marginal at the product endpoint (occasional NaN with no systematic cause -- FF
    # correctness at lambda=0 was verified, so this is an intrinsic 2 fs integrator-stability edge,
    # not a bug). On a non-finite chunk we reload the last good checkpoint, REASSIGN VELOCITIES (a
    # fresh RNG stream = a new attempt that almost always clears the stochastic hurdle), and retry,
    # up to --max-restarts. The restart checkpoint is FINE (--checkpoint-ps, e.g. 10 ps) and
    # DECOUPLED from the coarse DCD writes (--report-ps, e.g. 100 ps): each retry re-does at most
    # one fine chunk, so the retry overhead is ~checkpoint_ps/inter-NaN-gap (~1% at 10 ps) instead
    # of a full 100 ps. DCD frames are written MANUALLY only at report boundaries and only from good
    # states, so a bad frame is never emitted. Reactant runs the same loop (near-zero restarts).
    integ.setStepSize(a.timestep_fs * unit.femtosecond)
    dcd_fh = open(dcd_path, "wb")
    dcd = app.DCDFile(dcd_fh, top, a.timestep_fs * unit.femtosecond)
    log = (a.run_dir / "md.log").open("w"); log.write("# step,time_ps,PE_kJ,restarts\n"); log.flush()
    good = sim.context.getState(getPositions=True, getVelocities=True, enforcePeriodicBox=True)
    done = 0; restarts = 0; next_report = report_steps; frames = 0
    while done < prod_steps:
        n = min(checkpoint_steps, prod_steps - done)
        try:
            sim.step(n)
            st = sim.context.getState(getPositions=True, getVelocities=True, getEnergy=True,
                                      enforcePeriodicBox=True)
            pe = st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            if not (pe == pe and abs(pe) < 1e12):
                raise FloatingPointError("non-finite PE")
        except (FloatingPointError, openmm.OpenMMException):
            restarts += 1
            if restarts > a.max_restarts:
                raise RuntimeError(f"exceeded {a.max_restarts} restarts at step {done}")
            sim.context.setState(good)
            sim.context.setVelocitiesToTemperature(a.temperature_k * unit.kelvin, int(a.seed) + restarts)
            continue
        done += n
        good = st
        if done >= next_report or done >= prod_steps:
            dcd.writeModel(st.getPositions(), periodicBoxVectors=st.getPeriodicBoxVectors())
            frames += 1
            next_report += report_steps
            log.write(f"{done},{done * a.timestep_fs / 1000.0:.1f},{pe:.1f},{restarts}\n"); log.flush()
    dcd_fh.close(); log.close()

    (a.run_dir / "final_state.xml").write_text(openmm.XmlSerializer.serialize(good))
    (a.run_dir / "gs_done.json").write_text(json.dumps(
        {"seed": a.seed, "endpoint": a.endpoint, "lambda": lam, "production_ns": a.production_ns,
         "report_ps": a.report_ps, "checkpoint_ps": a.checkpoint_ps, "n_frames": frames,
         "restarts": restarts, "timestep_fs": a.timestep_fs}, indent=2))
    print(f"[gs.{a.endpoint}] seed={a.seed} DONE: {frames} frames, {restarts} restarts "
          f"-> {dcd_path.name}", flush=True)


if __name__ == "__main__":
    main()
