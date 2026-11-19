"""Reproduce + diagnose the chorismate pre-equilibration blow-up (stage-1 crashes
at ~3-17 ps). Faithfully rebuilds the cluster setup (bundle -> PME -> reactive wall
-> minimize -> lambda=1 reactant pre-eq with ramped solute restraint) and runs MD in
monitored chunks. On divergence it dumps the per-force-group energies and the runaway
atoms (which residue/element + reactive distances) so we can see WHAT explodes.
"""
import sys
from pathlib import Path
import numpy as np
import openmm
from openmm import app, unit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))
sys.path.insert(0, str(HERE))
from evbopenmm import EVBSystem  # noqa: E402
from evbopenmm.prep import PreparedBundle  # noqa: E402
import chorismate_config as cfg  # noqa: E402

BUNDLE = HERE / "bundle_periodic"
SEEDS = [int(s) for s in (sys.argv[1:] or [1, 2, 3, 4])]


def build():
    bundle = PreparedBundle.from_parameter_bundle_json(BUNDLE / "parameter_bundle.json", base_dir=BUNDLE)
    evb = EVBSystem.from_prepared_bundle(bundle, softpair_parameters_by_atom_type=dict(cfg.SOFTPAIR_PARAMETERS),
                                         reactive_morse_parameters=cfg.morse_map(), reactive_residue_names={"SUB"})
    cfg.finish_periodic_forces(evb, json.loads((BUNDLE / "pme_metadata.json").read_text()))
    import os
    if os.environ.get("WALL_LEGACY"):  # old broken cap, for A/B
        cfg.add_reactive_distance_restraint(evb, rmax_nm=0.26, k_kj_nm2=10.0 * 4.184 * 100.0)
        print("[wall] LEGACY rmax=2.6 k=10", flush=True)
    else:  # new per-pair fix
        cfg.add_reactive_distance_restraint(evb)  # per-pair rmax, k=100 default
        print("[wall] per-pair rmax (max reactant/product +1A), k=100", flush=True)
    return evb


import json  # noqa: E402

evb = build()
scaffold = evb._evb_system_scaffold
topo = evb._modellers[evb._evb_system_source_state].topology
atoms = list(topo.atoms())
solute = [a.index for a in atoms if a.residue.name == "SUB"]
solute_heavy = [a.index for a in atoms if a.residue.name == "SUB" and a.element.symbol != "H"]

# label each force its own group for per-term energy
names = {}
for i, f in enumerate(scaffold.getForces()):
    f.setForceGroup(i)
    try:
        nm = f.getName()
    except Exception:
        nm = ""
    names[i] = f"{f.__class__.__name__}" + (f"[{nm}]" if nm and nm != f.__class__.__name__ else "")

# ramped solute restraint on heavy solute atoms (k 2.0 -> 0 kcal/mol/A^2 over 20000 steps)
K0 = 2.0 * 4.184 * 100.0
restr = openmm.CustomExternalForce("0.5*krest*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
restr.addGlobalParameter("krest", K0)
for c in ("x0", "y0", "z0"):
    restr.addPerParticleParameter(c)
rg = scaffold.getNumForces()
restr.setForceGroup(rg); names[rg] = "soluteRestraint"
for idx in solute_heavy:
    restr.addParticle(idx, (0.0, 0.0, 0.0))  # references set per-seed after minimization
scaffold.addForce(restr)

C2, C6, C4, O3 = 3, 8, 5, 6  # reactive atom indices


def run_seed(seed):
    integ = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1.0 / unit.picosecond, 0.5 * unit.femtosecond)
    integ.setRandomNumberSeed(seed)
    sim = app.Simulation(topo, scaffold, integ, openmm.Platform.getPlatformByName("CUDA"))
    sim.context.setPositions(evb.evb_initial_positions)
    sim.context.setParameter("krest", K0)
    evb.set_state_lambdas(sim, 1.0)
    sim.minimizeEnergy(maxIterations=500)
    mpos = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    for p, idx in enumerate(solute_heavy):
        restr.setParticleParameters(p, idx, (float(mpos[idx][0]), float(mpos[idx][1]), float(mpos[idx][2])))
    restr.updateParametersInContext(sim.context)
    sim.context.setVelocitiesToTemperature(300 * unit.kelvin, seed)

    NSTEP, CHUNK = 20000, 25
    for done in range(0, NSTEP, CHUNK):
        k = K0 * (1.0 - done / NSTEP)
        sim.context.setParameter("krest", max(k, 0.0))
        sim.step(CHUNK)
        st = sim.context.getState(getEnergy=True, getPositions=True, getForces=True)
        pe = st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        frc = st.getForces(asNumpy=True).value_in_unit(unit.kilojoule_per_mole / unit.nanometer)
        pos_nm = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        fmax = np.abs(frc).max()
        if np.isfinite(pe) and abs(pe) < 5e7 and 5e5 < fmax <= 1e7:
            # ONSET (before nan): which atom has the singular force + its closest contact
            j = int(np.argmax(np.linalg.norm(frc, axis=1)))
            d = np.linalg.norm(pos_nm - pos_nm[j], axis=1); d[j] = 9e9
            kk = int(np.argmin(d))
            aj, ak = atoms[j], atoms[kk]
            tj = "REACTIVE" if j in (C2, C6, C4, O3) else ("solute" if j in solute else aj.residue.name)
            tk = "REACTIVE" if kk in (C2, C6, C4, O3) else ("solute" if kk in solute else ak.residue.name)
            print(f"  seed {seed} ONSET step {done+CHUNK}: fmax={fmax:.2e} on atom {j} {aj.residue.name}/{aj.name}[{tj}]; "
                  f"closest = atom {kk} {ak.residue.name}/{ak.name}[{tk}] at {d[kk]*10:.3f} A", flush=True)
        if not np.isfinite(pe) or abs(pe) > 5e7 or fmax > 1e7:
            step = done + CHUNK
            print(f"\n*** seed {seed}: BLOW-UP at step {step} (pe={pe:.3e} kJ/mol, fmax={fmax:.2e}) ***")
            per = {i: sim.context.getState(getEnergy=True, groups={i}).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole) for i in names}
            print("  per-force-group energy (top diverging):")
            for i in sorted(names, key=lambda i: -abs(per[i]))[:6]:
                print(f"    {names[i]:42s} {per[i]:14.3e} kJ/mol")
            fnorm = np.linalg.norm(frc, axis=1)
            top = np.argsort(fnorm)[::-1][:6]
            print("  runaway atoms (max force):")
            for j in top:
                a = atoms[j]
                tag = "REACTIVE" if j in (C2, C6, C4, O3) else ("solute" if j in solute else a.residue.name)
                print(f"    atom {j:5d} {a.residue.name}/{a.name:4s} {a.element.symbol}  |F|={fnorm[j]:.2e}  [{tag}]")
            return step
        if done % 2000 == 0:
            pcc = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)
            dCC = np.linalg.norm(pcc[C2] - pcc[C6]); dCO = np.linalg.norm(pcc[C4] - pcc[O3])
            print(f"  seed {seed} step {done:5d}: pe={pe:11.1f} fmax={fmax:9.1f}  C2-C6={dCC:.2f} C4-O3={dCO:.2f}", flush=True)
    print(f"  seed {seed}: survived 20000 steps (no blow-up)")
    return None


for s in SEEDS:
    print(f"\n===== seed {s} =====")
    run_seed(s)
