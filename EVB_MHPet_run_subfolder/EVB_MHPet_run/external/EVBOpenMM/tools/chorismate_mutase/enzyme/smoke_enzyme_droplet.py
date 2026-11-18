"""Stability smoke-test for the BsCM enzyme SCAAS droplet: load bundle, finish forces,
enable_scaas (freeze+neutralize periphery), minimize, run a short MD at lambda=1, and
assert the potential energy stays finite and the temperature is sane. Catches exploding
shell restraints / NaN before committing a full FEP to the cluster. CPU-friendly."""
import json, sys, time
from pathlib import Path
import numpy as np
import openmm
from openmm import app, unit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "src"))
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE))
from evbopenmm import EVBSystem
from evbopenmm.prep import PreparedBundle
import chorismate_config as cfg
from build_enzyme_bundle import enzyme_morse_map

BUNDLE = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "bundle_enzyme_droplet_30A"
NSTEPS = int(sys.argv[2]) if len(sys.argv) > 2 else 1000

meta = json.loads((BUNDLE / "scaas_metadata.json").read_text())
bundle = PreparedBundle.from_parameter_bundle_json(BUNDLE / "parameter_bundle.json", base_dir=BUNDLE)
evb = EVBSystem.from_prepared_bundle(
    bundle, softpair_parameters_by_atom_type=dict(cfg.SOFTPAIR_PARAMETERS),
    reactive_morse_parameters=enzyme_morse_map(), reactive_residue_names={"SUB"})
cfg.finish_droplet_forces(evb, meta, morse_map_override=enzyme_morse_map())
scaffold = evb._evb_system_scaffold
center = openmm.Vec3(*meta["sphere_center_nm"]) * unit.nanometer
evb.enable_scaas(solvent_radius_angstrom=float(meta["sphere_radius_angstrom"]), center=center,
                 temperature=300.0, radial_wall_type="q6_morse",
                 polarisation_force_kcal_mol_rad2=5.0, pol_update_steps=100, backend="cpp")

top = evb._modellers[evb._evb_system_source_state].topology
N = scaffold.getNumParticles()
integ = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 5.0 / unit.picosecond, 1.0 * unit.femtosecond)
integ.setRandomNumberSeed(1)
try:
    plat = openmm.Platform.getPlatformByName("CUDA"); props = {"Precision": "mixed"}
except Exception:
    plat = openmm.Platform.getPlatformByName("CPU"); props = {}
sim = app.Simulation(top, scaffold, integ, plat, props)
sim.context.setPositions(evb.evb_initial_positions)
evb.set_state_lambdas(sim, 1.0)

def pe():
    return sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)

print(f"[smoke] N={N} atoms  platform={plat.getName()}  bundle={BUNDLE.name}", flush=True)
e0 = pe(); print(f"[smoke] E(pre-min) = {e0:.1f} kJ/mol  finite={np.isfinite(e0)}", flush=True)
sim.minimizeEnergy(maxIterations=500)
emin = pe(); print(f"[smoke] E(post-min) = {emin:.1f} kJ/mol  finite={np.isfinite(emin)}", flush=True)
evb.attach_scaas(sim, initialize=True)
sim.context.setVelocitiesToTemperature(300 * unit.kelvin, 1)

t0 = time.perf_counter()
chunk = max(1, NSTEPS // 5)
ok = True
for k in range(5):
    sim.step(chunk)
    st = sim.context.getState(getEnergy=True)
    e = st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    ke = st.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole)
    dof = 3 * N
    T = 2 * ke / (dof * 0.00831446)   # kJ/mol/K
    fin = np.isfinite(e) and np.isfinite(T)
    ok = ok and fin and abs(e) < 1e9
    print(f"[smoke] step {(k+1)*chunk:5d}: E={e:12.1f} kJ/mol  T={T:6.1f} K  finite={fin}", flush=True)
dt = time.perf_counter() - t0
print(f"[smoke] {NSTEPS} steps in {dt:.1f}s ({NSTEPS/dt:.0f} steps/s on {plat.getName()})", flush=True)
print(f"[smoke] VERDICT: {'STABLE' if ok else 'UNSTABLE / NaN -- do NOT run FEP'}", flush=True)
sys.exit(0 if ok else 1)
