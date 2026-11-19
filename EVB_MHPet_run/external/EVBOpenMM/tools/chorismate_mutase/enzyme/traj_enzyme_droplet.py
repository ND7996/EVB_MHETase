"""Short inspection trajectory of the BsCM enzyme SCAAS droplet at lambda=1 (reactant).
Writes a topology PDB + a DCD so the setup can be eyeballed in PyMOL/VMD before committing
a full FEP: is the substrate seated in the pocket, is the water sphere intact, does the
frozen/neutralized periphery hold, does anything diffuse or explode?"""
import json, sys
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

BUNDLE = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "bundle_enzyme_droplet_30A_noc"
PS = float(sys.argv[2]) if len(sys.argv) > 2 else 100.0
OUT = Path(sys.argv[3]) if len(sys.argv) > 3 else HERE / "traj_inspect"
OUT.mkdir(parents=True, exist_ok=True)

meta = json.loads((BUNDLE / "scaas_metadata.json").read_text())
bundle = PreparedBundle.from_parameter_bundle_json(BUNDLE / "parameter_bundle.json", base_dir=BUNDLE)
evb = EVBSystem.from_prepared_bundle(
    bundle, softpair_parameters_by_atom_type=dict(cfg.SOFTPAIR_PARAMETERS),
    reactive_morse_parameters=enzyme_morse_map(), reactive_residue_names={"SUB"})
cfg.finish_droplet_forces(evb, meta, morse_map_override=enzyme_morse_map())
scaffold = evb._evb_system_scaffold
center = openmm.Vec3(*meta["sphere_center_nm"]) * unit.nanometer
R_A = float(meta["sphere_radius_angstrom"])
evb.enable_scaas(solvent_radius_angstrom=R_A, center=center, temperature=300.0,
                 radial_wall_type="q6_morse", polarisation_force_kcal_mol_rad2=5.0,
                 pol_update_steps=100, backend="cpp")

top = evb._modellers[evb._evb_system_source_state].topology
N = scaffold.getNumParticles()
integ = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 5.0 / unit.picosecond, 1.0 * unit.femtosecond)
integ.setRandomNumberSeed(1)
plat = openmm.Platform.getPlatformByName("CUDA")
sim = app.Simulation(top, scaffold, integ, plat, {"Precision": "mixed"})
sim.context.setPositions(evb.evb_initial_positions)
evb.set_state_lambdas(sim, 1.0)
sim.minimizeEnergy(maxIterations=500)
evb.attach_scaas(sim, initialize=True)
sim.context.setVelocitiesToTemperature(300 * unit.kelvin, 1)

# topology PDB (post-min positions)
with open(OUT / "topology.pdb", "w") as fh:
    app.PDBFile.writeFile(top, sim.context.getState(getPositions=True).getPositions(), fh)

nframes = int(PS)  # 1 frame / ps
sim.reporters.append(app.DCDReporter(str(OUT / "coordinates.dcd"), 1000))
sim.reporters.append(app.StateDataReporter(sys.stdout, 10000, step=True,
                     potentialEnergy=True, temperature=True, speed=True))
print(f"[traj] N={N} atoms, {PS:.0f} ps at lambda=1, 1 frame/ps -> {OUT}", flush=True)
sim.step(int(PS * 1000))

# quick geometry summary
sub = [a.index for a in top.atoms() if a.residue.name.strip().upper() == "SUB"]
sub_heavy = [a.index for a in top.atoms() if a.residue.name.strip().upper() == "SUB" and a.element.symbol != "H"]
p = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)
c = np.asarray(meta["sphere_center_nm"], float) * 10.0
com = p[sub_heavy].mean(0); d_com = np.linalg.norm(com - c)
max_r = np.linalg.norm(p[sub] - c, axis=1).max()
print(f"[traj] final: substrate COM dist from center = {d_com:.1f} A ; "
      f"max substrate-atom radius = {max_r:.1f} A (sphere R={R_A}) ; "
      f"{'OK (no escape)' if max_r < R_A + 5 else 'ESCAPE!'}", flush=True)
print(f"[traj] DONE -> {OUT}/topology.pdb + coordinates.dcd", flush=True)
