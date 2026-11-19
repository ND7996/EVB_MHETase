"""Smoke test: chorismate->prephenate 2-state EVB end-to-end with per-state
ligand parameterization (PR-A) + preset RESP charges (PR-B) + periodic PME."""
import numpy as np
from openmm import app, unit
import openmm
from evbopenmm import EVBSystem
from evbopenmm.models import MorseBondParameter

D = "evb_inputs"
chg = np.load(f"{D}/resp_charges.npz", allow_pickle=True)
q1 = [float(x) for x in chg["state1_chorismate"]]
q2 = [float(x) for x in chg["state2_prephenate"]]

def refs(state, pdb):
    return [(state, a.residue.chain.id, int(a.residue.id), a.name)
            for a in app.PDBFile(f"{D}/{pdb}").topology.atoms()]
atom_mapping = dict(zip(refs("reactant", "reactant.pdb"), refs("product", "product.pdb")))

# Two distinct Morse, keyed by the detected reactive pairs (canonical product refs)
P = lambda n: ("product", "A", 1, n)
morse_map = {
    (P("C4"), P("O3")): MorseBondParameter(r0_nm=0.1437, de_kj_mol=212.9, alpha_per_nm=24.07),  # O7-C5 breaking
    (P("C2"), P("C6")): MorseBondParameter(r0_nm=0.1565, de_kj_mol=293.7, alpha_per_nm=18.57),  # C1-C9 forming
}

evb = EVBSystem(
    reactant=f"{D}/reactant.pdb",
    product=f"{D}/product.pdb",
    atom_mapping=atom_mapping,
    ligand_sdf_files={"SUB": {
        "reactant": {"path": f"{D}/chorismate.sdf", "charges": q1},
        "product":  {"path": f"{D}/prephenate.sdf", "charges": q2},
    }},
    ligand_charges={"SUB": -2.0},
    reactive_morse_parameters=morse_map,
)
print("EVB built; reactive pairs:", list(evb.get_forming_breaking_bond_pairs()))

summary = evb.solvate_periodic_box_states(padding=1.2, neutralize=True, nonbonded_cutoff=1.0)
print(f"solvated: mode={summary['solvation_mode']} box_edges(nm)={[round(x,2) for x in summary['box_edges_nm']]}")
n = evb._evb_system_scaffold.getNumParticles()
print(f"scaffold particles: {n}  boundary={evb._boundary_mode}")

topology = evb._modellers[evb._evb_system_source_state].topology
integ = openmm.LangevinMiddleIntegrator(300*unit.kelvin, 1/unit.picosecond, 0.5*unit.femtosecond)
sim = app.Simulation(topology, evb._evb_system_scaffold, integ,
                     openmm.Platform.getPlatformByName("Reference"))
sim.context.setPositions(evb.evb_initial_positions)
for lam in (1.0, 0.5, 0.0):
    evb.set_state_lambdas(sim, lam)
    e = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    print(f"  lambda={lam}: E={e:.1f} kJ/mol  finite={e==e and abs(e)<1e9}")
evb.set_state_lambdas(sim, 0.5)
sim.step(50)
print("step(50) at lambda=0.5 OK -- SMOKE PASSED")
