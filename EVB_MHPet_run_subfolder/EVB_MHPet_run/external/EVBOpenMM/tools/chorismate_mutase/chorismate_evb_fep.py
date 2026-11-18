"""Chorismate->prephenate EVB mapping-FEP (periodic PME water).
Calibration run: profile + dG_dagger/dG_0 for given (alpha, H12). Iterate
alpha/H12 to hit experiment (dG! = 24.5, dG0 = -13.2 kcal/mol)."""
import argparse, json, numpy as np
from pathlib import Path
from openmm import app, unit
import openmm
from evbopenmm import EVBSystem
from evbopenmm.models import MorseBondParameter

D = Path(__file__).resolve().parent / "evb_inputs"

def build_evb():
    chg = np.load(D / "resp_charges.npz", allow_pickle=True)
    q1 = [float(x) for x in chg["state1_chorismate"]]
    q2 = [float(x) for x in chg["state2_prephenate"]]
    def refs(state, pdb):
        return [(state, a.residue.chain.id, int(a.residue.id), a.name)
                for a in app.PDBFile(str(D / pdb)).topology.atoms()]
    atom_mapping = dict(zip(refs("reactant", "reactant.pdb"), refs("product", "product.pdb")))
    P = lambda n: ("product", "A", 1, n)
    morse_map = {
        (P("C4"), P("O3")): MorseBondParameter(r0_nm=0.1437, de_kj_mol=212.9, alpha_per_nm=24.07),  # O7-C5 break
        (P("C2"), P("C6")): MorseBondParameter(r0_nm=0.1565, de_kj_mol=293.7, alpha_per_nm=18.57),  # C1-C9 form
    }
    evb = EVBSystem(
        reactant=str(D / "reactant.pdb"), product=str(D / "product.pdb"),
        atom_mapping=atom_mapping,
        ligand_sdf_files={"SUB": {"reactant": {"path": str(D / "chorismate.sdf"), "charges": q1},
                                  "product":  {"path": str(D / "prephenate.sdf"), "charges": q2}}},
        ligand_charges={"SUB": -2.0}, reactive_morse_parameters=morse_map,
        # Soft-core (Q6 Ci/ai) on the reactive atom elements: replaces the hard
        # LJ for the made/broken pairs so a bond broken in a state doesn't
        # singularity at its (still bonded-distance) geometry. C/O starting values.
        softpair_parameters_by_atom_type={"C": (91.0, 2.5), "O": (85.0, 2.5)},
    )
    evb.solvate_periodic_box_states(padding=1.2, neutralize=True, nonbonded_cutoff=1.0)
    return evb

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--run-dir", type=Path, required=True)
    p.add_argument("--lambda-step", type=float, default=-0.02)
    p.add_argument("--lambda-end", type=float, default=0.0)
    p.add_argument("--timestep-fs", type=float, default=1.0)
    p.add_argument("--equilibration-steps", type=int, default=2000)
    p.add_argument("--production-steps", type=int, default=20000)
    p.add_argument("--sample-interval", type=int, default=200)
    p.add_argument("--alpha-kcal-mol", type=float, default=-94.7)   # reference start
    p.add_argument("--hij-kcal-mol", type=float, default=86.8)      # reference start
    p.add_argument("--pre-equilibration-steps", type=int, default=20000)
    p.add_argument("--platform", default="CUDA")
    p.add_argument("--seed", type=int, default=1)
    a = p.parse_args()
    a.run_dir.mkdir(parents=True, exist_ok=True)

    evb = build_evb()
    topology = evb._modellers[evb._evb_system_source_state].topology
    integ = openmm.LangevinMiddleIntegrator(300*unit.kelvin, 1/unit.picosecond, 1*unit.femtosecond)
    integ.setRandomNumberSeed(a.seed)
    sim = app.Simulation(topology, evb._evb_system_scaffold, integ,
                         openmm.Platform.getPlatformByName(a.platform))
    sim.context.setPositions(evb.evb_initial_positions)
    evb.set_state_lambdas(sim, 1.0)
    sim.minimizeEnergy(maxIterations=500)
    print(f"[cm.fep] platform={a.platform} alpha={a.alpha_kcal_mol} H12={a.hij_kcal_mol} "
          f"windows~{int(1/abs(a.lambda_step))+1} prod={a.production_steps}", flush=True)

    analysis = evb.run_mapping_fep_evb_profile(
        simulation=sim, lambda_start=1.0, lambda_end=a.lambda_end, lambda_step=a.lambda_step,
        equilibration_steps=a.equilibration_steps, production_steps=a.production_steps,
        sample_interval=a.sample_interval, alpha_kcal_mol=a.alpha_kcal_mol,
        hij_kcal_mol=a.hij_kcal_mol, temperature=300, timestep=a.timestep_fs, friction=1.0,
        random_seed=a.seed, output_directory=a.run_dir,
        pre_equilibration=a.pre_equilibration_steps > 0,
        pre_equilibration_steps=(a.pre_equilibration_steps,) if a.pre_equilibration_steps > 0 else None,
        pre_equilibration_timesteps=(1.0 * unit.femtosecond,) if a.pre_equilibration_steps > 0 else None,
        pre_equilibration_temperatures=(300 * unit.kelvin,) if a.pre_equilibration_steps > 0 else None,
        pre_equilibration_lambda=1.0, platform=openmm.Platform.getPlatformByName(a.platform),
    )
    thermo = analysis.get("thermochemistry", {}) if isinstance(analysis, dict) else {}
    dG = analysis.get("dg_dagger_kcal_mol", thermo.get("dg_dagger_kcal_mol")) if isinstance(analysis, dict) else None
    dG0 = analysis.get("dg0_kcal_mol", thermo.get("dg0_kcal_mol")) if isinstance(analysis, dict) else None
    print(f"[cm.fep] dG_dagger={dG} kcal/mol  dG_0={dG0} kcal/mol  (targets 24.5 / -13.2)", flush=True)
    (a.run_dir / "result.json").write_text(json.dumps({"dG_dagger": dG, "dG_0": dG0,
        "alpha": a.alpha_kcal_mol, "hij": a.hij_kcal_mol}, default=str, indent=2))

if __name__ == "__main__":
    main()
