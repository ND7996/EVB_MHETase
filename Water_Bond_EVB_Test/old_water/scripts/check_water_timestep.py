#!/usr/bin/env python3
"""Fixed-duration NVE integration check for the illustrative water exchange model."""
import argparse
import json
import math
from pathlib import Path
import openmm as mm
from openmm import app, unit
from water_evb_trial import INP, build, model_fingerprint


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('outputs/proton_exchange_trial/timestep_check.json'))
    parser.add_argument('--duration-fs',type=float,default=1000.)
    args=parser.parse_args()
    if not math.isfinite(args.duration_fs) or args.duration_fs < 10 or args.duration_fs % 10:
        parser.error('--duration-fs must be a positive multiple of 10 fs')
    model=build()
    results=[]
    kbt=unit.MOLAR_GAS_CONSTANT_R*300*unit.kelvin
    scale=kbt.value_in_unit(unit.kilojoule_per_mole)*model.states['reactant'].n_atoms
    for lam in (1.,.5,0.):
        # Identical starting geometry and minimization protocol for each timestep.
        for dt in (.25,.5,1.):
            integrator=mm.VerletIntegrator(dt*unit.femtosecond)
            sim=app.Simulation(model.states['reactant'].topology,model.evb_scaffold,integrator,mm.Platform.getPlatformByName('Reference'))
            r=app.PDBFile(str(INP/'reactant.pdb')).positions.value_in_unit(unit.nanometer)
            p=app.PDBFile(str(INP/'product.pdb')).positions.value_in_unit(unit.nanometer)
            xyz=[mm.Vec3(*(lam*a[k]+(1-lam)*b[k] for k in range(3))) for a,b in zip(r,p)]
            sim.context.setPositions(xyz*unit.nanometer)
            model.set_state_lambdas(sim,lam)
            sim.minimizeEnergy(maxIterations=5000)
            sim.context.setVelocitiesToTemperature(300*unit.kelvin,19)
            def total():
                state=sim.context.getState(getEnergy=True)
                return (state.getPotentialEnergy()+state.getKineticEnergy()).value_in_unit(unit.kilojoule_per_mole)
            initial=total();energies=[initial]
            interval=int(round(10/dt));steps=int(round(args.duration_fs/dt))
            for start in range(0,steps,interval):
                sim.step(min(interval,steps-start));energies.append(total())
            maximum=max(abs(e-initial) for e in energies)
            row={'lambda_reactant':lam,'timestep_fs':dt,'duration_fs':args.duration_fs,
                 'steps':steps,'max_total_energy_deviation_kj_mol':maximum,
                 'deviation_per_atom_kbt':maximum/scale,
                 'finite':all(math.isfinite(e) for e in energies),
                 'passes_energy_screen':math.isfinite(maximum) and maximum/scale < .05}
            results.append(row);print(json.dumps(row),flush=True)
            del sim,integrator
    payload={'model_fingerprint':model_fingerprint(),'method':'NVE after per-lambda minimization; 300 K initialization, seed 19, Reference platform; energy sampled every 10 fs',
             'screen':'Maximum energy deviation below 0.05*N_atoms*kBT; an integration screen only, not chemical or sampling validation.',
             'results':results}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(payload,indent=2)+'\n')


if __name__=='__main__':main()
