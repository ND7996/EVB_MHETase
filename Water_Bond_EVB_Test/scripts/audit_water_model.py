import sys,json
from pathlib import Path

from water_evb_trial import build,validate_inputs,INP,model_fingerprint
from openmm import app,unit
import openmm as mm
import argparse
parser=argparse.ArgumentParser(description='Audit charge, topology and exchange-energy symmetry of the water software test.')
parser.add_argument('--output',type=Path,default=Path('outputs/proton_exchange_trial/model_audit.json'))
args=parser.parse_args()
model=build();result=validate_inputs();energies={}
for name,system in model.build_state_systems().items():
 integ=mm.VerletIntegrator(.00025)
 context=mm.Context(system,integ,mm.Platform.getPlatformByName('Reference'))
 context.setPositions(app.PDBFile(str(INP/f'{name}.pdb')).positions)
 energies[name]=context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
 del context,integ
if abs(energies['reactant']-energies['product'])>=1e-6:
    raise ValueError(f'Endpoint symmetry failed: {energies}')
integ=mm.VerletIntegrator(.00025)
sim=app.Simulation(model.states['reactant'].topology,model.evb_scaffold,integ,mm.Platform.getPlatformByName('Reference'))
checks=[]
for lam in [1.,.75,.5]:
 pair=[]
 for name,l in [('reactant',lam),('product',1-lam)]:
  sim.context.setPositions(app.PDBFile(str(INP/f'{name}.pdb')).positions)
  model.set_state_lambdas(sim,l)
  pair.append(sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))
 checks.append({'lambda':lam,'energy_pair_kj_mol':pair,'absolute_difference_kj_mol':abs(pair[0]-pair[1])})
 if abs(pair[0]-pair[1])>=1e-6:
  raise ValueError(f'Mapping symmetry failed: {checks[-1]}')
result.update(runtime={'openmm_version': mm.version.version}, endpoint_energies_kj_mol=energies,scaffold_exchange_checks=checks,
 caveat='Symmetry checks validate implementation identities, not the physical force field or a barrier.')
args.output.parent.mkdir(parents=True,exist_ok=True)
args.output.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
