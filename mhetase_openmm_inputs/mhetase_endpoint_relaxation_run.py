"""Full-system MHETase R/P endpoint relaxation using OpenMM and prepared Systems.

Requires an explicit reviewed config and --run. It never parameterizes PDB files.
"""
from __future__ import annotations
import argparse
import json
import math
import os
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
SOURCE=Path(os.environ.get("EVBOPENMM_SRC",r"D:\EVBOpenMM\src"))
if str(SOURCE) not in sys.path: sys.path.insert(0,str(SOURCE))

def resolve(base:Path,value:str)->Path:
 p=Path(value).expanduser(); return (base/p).resolve() if not p.is_absolute() else p.resolve()

def main()->int:
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument("--config",type=Path,default=HERE/"mhetase_endpoint_relaxation_run.template.json")
 ap.add_argument("--state",choices=("R","P"),required=True)
 ap.add_argument("--run",action="store_true",help="Explicitly permit minimization/MD after review")
 a=ap.parse_args(); cp=a.config.resolve(); c=json.loads(cp.read_text(encoding="utf-8"))
 if c.get("schema")!="mhetase_endpoint_relaxation_run_v1": raise ValueError("Unsupported relaxation config schema")
 if c.get("status")!="reviewed_ready": raise RuntimeError("Config remains blocked until endpoint Systems/protocol are reviewed")
 if not a.run: raise RuntimeError("No relaxation launched. Pass --run only after review and authorization.")
 import openmm
 from openmm import app,unit
 base=cp.parent; shared=c["shared_settings"]; state=c["states"][a.state]
 pdb_path=resolve(base,state["pdb"]); xml_path=resolve(base,state["system_xml"])
 pdb=app.PDBFile(str(pdb_path)); system=openmm.XmlSerializer.deserialize(xml_path.read_text(encoding="utf-8"))
 atoms=list(pdb.topology.atoms())
 if system.getNumParticles()!=len(atoms): raise ValueError("System particle count and PDB topology disagree")
 water_names=set(shared["water_residue_names"])
 waters={atom.residue.index for atom in atoms if atom.residue.name in water_names}
 if len(waters)<int(shared["minimum_bulk_water_molecules"]): raise ValueError("Not enough bulk water for this configured relaxation")
 if not system.usesPeriodicBoundaryConditions(): raise ValueError("Periodic solvent System required")
 positions=pdb.getPositions(asNumpy=True); coords=positions.value_in_unit(unit.nanometer)
 excluded=set(shared.get("unrestrained_residue_names",[])); selected=[]
 for atom in atoms:
  element=atom.element.symbol if atom.element is not None else atom.name[:1]
  if element.upper()!="H" and atom.residue.name not in water_names|excluded: selected.append(atom.index)
 if not selected: raise ValueError("Empty restraint selection")
 restraint=openmm.CustomExternalForce("0.5*k_restraint*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
 restraint.addGlobalParameter("k_restraint",0.0)
 for name in ("x0","y0","z0"): restraint.addPerParticleParameter(name)
 for i in selected: restraint.addParticle(i,[float(v) for v in coords[i]])
 system.addForce(restraint)
 temp=float(shared["temperature_kelvin"]); dt=float(shared["timestep_fs"]); friction=float(shared["friction_per_ps"])
 if min(temp,dt,friction)<=0: raise ValueError("Invalid temperature/timestep/friction")
 ensemble=shared["ensemble"]
 if ensemble not in ("NVT","NPT"): raise ValueError("Select NVT or NPT")
 if ensemble=="NPT":
  if shared.get("pressure_bar") is None: raise ValueError("NPT requires pressure")
  system.addForce(openmm.MonteCarloBarostat(float(shared["pressure_bar"])*unit.bar,temp*unit.kelvin,int(shared["barostat_frequency_steps"])))
 integrator=openmm.LangevinMiddleIntegrator(temp*unit.kelvin,friction/unit.picosecond,dt*unit.femtoseconds)
 seed=int(state["random_seed"]); integrator.setRandomNumberSeed(seed)
 pname=shared.get("platform_name"); platform=openmm.Platform.getPlatformByName(pname) if pname else None
 props=shared.get("platform_properties",{})
 sim=app.Simulation(pdb.topology,system,integrator,platform,props) if platform else app.Simulation(pdb.topology,system,integrator)
 sim.context.setPositions(positions); sim.context.setVelocitiesToTemperature(temp*unit.kelvin,seed)
 out=resolve(base,state["output_directory"])
 if out.exists() and any(out.iterdir()): raise FileExistsError(f"Refusing to overwrite nonempty output: {out}")
 out.mkdir(parents=True,exist_ok=True); report=[]
 for i,stage in enumerate(c["stages"]):
  steps=stage.get("steps"); k=stage.get("restraint_k_kj_mol_nm2"); iterations=stage.get("minimize_iterations",0)
  if type(steps) is not int or steps<0 or not isinstance(k,(int,float)) or not math.isfinite(k) or k<0: raise ValueError(f"Incomplete/invalid stage {stage.get('name')}")
  sim.context.setParameter("k_restraint",float(k))
  if iterations:
   if type(iterations) is not int or iterations<0: raise ValueError("Invalid minimize iteration count")
   sim.minimizeEnergy(maxIterations=iterations)
  if steps: sim.step(steps)
  state_out=sim.context.getState(getEnergy=True,getPositions=True,getPeriodicBoxVectors=True)
  energy=state_out.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
  if not math.isfinite(energy): raise FloatingPointError("Nonfinite endpoint energy")
  with (out/f"{i:02d}_{stage['name']}.pdb").open("w") as fh: app.PDBFile.writeFile(pdb.topology,state_out.getPositions(),fh,keepIds=True)
  report.append({"stage":stage["name"],"steps":steps,"restraint_k_kj_mol_nm2":k,"energy_kj_mol":energy})
 final=sim.context.getState(getPositions=True,getPeriodicBoxVectors=True)
 if system.usesPeriodicBoundaryConditions():
  box=final.getPeriodicBoxVectors(); system.setDefaultPeriodicBoxVectors(*box); pdb.topology.setPeriodicBoxVectors(box)
 # Remove only the extra barostat (if present) and positional-restraint force.
 system.removeForce(system.getNumForces()-1)
 if ensemble=="NPT": system.removeForce(system.getNumForces()-1)
 with (out/"final.pdb").open("w") as fh: app.PDBFile.writeFile(pdb.topology,final.getPositions(),fh,keepIds=True)
 (out/"final_system.xml").write_text(openmm.XmlSerializer.serialize(system),encoding="utf-8")
 sim.saveState(str(out/"final_state.xml"))
 (out/"relaxation_summary.json").write_text(json.dumps({"state":a.state,"seed":seed,"ensemble":ensemble,"temperature_kelvin":temp,"timestep_fs":dt,"friction_per_ps":friction,"restraint_atoms":len(selected),"stages":report},indent=2)+"\n",encoding="utf-8")
 return 0
if __name__=="__main__": raise SystemExit(main())

