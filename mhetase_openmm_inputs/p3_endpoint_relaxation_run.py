"""Gated independent endpoint relaxation for the P3 OpenMM state Systems."""
import argparse,json,math,os,sys
from pathlib import Path
P=Path(__file__).resolve().parent
S=Path(os.environ.get("EVBOPENMM_SRC",r"D:\EVBOpenMM\src"))
if str(S) not in sys.path: sys.path.insert(0,str(S))
def resolve(base,x):
 q=Path(x).expanduser()
 return (base/q).resolve() if not q.is_absolute() else q.resolve()
def read_structure(path,app):
 return app.PDBxFile(str(path)) if path.suffix.lower() in ('.cif','.pdbx') else app.PDBFile(str(path))
def write_structure(path,app,topology,positions):
 writer=app.PDBxFile.writeFile if path.suffix.lower() in ('.cif','.pdbx') else app.PDBFile.writeFile
 with path.open('w',encoding='utf-8') as fh: writer(topology,positions,fh,keepIds=True)
def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument("--config",type=Path,default=P/"p3_endpoint_relaxation_run.template.json")
 ap.add_argument("--state",choices=("R","P"),required=True)
 ap.add_argument("--run",action="store_true",help="Explicitly permit endpoint minimization/MD after review.")
 a=ap.parse_args(); cp=a.config.resolve(); c=json.loads(cp.read_text(encoding="utf-8"))
 if c.get("schema")!="mhetase_p3_endpoint_relaxation_run_v1": raise ValueError("Unsupported schema")
 if c.get("status")!="reviewed_ready": raise RuntimeError("Config is blocked until systems and protocol are reviewed")
 if not a.run: raise RuntimeError("No relaxation run. Pass --run only after all gates pass.")
 import openmm
 from openmm import app,unit
 base=cp.parent; s=c["shared_settings"]; state=c["states"][a.state]
 pdb_path=resolve(base,state["pdb"]); xml_path=resolve(base,state["system_xml"])
 if not pdb_path.is_file() or not xml_path.is_file(): raise FileNotFoundError("Endpoint PDB or System XML is missing")
 pdb=read_structure(pdb_path,app); system=openmm.XmlSerializer.deserialize(xml_path.read_text(encoding="utf-8"))
 atoms=list(pdb.topology.atoms())
 if system.getNumParticles()!=len(atoms): raise ValueError("System particle count does not match endpoint PDB atoms")
 masses=[system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(system.getNumParticles())]
 if any(not math.isfinite(x) or x<0 for x in masses): raise ValueError("System has invalid particle masses")
 water_names=set(s["water_residue_names"])
 waters={a.residue.index for a in atoms if a.residue.name in water_names}
 if len(waters)<int(s["minimum_bulk_water_molecules"]): raise ValueError("Endpoint is not bulk-solvated to the configured water minimum")
 if s.get("require_periodic_box",True) and not system.usesPeriodicBoundaryConditions():
  raise ValueError("Explicit-solvent preparation requires a periodic OpenMM System")
 positions=pdb.getPositions(asNumpy=True); coords_nm=positions.value_in_unit(unit.nanometer)
 exclude=set(s.get("unrestrained_residue_names",[]))
 selected=[]
 for atom in atoms:
  element=atom.element.symbol if atom.element is not None else atom.name[:1]
  if element.upper()!="H" and atom.residue.name not in water_names|exclude:
   selected.append(atom.index)
 if not selected: raise ValueError("Positional-restraint selection is empty")
 rest=openmm.CustomExternalForce("0.5*k_restraint*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
 rest.addGlobalParameter("k_restraint",0.0)
 for name in ("x0","y0","z0"): rest.addPerParticleParameter(name)
 for i in selected:
  xyz=[float(v) for v in coords_nm[i]]
  rest.addParticle(i,list(xyz))
 system.addForce(rest)
 temperature=float(s["temperature_kelvin"]); dt=float(s["timestep_fs"]); friction=float(s["friction_per_ps"])
 if min(temperature,dt,friction)<=0: raise ValueError("Temperature, timestep, and friction must be positive")
 ensemble=s.get("ensemble")
 if ensemble not in ("NVT","NPT"): raise ValueError("ensemble must be NVT or NPT")
 if ensemble=="NPT":
  if not system.usesPeriodicBoundaryConditions() or s.get("pressure_bar") is None:
   raise ValueError("NPT requires periodic boundaries and an explicit pressure_bar")
  system.addForce(openmm.MonteCarloBarostat(float(s["pressure_bar"])*unit.bar,temperature*unit.kelvin,int(s["barostat_frequency_steps"])))
 integrator=openmm.LangevinMiddleIntegrator(temperature*unit.kelvin,friction/unit.picosecond,dt*unit.femtoseconds)
 seed=int(state["random_seed"]); integrator.setRandomNumberSeed(seed)
 platform_name=s.get("platform_name"); platform=openmm.Platform.getPlatformByName(platform_name) if platform_name else None
 properties=s.get("platform_properties",{})
 sim=app.Simulation(pdb.topology,system,integrator,platform,properties) if platform else app.Simulation(pdb.topology,system,integrator)
 sim.context.setPositions(positions); sim.context.setVelocitiesToTemperature(temperature*unit.kelvin,seed)
 out=resolve(base,state["output_directory"])
 if out.exists() and any(out.iterdir()): raise FileExistsError(f"Refusing to overwrite nonempty directory: {out}")
 out.mkdir(parents=True,exist_ok=True); report=[]
 for index,stage in enumerate(c["stages"]):
  k=stage.get("restraint_k_kj_mol_nm2"); steps=stage.get("steps")
  if k is None or not math.isfinite(float(k)) or k<0: raise ValueError(f"Stage {index} needs nonnegative restraint k")
  if steps is None or type(steps)!=int or steps<0: raise ValueError(f"Stage {index} needs nonnegative integer steps")
  sim.context.setParameter("k_restraint",float(k))
  iterations=stage.get("minimize_iterations",0)
  if type(iterations)!=int or iterations<0: raise ValueError(f"Bad minimize_iterations in stage {index}")
  if iterations: sim.minimizeEnergy(maxIterations=iterations)
  if steps: sim.step(steps)
  st=sim.context.getState(getEnergy=True,getPositions=True)
  energy=st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
  if not math.isfinite(energy): raise FloatingPointError(f"Nonfinite energy after stage {stage['name']}")
  write_structure(out/f"{index:02d}_{stage['name']}{pdb_path.suffix.lower()}",app,pdb.topology,st.getPositions())
  sim.saveState(str(out/f"{index:02d}_{stage['name']}.xml"))
  report.append({"stage":stage["name"],"steps":steps,"restraint_k_kj_mol_nm2":k,"potential_energy_kj_mol":energy})
 final_state=sim.context.getState(getPositions=True,getPeriodicBoxVectors=True)
 if system.usesPeriodicBoundaryConditions():
  box=final_state.getPeriodicBoxVectors()
  system.setDefaultPeriodicBoxVectors(*box)
  pdb.topology.setPeriodicBoxVectors(box)
 nremove=1+(1 if ensemble=="NPT" else 0)
 for _ in range(nremove):
  system.removeForce(system.getNumForces()-1)
 write_structure(out/f"final{pdb_path.suffix.lower()}",app,pdb.topology,final_state.getPositions())
 (out/"final_system.xml").write_text(openmm.XmlSerializer.serialize(system),encoding="utf-8")
 sim.saveState(str(out/"final_state.xml"))
 (out/"relaxation_summary.json").write_text(json.dumps({"state":a.state,"seed":seed,"ensemble":ensemble,"temperature_kelvin":temperature,"timestep_fs":dt,"friction_per_ps":friction,"restraint_atoms":len(selected),"stages":report},indent=2)+"\n")
 return 0
if __name__=="__main__": raise SystemExit(main())
