"""P3 OpenMM direct-API mapping-FEP runner. Requires reviewed inputs and --run."""
import argparse,hashlib,json,math,os,sys
from pathlib import Path
P=Path(__file__).resolve().parent
S=Path(os.environ.get("EVBOPENMM_SRC",r"D:\EVBOpenMM\src"))
for x in (S,P):
 if str(x) not in sys.path: sys.path.insert(0,str(x))
from build_p3_mhetase_evb import build as build_system, _topology_reference_indices
from p3_reaction_geometry_reporter import P3ReactionGeometryReporter
def path(base,x):
 q=Path(x).expanduser()
 return (base/q).resolve() if not q.is_absolute() else q.resolve()
def read_structure(path,app):
 return app.PDBxFile(str(path)) if path.suffix.lower() in ('.cif','.pdbx') else app.PDBFile(str(path))
def sha256_file(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as stream:
  for block in iter(lambda:stream.read(1024*1024),b''):
   h.update(block)
 return h.hexdigest()
def main():
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument("--config",type=Path,default=P/"p3_mapping_fep_run.template.json")
 ap.add_argument("--run",action="store_true")
 a=ap.parse_args(); cp=a.config.resolve(); c=json.loads(cp.read_text())
 if c.get("schema")!="mhetase_p3_mapping_fep_run_v1": raise ValueError("Bad schema")
 if c.get("status")!="reviewed_ready": raise RuntimeError("Config not reviewed_ready")
 if not a.run: raise RuntimeError("No simulation run; --run is required")
 b=cp.parent; names=("r_pdb","p_pdb","r_system","p_system","mapping","qm_region","parameters")
 d={n:path(b,c["inputs"][n]) for n in names}
 for n,v in d.items():
  if not v.is_file(): raise FileNotFoundError(f"Missing {n}: {v}")
 import openmm
 from openmm import app,unit
 rtop=read_structure(d["r_pdb"],app); ptop=read_structure(d["p_pdb"],app)
 rsys=openmm.XmlSerializer.deserialize(d["r_system"].read_text(encoding="utf-8"))
 psys=openmm.XmlSerializer.deserialize(d["p_system"].read_text(encoding="utf-8"))
 water_names=set(c.get("water_residue_names",["HOH","WAT","SOL","TIP3","TIP3P"]))
 for label,top,system in (("R",rtop,rsys),("P",ptop,psys)):
  if system.getNumParticles()!=sum(1 for _ in top.topology.atoms()):
   raise ValueError(f"{label} System particle count does not match its relaxed PDB")
  waters={atom.residue.index for atom in top.topology.atoms() if atom.residue.name in water_names}
  min_waters=int(c.get("minimum_bulk_water_molecules",100))
  if min_waters<1: raise ValueError("minimum_bulk_water_molecules must be positive")
  if len(waters)<min_waters: raise ValueError(f"{label} endpoint has fewer than {min_waters} bulk-water residues")
  if not system.usesPeriodicBoundaryConditions():
   raise ValueError(f"{label} endpoint System lacks periodic boundaries")
 rb=[v.value_in_unit(unit.nanometer) for v in rsys.getDefaultPeriodicBoxVectors()]
 pb=[v.value_in_unit(unit.nanometer) for v in psys.getDefaultPeriodicBoxVectors()]
 if any(abs(float(rb[i][j])-float(pb[i][j]))>1e-5 for i in range(3) for j in range(3)):
  raise ValueError("Relaxed R and P System boxes differ; reconcile to a common EVB box before FEP")
 s=c["sampling"]; w=s["lambda_schedule"]
 geometry_output=c.get("reaction_geometry_output",{})
 if geometry_output.get("enabled") is not True: raise ValueError("P3 mechanism validation requires reaction_geometry_output.enabled=true")
 geometry_file=geometry_output.get("file_name")
 if not isinstance(geometry_file,str) or Path(geometry_file).name!=geometry_file or not geometry_file.lower().endswith(".csv"):
  raise ValueError("reaction_geometry_output.file_name must be a simple CSV filename")
 coordinate_output=c.get("coordinate_trajectory_output",{})
 if coordinate_output.get("enabled") is not True:
  raise ValueError("P3 mechanism/path review requires coordinate_trajectory_output.enabled=true")
 trajectory_file=coordinate_output.get("trajectory_file_name")
 topology_file=coordinate_output.get("topology_file_name")
 if not isinstance(trajectory_file,str) or Path(trajectory_file).name!=trajectory_file or not trajectory_file.lower().endswith(".dcd"):
  raise ValueError("coordinate_trajectory_output.trajectory_file_name must be a simple DCD filename")
 if not isinstance(topology_file,str) or Path(topology_file).name!=topology_file or not topology_file.lower().endswith(".pdb"):
  raise ValueError("coordinate_trajectory_output.topology_file_name must be a simple PDB filename")
 if coordinate_output.get("expected_atom_count")!=84699:
  raise ValueError("coordinate_trajectory_output.expected_atom_count must match the audited full P3 particle count of 84699")
 if coordinate_output.get("periodic_imaging") is not True:
  raise ValueError("P3 mechanism trajectory output requires periodic molecule imaging")
 raw_output=c.get("raw_energy_output",{})
 raw_file=raw_output.get("file_name")
 if raw_output.get("enabled") is not True or not isinstance(raw_file,str) or Path(raw_file).name!=raw_file or not raw_file.lower().endswith(".json"):
  raise ValueError("raw_energy_output must be enabled with a simple JSON filename")
 if len(w)<3 or w[0]!={"R":1.0,"P":0.0} or w[-1]!={"R":0.0,"P":1.0}: raise ValueError("Bad endpoint lambda schedule")
 for i,q in enumerate(w):
  if not isinstance(q,dict) or set(q)!={"R","P"}: raise ValueError("Each lambda window must contain exactly R and P")
  r,p=float(q["R"]),float(q["P"])
  if abs(r+p-1)>1e-8 or min(r,p)<0 or max(r,p)>1: raise ValueError("Invalid lambda window")
  if i and r>=float(w[i-1]["R"]): raise ValueError("Lambda schedule must progress strictly from R to P")
 for n in ("temperature_kelvin","timestep_fs","friction_per_ps"):
  v=s[n]
  if isinstance(v,bool) or not isinstance(v,(int,float)) or not math.isfinite(v) or v<=0: raise ValueError(f"Invalid sampling.{n}")
 for n in ("equilibration_steps_per_window","production_steps_per_window","sample_interval_steps","n_gap_bins","min_points_per_bin"):
  v=s[n]
  if type(v) is not int or v<=0: raise ValueError(f"sampling.{n} must be a positive integer")
 seeds=s["replica_seeds"]
 if not seeds or len(set(seeds))!=len(seeds) or any(type(x)!=int or x<0 for x in seeds): raise ValueError("Need unique replica seeds")
 source_hashes={name:sha256_file(file) for name,file in d.items()}
 source_hashes["run_config_sha256"]=sha256_file(cp)
 evb=build_system(argparse.Namespace(**d,output=path(b,c["scaffold_output"]),precalibration=True))
 scaffold_path=path(b,c["scaffold_output"])
 source_hashes["evb_scaffold_sha256"]=sha256_file(scaffold_path)
 import openmm
 pn=s.get("platform_name"); platform=openmm.Platform.getPlatformByName(pn) if pn else None
 props=s.get("platform_properties",{})
 if not isinstance(props,dict): raise ValueError("platform_properties must be an object")
 eq_steps=int(s["equilibration_steps_per_window"])
 prod_steps=int(s["production_steps_per_window"])
 sample_steps=int(s["sample_interval_steps"])
 if eq_steps % sample_steps or prod_steps % sample_steps:
  raise ValueError("For exact geometry-to-FEP sample alignment, equilibration and production steps must be multiples of sample_interval_steps")
 index=_topology_reference_indices(d["r_pdb"],"R")
 refs={
  "C1":("R","1",183,"C1"), "O2":("R","1",183,"O2"),
  "SerO1":("R","1",183,"O1"), "waterO":("R","1",562,"O"),
  "H2":("R","1",562,"H2"), "HisNE2":("R","1",486,"NE2"),
 }
 try:
  atom_index={name:index[ref] for name,ref in refs.items()}
 except KeyError as exc:
  raise ValueError(f"Missing P3 reactive-path atom in relaxed R topology: {exc.args[0]!r}") from exc
 atom_pairs={
  "C1_waterO":(atom_index["C1"],atom_index["waterO"]),
  "C1_SerO1":(atom_index["C1"],atom_index["SerO1"]),
  "waterO_H2":(atom_index["waterO"],atom_index["H2"]),
  "HisNE2_H2":(atom_index["HisNE2"],atom_index["H2"]),
  "SerO1_H2":(atom_index["SerO1"],atom_index["H2"]),
  "C1_O2":(atom_index["C1"],atom_index["O2"]),
 }
 lambda_names=getattr(evb,"_state_lambda_parameter_names",{})
 if set(lambda_names)!={"R","P"} or not all(isinstance(v,str) and v for v in lambda_names.values()):
  raise ValueError("EVBOpenMM did not expose valid R/P lambda parameter names")
 r_state=evb.states["R"]
 if evb.evb_scaffold is None or evb.evb_scaffold.getNumParticles()!=len(r_state.positions):
  raise ValueError("EVB scaffold does not match the R-state atom order/particle count")
 for seed in seeds:
  out=path(b,c["output_directory"])/f"replica_{seed}"
  if out.exists() and any(out.iterdir()): raise FileExistsError(f"Refusing overwrite: {out}")
  out.mkdir(parents=True,exist_ok=True)
  geometry_path=out/geometry_file
  trajectory_path=out/trajectory_file
  topology_path=out/topology_file
  integrator=openmm.LangevinMiddleIntegrator(float(s["temperature_kelvin"])*unit.kelvin,float(s["friction_per_ps"])/unit.picosecond,float(s["timestep_fs"])*unit.femtoseconds)
  integrator.setRandomNumberSeed(seed)
  simulation=app.Simulation(r_state.topology,evb.evb_scaffold,integrator,platform,props) if platform else app.Simulation(r_state.topology,evb.evb_scaffold,integrator)
  simulation.context.setPositions(r_state.positions)
  simulation.context.setVelocitiesToTemperature(float(s["temperature_kelvin"])*unit.kelvin,seed)
  initial_state=simulation.context.getState(getPositions=True)
  with topology_path.open("w",encoding="utf-8") as handle:
   app.PDBFile.writeFile(r_state.topology,initial_state.getPositions(),handle,keepIds=True)
  reporter=P3ReactionGeometryReporter(
   geometry_path,interval_steps=sample_steps,timestep_fs=float(s["timestep_fs"]),
   atom_pairs=atom_pairs,lambda_parameter_names=lambda_names,lambda_schedule=w,
   equilibration_steps=eq_steps,production_steps=prod_steps)
  simulation.reporters.append(reporter)
  coordinate_reporter=app.DCDReporter(str(trajectory_path),sample_steps,enforcePeriodicBox=coordinate_output["periodic_imaging"])
  simulation.reporters.append(coordinate_reporter)
  try:
   raw_windows=evb.collect_mapping_fep_samples(simulation=simulation,lambda_schedule=w,equilibration_steps=eq_steps,
    production_steps=prod_steps,sample_interval=sample_steps,temperature=float(s["temperature_kelvin"]),
    timestep=float(s["timestep_fs"]),friction=float(s["friction_per_ps"]),random_seed=seed,
    platform=platform,platform_properties=props)
   mapping_analysis=evb.analyze_mapping_fep_umbrella(raw_windows,temperature=float(s["temperature_kelvin"]),
    skip_samples=0,n_gap_bins=s["n_gap_bins"],min_points_per_bin=s["min_points_per_bin"],input_energy_unit="kJ/mol")
   evb._write_mapping_fep_outputs(mapping_analysis,output_directory=out)
   if not raw_windows or len(raw_windows)!=len(w):
    raise RuntimeError("EVBOpenMM analysis did not return all raw FEP windows; cannot preserve alpha/H12 calibration data")
   import openmm,evbopenmm
   current_hashes={name:sha256_file(file) for name,file in d.items()}
   current_hashes["run_config_sha256"]=sha256_file(cp)
   current_hashes["evb_scaffold_sha256"]=sha256_file(scaffold_path)
   if current_hashes!=source_hashes:
    raise RuntimeError("An endpoint, map, parameter, config, or scaffold file changed during sampling; raw record not written")
   payload={
    "schema":"mhetase_p3_raw_fep_window_samples_v1",
    "state_names":["R","P"],
    "temperature_kelvin":float(s["temperature_kelvin"]),
    "energy_unit":"kJ/mol",
    "n_gap_bins":s["n_gap_bins"],
    "min_points_per_bin":s["min_points_per_bin"],
    "sampling_seed":seed,
    "source_hashes_sha256":source_hashes,
    "runtime":{"openmm_version":openmm.__version__,"evbopenmm_module":str(Path(evbopenmm.__file__).resolve())},
    "windows":[
     {"index":int(window.index),"lambda_values":[float(x) for x in window.lambda_values],"samples":[
      {"md_step":int(sample.md_step),"effective_energy_kj_mol":float(sample.effective_energy_kj_mol),
       "reaction_coordinate_kj_mol":float(sample.reaction_coordinate_kj_mol),
       "state_energies_kj_mol":[float(x) for x in sample.state_energies_kj_mol],
       "coupling_distance_nm":None if sample.coupling_distance_nm is None else float(sample.coupling_distance_nm)}
      for sample in window.samples]}
     for window in raw_windows],
    "calibration_note":"Raw diabatic samples are independent of alpha and H12; the post-processing fit script can re-analyze these data for candidate values without rerunning dynamics."
   }
   (out/raw_file).write_text(json.dumps(payload,indent=2,allow_nan=False)+"\n",encoding="utf-8")
  finally:
   if reporter in simulation.reporters: simulation.reporters.remove(reporter)
   if coordinate_reporter in simulation.reporters: simulation.reporters.remove(coordinate_reporter)
   reporter.close()
   del coordinate_reporter
   del simulation,integrator
  trajectory_manifest={
   "schema":"mhetase_p3_mechanism_trajectory_manifest_v1",
   "status":"COORDINATES_CAPTURED_FOR_LATER_PATH_REVIEW",
   "trajectory_file":str(trajectory_path),
   "topology_pdb":str(topology_path),
   "geometry_csv":str(geometry_path),
   "trajectory_atom_count":84699,
   "atom_order":"R-state PDB topology order; use the recorded PDB and full R-to-P atom map",
   "interval_steps":sample_steps,
   "first_frame_step":sample_steps,
   "frame_global_step_rule":"frame_index_zero_based * interval_steps + interval_steps",
   "alignment":"DCD frames and reaction_geometry_samples.csv rows share the same cumulative simulation_step cadence; windows include equilibration and production",
   "periodic_imaging":"DCDReporter enforcePeriodicBox=True; box vectors are retained",
   "source_hashes_sha256":source_hashes,
   "limitations":[
    "Coordinates alone do not establish His protonation or C1-O2 bond order/charge response.",
    "Path review requires method-matched reference evidence and must not pass from geometry-distance logs alone."
   ]
  }
  (out/"mechanism_trajectory_manifest.json").write_text(json.dumps(trajectory_manifest,indent=2)+"\n",encoding="utf-8")
 return 0
if __name__=="__main__": raise SystemExit(main())
