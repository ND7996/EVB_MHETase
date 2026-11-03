"""Post-process raw P3 mapping-FEP records to fit only alpha and H12 to two targets.

This performs no molecular dynamics or force evaluations. It re-analyzes saved
EVBOpenMM per-window diabatic samples over a user-specified alpha/H12 grid.
"""
from __future__ import annotations
import argparse, csv, json, math, os, sys
from pathlib import Path
from statistics import mean, stdev

P=Path(__file__).resolve().parent
S=Path(os.environ.get("EVBOPENMM_SRC",r"D:\EVBOpenMM\src")).resolve()
if not (S/"evbopenmm"/"__init__.py").is_file():
    raise ImportError(f"EVBOpenMM checkout unavailable: {S}")
sys.path.insert(0,str(S))
from evbopenmm.models import FEPSampleRecord,FEPWindowRecord
from evbopenmm.analysis.mapping_fep import analyze_mapping_fep_umbrella_records
from evbopenmm.analysis.profile import analyze_evb_profile_records

SCHEMA="mhetase_p3_raw_fep_window_samples_v1"

def load_replica(path: Path):
    data=json.loads(path.read_text(encoding="utf-8"))
    if data.get("schema")!=SCHEMA or data.get("state_names")!=["R","P"] or data.get("energy_unit")!="kJ/mol":
        raise ValueError(f"Unsupported raw FEP schema/states/units in {path}")
    temperature=float(data["temperature_kelvin"])
    n_bins=int(data["n_gap_bins"]); min_points=int(data["min_points_per_bin"])
    if not math.isfinite(temperature) or temperature<=0 or n_bins<2 or min_points<1:
        raise ValueError(f"Invalid analysis metadata in {path}")
    windows=[]
    for expected_index,raw in enumerate(data.get("windows",[])):
        lambdas=tuple(float(x) for x in raw["lambda_values"])
        if int(raw["index"])!=expected_index or len(lambdas)!=2 or abs(sum(lambdas)-1.0)>1e-8:
            raise ValueError(f"Malformed lambda window {expected_index} in {path}")
        samples=[]
        for sample in raw.get("samples",[]):
            energies=tuple(float(x) for x in sample["state_energies_kj_mol"])
            if len(energies)!=2 or not all(math.isfinite(x) for x in energies):
                raise ValueError(f"Invalid two-state energy sample in {path}, window {expected_index}")
            effective=float(sample["effective_energy_kj_mol"])
            coordinate=float(sample["reaction_coordinate_kj_mol"])
            if not math.isfinite(effective) or not math.isfinite(coordinate):
                raise ValueError(f"Nonfinite FEP sample in {path}, window {expected_index}")
            distance=sample.get("coupling_distance_nm")
            samples.append(FEPSampleRecord(int(sample["md_step"]),effective,coordinate,energies,
                                           None if distance is None else float(distance)))
        if not samples:
            raise ValueError(f"Empty lambda window {expected_index} in {path}")
        windows.append(FEPWindowRecord(expected_index,lambdas,tuple(samples)))
    if len(windows)<3:
        raise ValueError(f"Need at least three windows in {path}")
    seed=data.get("sampling_seed")
    if type(seed) is not int or seed < 0:
        raise ValueError(f"Raw FEP record must contain a nonnegative integer sampling_seed: {path}")
    source_hashes=data.get("source_hashes_sha256")
    runtime=data.get("runtime")
    required_hashes={"r_pdb","p_pdb","r_system","p_system","mapping","qm_region","parameters","run_config_sha256","evb_scaffold_sha256"}
    if not isinstance(source_hashes,dict) or not required_hashes.issubset(source_hashes):
        raise ValueError(f"Raw FEP record lacks required source_hashes_sha256 provenance: {path}")
    if any(not isinstance(name,str) or not isinstance(digest,str) or len(digest)!=64
           or any(c not in "0123456789abcdef" for c in digest.lower())
           for name,digest in source_hashes.items()):
        raise ValueError(f"Malformed SHA-256 provenance in {path}")
    if (not isinstance(runtime,dict) or not isinstance(runtime.get("openmm_version"),str)
            or not isinstance(runtime.get("evbopenmm_module"),str)
            or "evbopenmm" not in runtime["evbopenmm_module"].lower()):
        raise ValueError(f"Raw FEP record lacks valid OpenMM/EVBOpenMM runtime provenance: {path}")
    return {"path":path,"temperature":temperature,"n_bins":n_bins,"min_points":min_points,
            "state_names":("R","P"),"windows":tuple(windows),"seed":seed,
            "source_hashes":source_hashes,"runtime":runtime}

def grid_values(values,name,*,strictly_positive=False):
    if not isinstance(values,list) or len(values)<2:
        raise ValueError(f"search.{name} must be a list with at least two values")
    out=[float(x) for x in values]
    if len(set(out))!=len(out) or not all(math.isfinite(x) for x in out):
        raise ValueError(f"search.{name} values must be unique and finite")
    if strictly_positive and any(x<=0 for x in out):
        raise ValueError(f"search.{name} values must be positive")
    return out

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config",type=Path,default=P/"p3_alpha_h12_calibration.template.json")
    ap.add_argument("--records",type=Path,nargs="+",required=True,help="One raw mapping_fep_raw_energy_records.json per independent replica")
    ap.add_argument("--output-dir",type=Path,default=None)
    args=ap.parse_args()
    config=json.loads(args.config.read_text(encoding="utf-8"))
    if config.get("schema")!="mhetase_p3_alpha_h12_calibration_v1":
        raise ValueError("Bad calibration config schema")
    targets=config["targets"]
    barrier=float(targets["activation_barrier"]["value_kcal_mol"])
    reaction=float(targets["reaction_free_energy"]["value_kcal_mol"])
    if not math.isfinite(barrier) or not math.isfinite(reaction):
        raise ValueError("Both calibration targets must be finite")
    search=config["search"]
    alphas=grid_values(search.get("alpha_values_kcal_mol"),"alpha_values_kcal_mol")
    h12s=grid_values(search.get("h12_values_kcal_mol"),"h12_values_kcal_mol",strictly_positive=True)
    if len(alphas)*len(h12s)>int(search.get("max_grid_points",20000)):
        raise ValueError("Requested alpha/H12 grid exceeds max_grid_points")
    replicas=[load_replica(p.resolve()) for p in args.records]
    if len(replicas)<int(search.get("minimum_replicas",2)):
        raise ValueError("At least two independent raw FEP replicas are required for calibration")
    seeds=[r["seed"] for r in replicas]
    if len(set(seeds))!=len(seeds):
        raise ValueError("Raw FEP replicas must have distinct sampling_seed values")
    provenance={json.dumps(r["source_hashes"],sort_keys=True) for r in replicas}
    if len(provenance)!=1:
        raise ValueError("Raw FEP replicas were generated from different endpoint/map/QM-region/parameter/scaffold/config files")
    runtimes={json.dumps(r["runtime"],sort_keys=True) for r in replicas}
    if len(runtimes)!=1:
        raise ValueError("Raw FEP replicas used different OpenMM/EVBOpenMM runtime provenance")
    metadata={(r["temperature"],r["n_bins"],r["min_points"],r["state_names"]) for r in replicas}
    if len(metadata)!=1:
        raise ValueError("Replicas disagree in temperature, binning, or state order")
    temp,n_bins,min_points,state_names=next(iter(metadata))
    kT=0.00831446261815324*temp
    bases=[]
    for rep in replicas:
        bases.append(analyze_mapping_fep_umbrella_records(
            rep["windows"],state_names=state_names,kT_kj_mol=kT,skip_samples=0,
            n_gap_bins=n_bins,min_points_per_bin=min_points,input_energy_unit="kJ/mol"))
    rows=[]
    for alpha in alphas:
        for h12 in h12s:
            barriers=[]; reactions=[]; shapes=[]
            for rep,base in zip(replicas,bases):
                result=analyze_evb_profile_records(
                    rep["windows"],state_names=state_names,base_analysis=base,
                    diabatic_offsets_kcal_mol=(0.0,alpha),
                    coupling_matrix_kcal_mol=((0.0,h12),(h12,0.0)),
                    reaction_coordinate_states=(0,1),skip_samples=0,n_gap_bins=n_bins,
                    min_points_per_bin=min_points,input_energy_unit="kJ/mol",reference="reactant")
                shapes.append(result["profile_shape"])
                if result["dg_dagger_kcal_mol"] is None or result["dg0_kcal_mol"] is None:
                    barriers=[]; reactions=[]; break
                barriers.append(float(result["dg_dagger_kcal_mol"]))
                reactions.append(float(result["dg0_kcal_mol"]))
            if len(barriers)!=len(replicas):
                rows.append({"alpha_kcal_mol":alpha,"h12_kcal_mol":h12,"valid":False,
                             "profile_shapes":";".join(shapes),"score_kcal2":None})
                continue
            mean_barrier=mean(barriers); mean_reaction=mean(reactions)
            rb=mean_barrier-barrier; rr=mean_reaction-reaction
            rows.append({"alpha_kcal_mol":alpha,"h12_kcal_mol":h12,"valid":True,
                         "barrier_mean_kcal_mol":mean_barrier,
                         "barrier_sem_kcal_mol":stdev(barriers)/math.sqrt(len(barriers)),
                         "barrier_target_kcal_mol":barrier,"barrier_residual_kcal_mol":rb,
                         "reaction_free_energy_mean_kcal_mol":mean_reaction,
                         "reaction_free_energy_sem_kcal_mol":stdev(reactions)/math.sqrt(len(reactions)),
                         "reaction_free_energy_target_kcal_mol":reaction,
                         "reaction_free_energy_residual_kcal_mol":rr,
                         "score_kcal2":rb*rb+rr*rr,"profile_shapes":";".join(shapes)})
    valid=sorted((r for r in rows if r["valid"]),key=lambda r:r["score_kcal2"])
    if not valid:
        raise RuntimeError("No alpha/H12 grid point resolved both the reactant/product basins and a barrier")
    out=Path(args.output_dir).resolve() if args.output_dir else args.records[0].resolve().parent/"alpha_h12_calibration"
    out.mkdir(parents=True,exist_ok=True)
    fields=sorted({key for row in rows for key in row})
    with (out/"alpha_h12_grid.csv").open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=fields); writer.writeheader(); writer.writerows(rows)
    result={"schema":"mhetase_p3_alpha_h12_fit_result_v1","status":"candidate_fit_requires_scientific_review",
      "fit_scope":["state_offset_alpha_kcal_mol","constant_coupling_H12_kcal_mol"],
      "target_pair":targets,"target_pair_method_note":config.get("target_pair_method_note"),
      "fit_objective":"Equal-weight sum of squared residuals in kcal/mol for only the activation barrier and reaction free energy.",
      "replicas":[{"records":str(r["path"]),"seed":r["seed"],"source_hashes_sha256":r["source_hashes"],"runtime":r["runtime"]} for r in replicas],"replica_count":len(replicas),
      "best_grid_candidate":valid[0],"next_candidates":valid[:min(10,len(valid))],
      "grid":{"alpha_values_kcal_mol":alphas,"h12_values_kcal_mol":h12s},
      "interpretation":"This searches alpha/H12 conditional on fixed endpoint Systems, fixed reactive Morse/soft-pair parameters, and the supplied sampled diabatic surfaces. It does not fit reactive bond parameters or validate the proton relay/tetrahedral path.",
      "files":{"grid_csv":str(out/"alpha_h12_grid.csv")}}
    (out/"alpha_h12_fit_result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(json.dumps({"status":result["status"],"best_grid_candidate":result["best_grid_candidate"],"result_json":str(out/"alpha_h12_fit_result.json"),"grid_csv":str(out/"alpha_h12_grid.csv")},indent=2))

if __name__=="__main__":main()
