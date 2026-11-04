#!/usr/bin/env python3
"""Staged water EVB workflow: prepare, relax, FEP, fit, profile, production.

This is a generic EVBOpenMM demonstration. All supplied parameters are
illustrative; production stages require reviewed user-supplied settings and
reference targets. No stage runs unless selected explicitly.
"""
from __future__ import annotations
import argparse, csv, json, math, sys
from pathlib import Path
import openmm
from openmm import app, unit
from evbopenmm.models import FEPWindowRecord, FEPSampleRecord
from water_evb_trial import ROOT, P as PARAMS, build as _build_evb

CONFIGS = ROOT / "configs"
OUT = ROOT / "outputs"

def _write_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")

def _read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))

def _read_records(path):
    raw = _read_json(path)
    return tuple(FEPWindowRecord(
        index=int(w["index"]),
        lambda_values=tuple(float(x) for x in w["lambda_values"]),
        samples=tuple(FEPSampleRecord(
            md_step=int(s["md_step"]),
            effective_energy_kj_mol=float(s["effective_energy_kj_mol"]),
            reaction_coordinate_kj_mol=float(s["reaction_coordinate_kj_mol"]),
            state_energies_kj_mol=tuple(float(x) for x in s["state_energies_kj_mol"]),
            coupling_distance_nm=s.get("coupling_distance_nm"),
        ) for s in w["samples"]),
    ) for w in raw["windows"])

def _write_records(path, records, seed, config):
    payload = {
        "schema": "water_evb_mapping_fep_records_v1",
        "seed": int(seed),
        "state_names": ["reactant", "product"],
        "run_settings": config,
        "parameters_test_only": True,
        "windows": [{
            "index": int(w.index),
            "lambda_values": list(w.lambda_values),
            "samples": [{
                "md_step": int(s.md_step),
                "effective_energy_kj_mol": float(s.effective_energy_kj_mol),
                "reaction_coordinate_kj_mol": float(s.reaction_coordinate_kj_mol),
                "state_energies_kj_mol": list(s.state_energies_kj_mol),
                "coupling_distance_nm": s.coupling_distance_nm,
            } for s in w.samples],
        } for w in records],
    }
    _write_json(path, payload)

def _require_reviewed(config, args, label):
    if config.get("status") != "reviewed_ready":
        raise RuntimeError(f"{label} config must be reviewed and set status=reviewed_ready.")
    if not args.run:
        raise RuntimeError(f"{label} performs calculations; pass --run only after reviewing inputs.")

def prepare():
    evb = _build_evb()
    audit = evb.validate_diabat_topology(raise_on_error=True)
    pairs = evb.get_forming_breaking_bond_pairs()
    if len(pairs) != 2:
        raise RuntimeError(f"Expected two reactive pairs; found {len(pairs)}.")
    out = OUT / "prepare"
    out.mkdir(parents=True, exist_ok=True)
    for name, system in evb.build_state_systems().items():
        (out / f"{name}_system.xml").write_text(openmm.XmlSerializer.serialize(system), encoding="utf-8")
    _write_json(out / "prepare_summary.json", {
        "states": list(evb.state_names),
        "atom_counts": {n: evb.states[n].n_atoms for n in evb.state_names},
        "reactive_pairs": [repr(p) for p in pairs],
        "audited_states": list(audit),
        "test_parameters_only": True,
        "note": "Static construction/audit only; no OpenMM Context or dynamics.",
    })
    print(f"Prepared and audited. See {out}")

def relax(config_path, args):
    cfg = _read_json(config_path)
    _require_reviewed(cfg, args, "Endpoint relaxation")
    iterations = cfg.get("minimizer_max_iterations")
    if type(iterations) is not int or iterations <= 0:
        raise ValueError("minimizer_max_iterations must be a positive integer.")
    evb = _build_evb()
    systems = evb.build_state_systems()
    out = OUT / "relax"
    out.mkdir(parents=True, exist_ok=True)
    summaries = {}
    for name in evb.state_names:
        state = evb.states[name]
        integrator = openmm.VerletIntegrator(0.001 * unit.picoseconds)
        sim = app.Simulation(state.topology, systems[name], integrator)
        sim.context.setPositions(state.positions)
        e0 = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
        sim.minimizeEnergy(maxIterations=iterations)
        result = sim.context.getState(getEnergy=True, getPositions=True)
        e1 = result.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
        pdb_path = out / f"{name}_relaxed.pdb"
        with pdb_path.open("w", encoding="utf-8") as handle:
            app.PDBFile.writeFile(state.topology, result.getPositions(), handle, keepIds=True)
        (out / f"{name}_system.xml").write_text(openmm.XmlSerializer.serialize(systems[name]), encoding="utf-8")
        summaries[name] = {"energy_before_kj_mol": e0, "energy_after_kj_mol": e1,
                           "minimizer_max_iterations": iterations, "pdb": str(pdb_path)}
        del sim, integrator
    _write_json(out / "relaxation_summary.json", {"states": summaries, "parameters_test_only": True})
    print(f"Relaxed endpoints independently. See {out}")

def _build_relaxed_evb():
    relax_dir = OUT / "relax"
    pdbs = {n: relax_dir / f"{n}_relaxed.pdb" for n in ("reactant", "product")}
    xmls = {n: relax_dir / f"{n}_system.xml" for n in ("reactant", "product")}
    if not all(p.is_file() for p in (*pdbs.values(), *xmls.values())):
        raise FileNotFoundError("Both relaxed endpoint PDBs and OpenMM Systems are required; run the relax stage first.")
    systems = {n: openmm.XmlSerializer.deserialize(xmls[n].read_text(encoding="utf-8"))
               for n in ("reactant", "product")}
    from evbopenmm import EVBSystem
    from evbopenmm.models import MorseBondParameter
    from water_evb_trial import _atom_mapping
    morse = MorseBondParameter(**PARAMS["morse_test_only"])
    soft = {k: tuple(v) for k, v in PARAMS["softpair_test_only"].items()}
    evb = EVBSystem(reactant=pdbs["reactant"], product=pdbs["product"],
        atom_mapping=_atom_mapping(), prebuilt_state_systems=systems,
        auto_build_forces=False, reactive_morse_parameters=morse,
        softpair_parameters_by_atom_type=soft)
    evb.build_reactive_forces(reactive_morse_parameters=morse,
        soft_pair_parameters_by_atom_type=soft, state_dependent_exclusion_patches=True,
        mm_cutoff_distance=2.0, qm_cutoff_distance=9.9)
    return evb

def fep(config_path, args):
    cfg = _read_json(config_path)
    _require_reviewed(cfg, args, "Mapping FEP")
    relax_dir = OUT / "relax"
    if not all((relax_dir / f"{s}_relaxed.pdb").is_file() for s in ("reactant", "product")):
        raise FileNotFoundError("Run and review endpoint relaxation before production FEP.")
    for key in ("lambda_windows", "equilibration_steps", "production_steps", "sample_interval", "temperature_kelvin", "timestep_fs", "friction_per_ps", "replica_seeds"):
        if key not in cfg or cfg[key] is None:
            raise ValueError(f"FEP config needs {key}.")
    nwin = cfg["lambda_windows"]
    if type(nwin) is not int or nwin < 3: raise ValueError("lambda_windows must be an integer >= 3.")
    for k in ("equilibration_steps", "production_steps", "sample_interval"):
        if type(cfg[k]) is not int or cfg[k] <= 0: raise ValueError(f"{k} must be a positive integer.")
    if cfg["production_steps"] % cfg["sample_interval"] or cfg["equilibration_steps"] % cfg["sample_interval"]:
        raise ValueError("Equilibration and production steps must be multiples of sample_interval.")
    seeds = cfg["replica_seeds"]
    if not seeds or len(set(seeds)) != len(seeds) or any(type(x) is not int for x in seeds):
        raise ValueError("replica_seeds must contain unique integers.")
    evb = _build_relaxed_evb()
    schedule = tuple(1.0 - i/(nwin-1) for i in range(nwin))
    out = OUT / "fep"
    out.mkdir(parents=True, exist_ok=True)
    for seed in seeds:
        records = evb.collect_mapping_fep_samples(lambda_schedule=schedule,
            equilibration_steps=cfg["equilibration_steps"], production_steps=cfg["production_steps"],
            sample_interval=cfg["sample_interval"], temperature=cfg["temperature_kelvin"],
            timestep=cfg["timestep_fs"], friction=cfg["friction_per_ps"], random_seed=seed, coupling_distance_atom_pair=(0,2))
        _write_records(out / f"replica_{seed}_raw.json", records, seed, cfg)
    _write_json(out / "fep_run_summary.json", {
        "replica_seeds": seeds, "lambda_windows": nwin, "raw_records": "replica_<seed>_raw.json",
        "parameters_test_only": True, "status": "raw_records_collected",
        "warning": "Do not use toy parameters or short pilot records for scientific conclusions.",
    })
    print(f"FEP raw records written under {out}")

def _fit_values(path):
    fit = _read_json(path)
    if fit.get("status") != "reviewed_candidate":
        raise RuntimeError("Fit candidate must be reviewed and status set to reviewed_candidate before downstream analysis.")
    return fit

def fit(config_path, args):
    cfg = _read_json(config_path)
    _require_reviewed(cfg, args, "EVB fit")
    for key in ("target_dg_dagger_kcal_mol", "target_dg0_kcal_mol"):
        if cfg.get(key) is None or not math.isfinite(float(cfg[key])):
            raise ValueError(f"Supply a finite, literature/QM-supported {key}; no water target is assumed.")
    raw_paths = sorted((OUT/"fep").glob("replica_*_raw.json"))
    if len(raw_paths) < 2: raise FileNotFoundError("Fit requires at least two independent raw FEP replicas.")
    replicas = [_read_records(p) for p in raw_paths]
    evb = _build_evb()
    result = evb.fit_evb_parameters_replicas(replicas,
        coupling_pattern=[("reactant","product")],
        target_dg_dagger_kcal_mol=float(cfg["target_dg_dagger_kcal_mol"]),
        target_dg0_kcal_mol=float(cfg["target_dg0_kcal_mol"]),
        temperature=float(cfg["temperature_kelvin"]), n_gap_bins=int(cfg["n_gap_bins"]),
        min_points_per_bin=int(cfg["min_points_per_bin"]), minimum_replicas_per_bin=2,
        input_energy_unit="kJ/mol")
    payload = {
        "schema": "water_evb_fit_candidate_v1", "status": "candidate_unreviewed",
        "targets": {k:cfg[k] for k in ("target_dg_dagger_kcal_mol","target_dg0_kcal_mol")},
        "temperature_kelvin": float(cfg["temperature_kelvin"]),
        "n_gap_bins": int(cfg["n_gap_bins"]),
        "min_points_per_bin": int(cfg["min_points_per_bin"]),
        "best_couplings_kcal_mol": {f"{a}:{b}":v for (a,b),v in result["best_couplings_kcal_mol"].items()},
        "best_offsets_kcal_mol": result["best_offsets_kcal_mol"],
        "best_dg_dagger_kcal_mol": result["best_dg_dagger_kcal_mol"],
        "best_dg0_kcal_mol": result["best_dg0_kcal_mol"],
        "objective_kcal2_mol2": result["objective_kcal2_mol2"],
        "optimizer": result["optimizer"], "warnings": list(result["warnings"]),
        "source_records": [str(p) for p in raw_paths],
        "note": "Candidate fit only. Review target provenance, sampling convergence, and sensitivity before approving.",
    }
    _write_json(OUT/"fit"/"fit_candidate.json", payload)
    print(f"Unreviewed fit candidate written to {OUT/'fit'/'fit_candidate.json'}")

def profile(fit_path, args):
    fitdata = _fit_values(fit_path)
    hij = fitdata["best_couplings_kcal_mol"]["product:reactant"]
    alpha = fitdata["best_offsets_kcal_mol"]["product"]
    raw_paths = sorted((OUT/"fep").glob("replica_*_raw.json"))
    if len(raw_paths) < 2: raise FileNotFoundError("Profile analysis requires the saved FEP replicas.")
    evb = _build_evb()
    out = OUT/"profile"
    for idx, path in enumerate(raw_paths):
        records = _read_records(path)
        analysis = evb.analyze_evb_profile(records,
            diabatic_offsets_kcal_mol=(0.0,float(alpha)),
            coupling_matrix_kcal_mol=((0.0,float(hij)),(float(hij),0.0)),
            temperature=float(fitdata.get("temperature_kelvin",300.0)),
            n_gap_bins=int(fitdata["n_gap_bins"]),min_points_per_bin=int(fitdata["min_points_per_bin"]),input_energy_unit="kJ/mol")
        from evbopenmm.analysis import write_evb_profile_outputs, write_mapping_fep_outputs
        repdir=out/f"replica_{idx+1}"
        write_mapping_fep_outputs(analysis,output_directory=repdir)
        write_evb_profile_outputs(analysis,output_directory=repdir)
    print(f"Replica FEP/profile analyses written under {out}")

def production(fit_path, config_path, args):
    fitdata = _fit_values(fit_path)
    cfg = _read_json(config_path)
    _require_reviewed(cfg,args,"Adiabatic production")
    if cfg.get("status") != "reviewed_ready":
        raise RuntimeError("Production settings are not reviewed_ready.")
    hij = float(fitdata["best_couplings_kcal_mol"]["product:reactant"])*4.184
    alpha = float(fitdata["best_offsets_kcal_mol"]["product"])*4.184
    evb = _build_relaxed_evb()
    evb.run_adiabatic_md(coupling_amplitude_kj_mol=hij,
        coupling_width_per_kj2_mol2=0.0,diabatic_offset_kj_mol=alpha,
        temperature_kelvin=float(cfg["temperature_kelvin"]),
        friction_per_ps=float(cfg["friction_per_ps"]),timestep_fs=float(cfg["timestep_fs"]),
        equilibration_steps=int(cfg["equilibration_steps"]),production_steps=int(cfg["production_steps"]),
        report_interval_steps=int(cfg["report_interval_steps"]),minimise_first=True,
        random_seed=int(cfg["random_seed"]),output_directory=OUT/"adiabatic_production")
    print(f"Adiabatic follow-up run outputs: {OUT/'adiabatic_production'}")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mode",required=True,choices=("prepare","relax","fep","fit","profile","production"))
    p.add_argument("--config",type=Path)
    p.add_argument("--fit",type=Path,default=OUT/"fit"/"fit_candidate.json")
    p.add_argument("--run",action="store_true",help="Explicitly allow calculation stages after input review.")
    a=p.parse_args()
    if a.mode=="prepare": prepare()
    elif a.mode=="relax": relax(a.config or CONFIGS/"relax.template.json",a)
    elif a.mode=="fep": fep(a.config or CONFIGS/"fep.template.json",a)
    elif a.mode=="fit": fit(a.config or CONFIGS/"fit_targets.template.json",a)
    elif a.mode=="profile": profile(a.fit,a)
    else: production(a.fit,a.config or CONFIGS/"production.template.json",a)
    return 0
if __name__=="__main__": sys.exit(main())
