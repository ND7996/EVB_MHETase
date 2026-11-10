#!/usr/bin/env python3
"""Staged water EVB workflow: prepare, relax, FEP, fit, profile, production.

This is a generic EVBOpenMM demonstration. All supplied parameters are
illustrative; production stages require reviewed user-supplied settings and
reference targets. No stage runs unless selected explicitly.
"""
from __future__ import annotations
import argparse, csv, hashlib, json, math, shutil, sys, time, uuid
from dataclasses import replace
from pathlib import Path
import openmm
from openmm import app, unit
from evbopenmm.models import FEPWindowRecord, FEPSampleRecord
from water_evb_trial import ROOT, P as PARAMS, build as _build_evb, model_fingerprint, validate_inputs

CONFIGS = ROOT / "configs"
OUT = ROOT / "outputs"

def _write_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")

def _trajectory_files(directory, seed, cfg, schedule, refinement=False):
    """Describe a continuous DCD, including equilibration/bridge frames."""
    prefix=directory/f"replica_{seed}"
    info={"schema":"old_water_trajectory_v1", "trajectory":prefix.with_suffix('.dcd').name,
          "topology":prefix.with_suffix('.pdb').name, "status":"sampling",
          "atom_order":"reactant topology order", "timestep_fs":cfg["timestep_fs"],
          "frame_interval_steps":cfg["sample_interval"], "includes_equilibration":True,
          "includes_bridge_segments":refinement, "lambda_schedule":list(schedule),
          "refine_lambdas":cfg.get("refine_lambdas",[]) if refinement else [],
          "bridge_steps_per_skipped_window":cfg.get("bridge_steps",1000) if refinement else 0,
          "equilibration_steps_per_window":cfg["equilibration_steps"],
          "production_steps_per_window":cfg["production_steps"],
          "note":"DCD contains coordinates, not energies. Frames occur every sample_interval MD steps; equilibration frames are not production energy samples."}
    manifest=prefix.with_suffix('.trajectory.json')
    _write_json(manifest,info)
    return prefix,manifest,info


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
        "model_fingerprint": model_fingerprint(),
        "model_id": PARAMS.get("model_id"),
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
        "input_audit": validate_inputs(),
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
        sim = app.Simulation(state.topology, systems[name], integrator, openmm.Platform.getPlatformByName(cfg.get("platform", "Reference")))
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
    _write_json(out / "relaxation_summary.json", {"states": summaries, "parameters_test_only": True, "model_fingerprint": model_fingerprint()})
    print(f"Relaxed endpoints independently. See {out}")

def _build_relaxed_evb():
    relax_dir = OUT / "relax"
    summary = relax_dir / "relaxation_summary.json"
    if not summary.exists() or _read_json(summary).get("model_fingerprint") != model_fingerprint():
        raise RuntimeError("Relaxed endpoints belong to an older/different model. Run prepare and relax in a fresh output directory.")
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

def _merge_refinement(original, fresh):
    """Append independent samples at the same lambda without losing old windows."""
    if len(original.lambda_values) != len(fresh.lambda_values) or any(
            abs(a-b) > 1e-8 for a,b in zip(original.lambda_values, fresh.lambda_values)):
        raise ValueError("Refinement lambda does not match the stored window.")
    return replace(original, samples=original.samples + fresh.samples)


class SamplingBudgetExpired(RuntimeError):
    pass


def _bounded_step(step, deadline):
    def advance(steps):
        remaining = steps
        while remaining:
            if time.monotonic() >= deadline:
                raise SamplingBudgetExpired("Simulation time budget reached")
            chunk = min(remaining, 100)
            step(chunk)
            remaining -= chunk
    return advance


def refine_fep(cfg):
    """Reuse existing records and sample only selected lambda windows."""
    budget = float(cfg.get("max_runtime_seconds", 10800))
    if not math.isfinite(budget) or budget <= 0:
        raise ValueError("max_runtime_seconds must be positive.")
    deadline = time.monotonic()+budget
    budget_exhausted = False
    paths = _record_paths()
    stored = {int(_read_json(p)["seed"]): (p, _read_json(p), _read_records(p)) for p in paths}
    if set(stored) != set(cfg["replica_seeds"]):
        raise ValueError("Refinement seeds must match the completed FEP run.")
    targets = cfg["refine_lambdas"]
    if not targets or len(set(targets)) != len(targets):
        raise ValueError("refine_lambdas must contain distinct existing lambda values.")
    if cfg["production_steps"] % (2*cfg["sample_interval"]):
        raise ValueError("Refinement production_steps must be divisible by twice sample_interval.")
    bridge = cfg.get("bridge_steps", 1000)
    if type(bridge) is not int or bridge < 0:
        raise ValueError("bridge_steps must be a nonnegative integer.")
    selected_by_seed = {}
    for seed, (_, payload, records) in stored.items():
        old_settings = payload["run_settings"]
        for key in ("temperature_kelvin", "timestep_fs", "friction_per_ps"):
            if abs(float(old_settings[key])-float(cfg[key])) > 1e-8:
                raise ValueError(f"Refinement must retain the original {key}.")
        selected = [i for i,w in enumerate(records) if any(abs(w.lambda_values[0]-x)<1e-8 for x in targets)]
        if len(selected) != len(targets):
            raise ValueError("Every refine_lambdas value must exist in the stored schedule.")
        selected_by_seed[seed] = selected
    out = OUT/"fep"
    stage = out/("refinement_"+uuid.uuid4().hex[:10])
    stage.mkdir()
    for seed, (path, payload, records) in stored.items():
        evb = _build_relaxed_evb()
        round_number = len(payload.get("refinements", []))+1
        sampling_seed = seed+round_number*1000003
        integrator = openmm.LangevinMiddleIntegrator(cfg["temperature_kelvin"]*unit.kelvin,
            cfg["friction_per_ps"]/unit.picosecond, cfg["timestep_fs"]*unit.femtosecond)
        integrator.setRandomNumberSeed(sampling_seed)
        simulation = app.Simulation(evb.states["reactant"].topology, evb.evb_scaffold,
            integrator, openmm.Platform.getPlatformByName(cfg.get("platform", "Reference")))
        simulation.context.setPositions(evb.evb_initial_positions)
        simulation.context.setVelocitiesToTemperature(cfg["temperature_kelvin"]*unit.kelvin, sampling_seed)
        prefix,manifest,trajectory = _trajectory_files(stage,seed,cfg,[w.lambda_values[0] for w in records[:max(selected_by_seed[seed])+1]],True)
        with prefix.with_suffix('.pdb').open('w') as handle:
            app.PDBFile.writeFile(simulation.topology,simulation.context.getState(getPositions=True).getPositions(),handle)
        dcd_reporter=app.DCDReporter(str(prefix.with_suffix('.dcd')),cfg['sample_interval'])
        simulation.reporters.append(dcd_reporter)
        simulation.step = _bounded_step(simulation.step, deadline)
        selected = selected_by_seed[seed]
        completed = []
        merged = list(records)
        try:
            for idx, window in enumerate(records[:max(selected)+1]):
                lam = window.lambda_values[0]
                if idx not in selected:
                    evb.set_state_lambdas(simulation, lam)
                    simulation.step(bridge)
                    continue
                print(f"Replica {seed}: refining lambda={lam:g}, {cfg['production_steps']} production steps", flush=True)
                evb.set_state_lambdas(simulation, lam)
                simulation.step(cfg["equilibration_steps"])
                # The public sampler requires two windows. Use two consecutive blocks
                # at the same lambda, totaling the requested production length.
                blocks = evb.collect_mapping_fep_samples(simulation=simulation, lambda_schedule=(lam,lam),
                    equilibration_steps=0, production_steps=cfg["production_steps"]//2,
                    sample_interval=cfg["sample_interval"], temperature=cfg["temperature_kelvin"],
                    timestep=cfg["timestep_fs"], friction=cfg["friction_per_ps"], coupling_distance_atom_pair=(0,2))
                fresh = replace(blocks[0], samples=blocks[0].samples+blocks[1].samples)
                merged[idx] = _merge_refinement(window, fresh)
                completed.append(lam)
        except SamplingBudgetExpired:
            budget_exhausted = True
            print("Time budget reached; saving completed windows and retaining the remaining original data.", flush=True)
        finally:
            simulation.reporters.remove(dcd_reporter)
            dcd_reporter._out.close()
            trajectory.update(status="budget_stopped" if budget_exhausted else "completed", completed_md_steps=int(simulation.currentStep),
                              expected_frames=int(simulation.currentStep)//cfg['sample_interval'],completed_lambdas=completed)
            _write_json(manifest,trajectory)
        destination = stage/path.name
        _write_records(destination, merged, seed, payload["run_settings"])
        updated = {**payload, **_read_json(destination)}
        updated["refinements"] = payload.get("refinements", [])+[
            {"sampling_seed": sampling_seed, "settings": cfg, "completed_lambdas": completed, "budget_exhausted": budget_exhausted,
             "parent_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
             "note": "Independent segments appended at selected lambdas; md_step restarts per segment. Original run_settings describe the base run."}]
        _write_json(destination, updated)
        del simulation, integrator, evb
    # Publish only after every selected replica completed. Keep original files.
    backup = stage/"original_records"
    backup.mkdir()
    summary_path = out/"fep_run_summary.json"
    old_summary = _read_json(summary_path) if summary_path.exists() else {}
    if summary_path.exists():
        shutil.copy2(summary_path, backup/summary_path.name)
    for path in paths:
        shutil.copy2(path, backup/path.name)
    _write_json(summary_path, {"status": "running", "replica_seeds": cfg["replica_seeds"]})
    for path in paths:
        shutil.copy2(stage/path.name, path)
    old_summary.update(status="raw_records_collected", replica_seeds=cfg["replica_seeds"], refinement_backup=str(backup), budget_exhausted=budget_exhausted)
    _write_json(summary_path, old_summary)
    print(f"Refinement saved. Original records preserved in {backup}. Run diagnose before fitting.")
    if cfg.get("plot_preview", True):
        preview(cfg)


def fep(config_path, args):
    cfg = _read_json(config_path)
    _require_reviewed(cfg, args, "Mapping FEP")
    relax_dir = OUT / "relax"
    if not all((relax_dir / f"{s}_relaxed.pdb").is_file() for s in ("reactant", "product")):
        raise FileNotFoundError("Run and review endpoint relaxation before production FEP.")
    for key in ("equilibration_steps", "production_steps", "sample_interval", "temperature_kelvin", "timestep_fs", "friction_per_ps", "replica_seeds"):
        if key not in cfg or cfg[key] is None:
            raise ValueError(f"FEP config needs {key}.")
    schedule = cfg.get("lambda_schedule")
    if schedule is None:
        nwin = cfg.get("lambda_windows")
        if type(nwin) is not int or nwin < 3:
            raise ValueError("lambda_windows must be an integer >= 3.")
        schedule = [1.0 - i/(nwin-1) for i in range(nwin)]
    if (len(schedule) < 3 or schedule[0] != 1.0 or schedule[-1] != 0.0
            or any(not math.isfinite(float(x)) or not 0 <= x <= 1 for x in schedule)
            or any(a <= b for a, b in zip(schedule, schedule[1:]))):
        raise ValueError("lambda_schedule must strictly decrease from 1 to 0, with at least 3 windows.")
    nwin = len(schedule)
    for k in ("equilibration_steps", "production_steps", "sample_interval"):
        if type(cfg[k]) is not int or cfg[k] <= 0: raise ValueError(f"{k} must be a positive integer.")
    if cfg["production_steps"] % cfg["sample_interval"] or cfg["equilibration_steps"] % cfg["sample_interval"]:
        raise ValueError("Equilibration and production steps must be multiples of sample_interval.")
    seeds = cfg["replica_seeds"]
    if not seeds or len(set(seeds)) != len(seeds) or any(type(x) is not int for x in seeds):
        raise ValueError("replica_seeds must contain unique integers.")
    if cfg.get("refine_lambdas"):
        return refine_fep(cfg)
    evb = _build_relaxed_evb()
    schedule = tuple(schedule)
    out = OUT / "fep"
    out.mkdir(parents=True, exist_ok=True)
    _write_json(out / "fep_run_summary.json", {"status": "running", "replica_seeds": seeds})
    for seed in seeds:
        print(f"Sampling replica {seed}: {nwin} windows...", flush=True)
        prefix,manifest,trajectory = _trajectory_files(out,seed,cfg,schedule)
        records = evb.collect_mapping_fep_samples(lambda_schedule=schedule,
            equilibration_steps=cfg["equilibration_steps"], production_steps=cfg["production_steps"],
            sample_interval=cfg["sample_interval"], temperature=cfg["temperature_kelvin"],
            timestep=cfg["timestep_fs"], friction=cfg["friction_per_ps"], random_seed=seed, coupling_distance_atom_pair=(0,2),
            platform=openmm.Platform.getPlatformByName(cfg.get("platform", "Reference")),
            coordinate_report_interval_ps=cfg["sample_interval"]*cfg["timestep_fs"]/1000,
            coordinate_report_file=prefix.with_suffix('.dcd'),
            coordinate_topology_file=prefix.with_suffix('.pdb'))
        trajectory.update(status="completed", expected_frames=nwin*(cfg["equilibration_steps"]+cfg["production_steps"])//cfg["sample_interval"])
        _write_json(manifest,trajectory)
        _write_records(out / f"replica_{seed}_raw.json", records, seed, cfg)
    _write_json(out / "fep_run_summary.json", {
        "replica_seeds": seeds, "lambda_windows": nwin, "raw_records": "replica_<seed>_raw.json",
        "parameters_test_only": True, "status": "raw_records_collected",
        "warning": "Do not use toy parameters or short pilot records for scientific conclusions.",
    })
    print(f"FEP raw records written under {out}")

def preview(cfg):
    """Plot available raw sampling with fixed toy parameters, without a fit."""
    evb = _build_evb()
    out = OUT/"preview"
    coupling = float(PARAMS["adiabatic_coupling_test_only"]["H12_kj_mol"])/4.184
    from evbopenmm.analysis import write_evb_profile_outputs
    from plot_water_profile import plot
    for idx, path in enumerate(_record_paths(), 1):
        analysis = evb.analyze_evb_profile(_read_records(path),
            diabatic_offsets_kcal_mol=(0.0,0.0),
            coupling_matrix_kcal_mol=((0.0,coupling),(coupling,0.0)),
            temperature=float(cfg.get("temperature_kelvin",300.0)),
            n_gap_bins=int(cfg.get("n_gap_bins",40)),
            min_points_per_bin=int(cfg.get("min_points_per_bin",20)), input_energy_unit="kJ/mol")
        write_evb_profile_outputs(analysis, output_directory=out/f"replica_{idx}")
    _write_json(out/"preview.json", {"diagnostic_only": True, "fitted": False,
        "fixed_coupling_kcal_mol": coupling, "fixed_product_offset_kcal_mol": 0.0,
        "note": "Unfitted diagnostic preview of available bins. Missing bins remain gaps. No convergence or calibrated barrier is claimed."})
    try:
        plot(out, out/"unfitted_profile.svg", title="UNFITTED diagnostic preview — incomplete sampling allowed")
    except ValueError as exc:
        if "No finite profile data" not in str(exc):
            raise
        (out/"unfitted_profile.svg").write_text(
            '<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="200">'
            '<rect width="100%" height="100%" fill="white"/>'
            '<text x="25" y="70" font-family="sans-serif" font-size="20">UNFITTED diagnostic: no resolved profile bins.</text>'
            '<text x="25" y="110" font-family="sans-serif" font-size="16">Available samples do not meet the bin threshold. No curve can be estimated.</text></svg>')
        print(f"Saved diagnostic image without a curve: {out/'unfitted_profile.svg'}")


def _fit_values(path, exploratory=False):
    fit = _read_json(path)
    if exploratory:
        if fit.get("status") != "exploratory_unvalidated":
            raise RuntimeError("Use an exploratory fit file with --exploratory.")
        coupling = fit.get("best_couplings_kcal_mol", {}).get("product:reactant")
        offset = fit.get("best_offsets_kcal_mol", {}).get("product")
        if not _finite(coupling) or not _finite(offset):
            raise RuntimeError("Optimizer returned no finite parameters to plot.")
    else:
        if fit.get("exploratory"):
            raise RuntimeError("Exploratory results require --exploratory and cannot be used as validated production inputs.")
        if fit.get("status") != "reviewed_candidate":
            raise RuntimeError("Fit candidate must be reviewed and set status=reviewed_candidate before downstream analysis.")
        errors = _fit_errors(fit, fit.get("target_tolerance_kcal_mol", 1.0))
        if errors:
            raise RuntimeError("Fit is not usable: " + "; ".join(errors) + ". Rerun diagnose and fit; changing status alone cannot repair it.")
        _validate_targets(fit.get("targets", {}))
    if PARAMS.get("exchange_permutation_zero_based"):
        offset=fit.get("best_offsets_kcal_mol", {}).get("product")
        if not _finite(offset) or abs(offset)>1e-8:
            raise RuntimeError("This symmetric model requires a zero state offset; rerun fitting with the corrected symmetry constraint.")
    paths = _record_paths(min_replicas=1 if exploratory else 2)
    expected = fit.get("source_sha256", {})
    if not expected or any(expected.get(p.name) != hashlib.sha256(p.read_bytes()).hexdigest() for p in paths):
        raise RuntimeError("FEP records differ from the fitted records or have no provenance; rerun fit.")
    return fit

def _finite(value):
    return isinstance(value, (int, float)) and math.isfinite(value)

def _validate_targets(cfg):
    for key in ("target_dg_dagger_kcal_mol", "target_dg0_kcal_mol"):
        if not _finite(cfg.get(key)):
            raise ValueError(f"Supply a finite {key}. Label synthetic software-test targets explicitly.")
    barrier = cfg["target_dg_dagger_kcal_mol"]
    reaction = cfg["target_dg0_kcal_mol"]
    if barrier < max(0.0, reaction):
        raise ValueError("Incompatible targets: the forward barrier must be >= max(0, reaction free energy). "
                         "For the software demo use the labeled synthetic 20/0 targets; scientific work needs reference values.")

def _fit_errors(result, tolerance=None):
    errors = []
    if not result.get("optimizer", {}).get("success"):
        errors.append("optimizer did not converge")
    for key in ("best_dg_dagger_kcal_mol", "best_dg0_kcal_mol"):
        if not _finite(result.get(key)):
            errors.append(f"{key} is unresolved")
    for idx, thermo in enumerate(result.get("replica_thermochemistry", []), 1):
        if not _finite(thermo.get("dg_dagger_kcal_mol")) or not _finite(thermo.get("dg0_kcal_mol")):
            errors.append(f"replica {idx} has unresolved thermochemistry")
    if result.get("validation_errors"):
        errors.extend(result["validation_errors"])
    if result.get("status") == "fit_failed":
        errors.append("fit previously failed validation")
    if tolerance is not None:
        for key, target_key in (("best_dg_dagger_kcal_mol", "target_dg_dagger_kcal_mol"),
                                ("best_dg0_kcal_mol", "target_dg0_kcal_mol")):
            if _finite(result.get(key)) and abs(result[key] - result["targets"][target_key]) > tolerance:
                errors.append(f"{key} misses target by more than {tolerance} kcal/mol")
    return errors

def _record_paths(min_replicas=1):
    summary_path = OUT/"fep"/"fep_run_summary.json"
    if summary_path.exists():
        summary = _read_json(summary_path)
        if summary.get("status") != "raw_records_collected":
            raise RuntimeError("FEP run is incomplete; finish all configured replicas before analysis.")
        seeds = summary["replica_seeds"]
        paths = [OUT/"fep"/f"replica_{seed}_raw.json" for seed in seeds]
    else:
        paths = sorted((OUT/"fep").glob("replica_*_raw.json"))
    if len(paths) < min_replicas or any(not p.is_file() for p in paths):
        raise FileNotFoundError(f"At least {min_replicas} completed FEP replica(s) are required in the selected output directory.")
    for path in paths:
        if _read_json(path).get("model_fingerprint") != model_fingerprint():
            raise RuntimeError("FEP records belong to an older/different water model. Preserve them as historical results; rerun the revised trial in a fresh output directory.")
    return paths

def diagnose(config_path):
    cfg = _read_json(config_path)
    evb = _build_evb()
    reports = []
    for path in _record_paths():
        records = _read_records(path)
        analysis = evb.analyze_evb_profile(records, temperature=float(cfg["temperature_kelvin"]),
            n_gap_bins=int(cfg["n_gap_bins"]), min_points_per_bin=int(cfg["min_points_per_bin"]),
            input_energy_unit="kJ/mol")
        curve = analysis["profile"]["state_free_energies_kcal_mol"]["evb_ground"]
        valid = [i for i, value in enumerate(curve) if value is not None and math.isfinite(value)]
        holes = [i for i in range(valid[0], valid[-1]+1) if i not in valid] if valid else []
        edges = analysis["fep"]
        # Forward and reverse increments have opposite signs for a reversible edge.
        hysteresis = [abs(float(f)+float(r)) for f, r in zip(
            edges["forward_edge_dg_kcal_mol"], edges["reverse_edge_dg_kcal_mol"])]
        bin_edges = analysis["profile"]["gap_edges_kcal_mol"]
        missing_counts = []
        for idx in holes:
            per_window = []
            for window in records:
                count = sum(bin_edges[idx] <= (sample.state_energies_kj_mol[0]-sample.state_energies_kj_mol[1])/4.184 < bin_edges[idx+1]
                            for sample in window.samples)
                if count:
                    per_window.append({"lambda_reactant": window.lambda_values[0], "raw_count": count})
            missing_counts.append({"bin": idx, "raw_total": sum(w["raw_count"] for w in per_window),
                                   "per_window": per_window})
        reports.append({"record": str(path), "resolved_bins": len(valid), "internal_missing_bins": holes,
            "missing_bin_raw_counts": missing_counts,
            "internal_missing_gap_centers_kcal_mol": [analysis["profile"]["gap_centers_kcal_mol"][i] for i in holes],
            "window_count": len(records), "sample_count": sum(len(w.samples) for w in records),
            "max_edge_hysteresis_kcal_mol": max(hysteresis, default=0.0),
            "ready_for_fit": len(valid) >= 3 and not holes and max(hysteresis, default=0.0) <= cfg.get("max_edge_hysteresis_kcal_mol", 2.0)})
    report = {"replicas": reports, "replica_count": len(reports),
              "sampling_checks_passed": all(r["ready_for_fit"] for r in reports),
              "ready_for_fit": len(reports) >= 2 and all(r["ready_for_fit"] for r in reports),
              "note": "Coverage and forward/reverse checks are necessary diagnostics, not proof of convergence."}
    _write_json(OUT/"diagnostics"/"sampling.json", report)
    print(json.dumps(report, indent=2))
    return report

def fit(config_path, args):
    cfg = _read_json(config_path)
    _require_reviewed(cfg, args, "EVB fit")
    exploratory = getattr(args, "exploratory", False)
    target_errors = []
    try:
        _validate_targets(cfg)
    except ValueError as exc:
        if not exploratory or not all(_finite(cfg.get(key)) for key in ("target_dg_dagger_kcal_mol", "target_dg0_kcal_mol")):
            raise
        target_errors.append(str(exc))
    report = diagnose(config_path)
    if exploratory:
        print("EXPLORATORY: attempting optimization despite sampling/validation failures. Results will be unvalidated.", flush=True)
    if not report["ready_for_fit"] and not exploratory:
        raise RuntimeError("Sampling is not ready for fitting; see diagnostics/sampling.json. "
                           "Improve lambda coverage and equilibration rather than interpolating missing bins.")
    raw_paths = _record_paths(min_replicas=1 if exploratory else 2)
    replicas = [_read_records(p) for p in raw_paths]
    symmetric = bool(PARAMS.get("exchange_permutation_zero_based"))
    if symmetric and abs(float(cfg["target_dg0_kcal_mol"])) > 1e-8:
        raise ValueError("The symmetric model requires a zero reaction-energy target; do not break symmetry with a state offset.")
    evb = _build_evb()
    result = evb.fit_evb_parameters_replicas(replicas,
        diabatic_offset_pattern=[] if symmetric else ["product"],
        initial_couplings_kcal_mol={("reactant", "product"): float(cfg.get("initial_coupling_kcal_mol", 5.0))},
        initial_offsets_kcal_mol={} if symmetric else {"product": float(cfg.get("initial_offset_kcal_mol", 0.0))},
        coupling_bounds_kcal_mol=tuple(cfg.get("coupling_bounds_kcal_mol", [0.0, 40.0])),
        offset_bounds_kcal_mol=tuple(cfg.get("offset_bounds_kcal_mol", [-150.0, 150.0])),
        coupling_pattern=[("reactant","product")],
        target_dg_dagger_kcal_mol=float(cfg["target_dg_dagger_kcal_mol"]),
        target_dg0_kcal_mol=float(cfg["target_dg0_kcal_mol"]),
        temperature=float(cfg["temperature_kelvin"]), n_gap_bins=int(cfg["n_gap_bins"]),
        min_points_per_bin=int(cfg["min_points_per_bin"]), minimum_replicas_per_bin=len(replicas),
        input_energy_unit="kJ/mol")
    payload = {
        "schema": "water_evb_fit_candidate_v1", "status": "candidate_unreviewed",
        "targets": {k:cfg[k] for k in ("target_dg_dagger_kcal_mol","target_dg0_kcal_mol")},
        "temperature_kelvin": float(cfg["temperature_kelvin"]),
        "n_gap_bins": int(cfg["n_gap_bins"]),
        "min_points_per_bin": int(cfg["min_points_per_bin"]),
        "best_couplings_kcal_mol": {f"{a}:{b}":v for (a,b),v in result["best_couplings_kcal_mol"].items()},
        "best_offsets_kcal_mol": {"product": 0.0, **result["best_offsets_kcal_mol"]},
        "symmetric_offset_fixed": symmetric,
        "best_dg_dagger_kcal_mol": result["best_dg_dagger_kcal_mol"],
        "best_dg0_kcal_mol": result["best_dg0_kcal_mol"],
        "objective_kcal2_mol2": result["objective_kcal2_mol2"],
        "optimizer": result["optimizer"], "warnings": list(result["warnings"]),
        "source_records": [str(p) for p in raw_paths],
        "note": "Candidate fit only. Review target provenance, sampling convergence, and sensitivity before approving.",
    }
    payload["replica_thermochemistry"] = [
        {key: analysis["thermochemistry"].get(key) for key in ("dg_dagger_kcal_mol", "dg0_kcal_mol")}
        for analysis in result["best_replica_result"]["replicas"]]
    for key, values in (("coupling_bounds_kcal_mol", result["best_couplings_kcal_mol"].values()),
                        ("offset_bounds_kcal_mol", result["best_offsets_kcal_mol"].values())):
        default = [0.0, 40.0] if key.startswith("coupling") else [-150.0, 150.0]
        lo, hi = cfg.get(key, default)
        if any(min(abs(v-lo), abs(v-hi)) < 1e-3 for v in values):
            payload.setdefault("validation_errors", []).append(f"Fitted parameter reached {key}; review model and fit bounds")
    payload["target_provenance"] = cfg.get("target_provenance", "unspecified")
    payload["reference"] = cfg.get("reference")
    payload["replica_count"] = len(replicas)
    payload["sampling_checks_passed"] = report.get("sampling_checks_passed", report["ready_for_fit"])
    payload["target_tolerance_kcal_mol"] = float(cfg.get("target_tolerance_kcal_mol", 1.0))
    payload["source_sha256"] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in raw_paths}
    errors = _fit_errors(payload, payload["target_tolerance_kcal_mol"])
    errors.extend(target_errors)
    if not report.get("sampling_checks_passed", report["ready_for_fit"]):
        errors.append("Sampling diagnostics failed; profile coverage or overlap is insufficient.")
    if len(replicas) < 2:
        errors.append("Only one replica: independent repeatability has not been validated.")
    payload["validation_errors"] = errors
    if exploratory:
        payload.update(status="exploratory_unvalidated", exploratory=True,
            sampling_ready_for_fit=report["ready_for_fit"],
            note="Exploratory optimizer output only; may not match targets or define a barrier. Not a validated parameter set.")
        destination = OUT/"fit"/"fit_exploratory.json"
        _write_json(destination, payload)
        print(f"Exploratory fit attempt saved to {destination}; {len(errors)} validation issues remain.")
        return
    if errors:
        payload["status"] = "fit_failed"
    _write_json(OUT/"fit"/"fit_candidate.json", payload)
    if errors:
        raise RuntimeError("Fit failed validation: " + "; ".join(errors) + ". Diagnostics saved in fit/fit_candidate.json.")
    print(f"Unreviewed fit candidate written to {OUT/'fit'/'fit_candidate.json'}")

def profile(fit_path, args):
    exploratory = getattr(args, "exploratory", False)
    fitdata = _fit_values(fit_path, exploratory=exploratory)
    hij = fitdata["best_couplings_kcal_mol"]["product:reactant"]
    alpha = fitdata["best_offsets_kcal_mol"]["product"]
    raw_paths = _record_paths(min_replicas=1 if exploratory else 2)
    evb = _build_evb()
    out = OUT/("exploratory_profile" if exploratory else "profile")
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
    if exploratory:
        _write_json(out/"exploratory.json", {"validated": False, "fit_file": str(fit_path),
            "warnings": fitdata.get("warnings", []), "validation_errors": fitdata.get("validation_errors", [])})
        from plot_water_profile import plot
        plot(out, out/"exploratory_profile.svg", title="EXPLORATORY EVB profile — unvalidated fit / incomplete sampling", allow_empty=True)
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
    global OUT
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mode",required=True,choices=("prepare","relax","fep","fit","profile","production","diagnose","preview"))
    p.add_argument("--output-dir",type=Path, default=OUT, help="Keep each run in a separate output directory.")
    p.add_argument("--config",type=Path)
    p.add_argument("--fit",type=Path)
    p.add_argument("--exploratory",action="store_true",help="Attempt fit or plot it despite failed validation; save separately as unvalidated.")
    p.add_argument("--run",action="store_true",help="Explicitly allow calculation stages after input review.")
    a=p.parse_args()
    OUT=a.output_dir.resolve()
    if a.exploratory and a.mode not in ("fit", "profile"):
        p.error("--exploratory is available only for fit and profile")
    a.fit=a.fit or OUT/"fit"/("fit_exploratory.json" if a.exploratory else "fit_candidate.json")
    if a.mode=="prepare": prepare()
    elif a.mode=="relax": relax(a.config or CONFIGS/"relax.template.json",a)
    elif a.mode=="fep": fep(a.config or CONFIGS/"fep.template.json",a)
    elif a.mode=="preview": preview(_read_json(a.config) if a.config else {})
    elif a.mode=="diagnose":
        if not diagnose(a.config or CONFIGS/"fit_targets.template.json")["sampling_checks_passed"]:
            return 1
    elif a.mode=="fit": fit(a.config or CONFIGS/"fit_targets.template.json",a)
    elif a.mode=="profile": profile(a.fit,a)
    else: production(a.fit,a.config or CONFIGS/"production.template.json",a)
    return 0
if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, RuntimeError, FileNotFoundError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        sys.exit(1)
