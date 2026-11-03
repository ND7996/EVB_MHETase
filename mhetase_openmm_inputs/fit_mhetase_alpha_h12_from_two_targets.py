"""Fit only alpha/H12 from saved MHETase EVB mapping-FEP samples.

Accepts EVBOpenMM's native `fep_window_records` JSON plus the matching
`mapping_fep_summary.json` sidecar for each replica. Also accepts the older
MHETase tagged-window JSON schema. This is postprocessing only: it creates no
OpenMM Context and performs no molecular sampling or force evaluation.
"""
from __future__ import annotations
import argparse
import csv
import json
import math
import os
import sys
from pathlib import Path
from statistics import mean, stdev

HERE = Path(__file__).resolve().parent
SOURCE = Path(os.environ.get("EVBOPENMM_SRC", r"D:\\EVBOpenMM\\src")).resolve()
if not (SOURCE / "evbopenmm" / "__init__.py").is_file():
    raise ImportError(f"EVBOpenMM checkout unavailable: {SOURCE}")
sys.path.insert(0, str(SOURCE))
from evbopenmm.models import FEPSampleRecord, FEPWindowRecord
from evbopenmm.analysis.mapping_fep import analyze_mapping_fep_umbrella_records
from evbopenmm.analysis.profile import analyze_evb_profile_records

LEGACY_SCHEMA = "mhetase_mapping_fep_window_samples_v1"
NATIVE_RECORD_TYPE = "fep_window_records"


def _finite(value, label):
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"{label} must be finite")
    return result


def load_replica(path: Path, summary_path: Path | None, *, n_bins: int, min_points: int):
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise TypeError(f"Expected a JSON object in {path}")

    if data.get("schema") == LEGACY_SCHEMA:
        states = data.get("state_names")
        energy_unit = data.get("energy_unit")
        temperature = _finite(data.get("temperature_kelvin"), f"{path}: temperature_kelvin")
        file_bins = int(data.get("n_gap_bins", n_bins))
        file_min_points = int(data.get("min_points_per_bin", min_points))
        windows_raw = data.get("windows", [])
        seed = data.get("random_seed")
    elif data.get("record_type") == NATIVE_RECORD_TYPE:
        if summary_path is None:
            raise ValueError(f"Native EVBOpenMM record {path} requires its matching run summary")
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        if not isinstance(summary, dict):
            raise TypeError(f"Expected a JSON object in {summary_path}")
        states = summary.get("state_names")
        energy_unit = data.get("energy_unit")
        temperature = _finite(summary.get("temperature_kelvin"), f"{summary_path}: temperature_kelvin")
        file_bins = n_bins
        file_min_points = min_points
        windows_raw = data.get("windows", [])
        seed = summary.get("random_seed")
        if summary.get("window_count") is not None and int(summary["window_count"]) != len(windows_raw):
            raise ValueError(f"Window count disagrees between {path} and {summary_path}")
        expected_counts = summary.get("sample_counts")
        if expected_counts is not None and [len(w.get("samples", [])) for w in windows_raw] != list(expected_counts):
            raise ValueError(f"Per-window sample counts disagree between {path} and {summary_path}")
        workflow_kind = str(summary.get("workflow_kind", ""))
        if "mapping_fep" not in workflow_kind:
            raise ValueError(f"Summary is not from a mapping-FEP run: {summary_path}")
    else:
        raise ValueError(f"Unsupported raw mapping-FEP format in {path}")

    if states != ["R", "P"] and tuple(states or ()) != ("R", "P"):
        raise ValueError(f"Expected ordered state names ['R','P'] in {path}; got {states!r}")
    if energy_unit != "kJ/mol":
        raise ValueError(f"Expected kJ/mol window energies in {path}; got {energy_unit!r}")
    if not math.isfinite(temperature) or temperature <= 0 or file_bins < 2 or min_points < 1:
        raise ValueError(f"Invalid temperature/binning metadata for {path}")
    if file_bins != n_bins or file_min_points != min_points:
        raise ValueError(f"Records/config disagree on analysis binning for {path}")

    windows = []
    for expected_index, raw in enumerate(windows_raw):
        lambdas = tuple(_finite(x, f"{path}: lambda") for x in raw["lambda_values"])
        if int(raw["index"]) != expected_index or len(lambdas) != 2 or abs(sum(lambdas) - 1.0) > 1e-8:
            raise ValueError(f"Malformed lambda window {expected_index} in {path}")
        samples = []
        for sample in raw.get("samples", []):
            energies = tuple(_finite(x, f"{path}: state energy") for x in sample["state_energies_kj_mol"])
            if len(energies) != 2:
                raise ValueError(f"Expected two diabatic energies in {path}, window {expected_index}")
            effective = _finite(sample["effective_energy_kj_mol"], f"{path}: effective energy")
            coordinate = _finite(sample["reaction_coordinate_kj_mol"], f"{path}: reaction coordinate")
            distance = sample.get("coupling_distance_nm")
            samples.append(FEPSampleRecord(
                int(sample["md_step"]), effective, coordinate, energies,
                None if distance is None else _finite(distance, f"{path}: coupling distance"),
            ))
        if not samples:
            raise ValueError(f"Empty lambda window {expected_index} in {path}")
        windows.append(FEPWindowRecord(expected_index, lambdas, tuple(samples)))
    if len(windows) < 3:
        raise ValueError(f"Need at least three lambda windows in {path}")
    return {"path": path.resolve(), "temperature": temperature, "n_bins": n_bins,
            "min_points": min_points, "state_names": ("R", "P"), "windows": tuple(windows),
            "seed": seed, "summary_path": None if summary_path is None else summary_path.resolve()}


def _grid(values, name, *, positive=False):
    if not isinstance(values, list) or len(values) < 2:
        raise ValueError(f"search.{name} must contain at least two values")
    out = [_finite(value, f"search.{name}") for value in values]
    if len(set(out)) != len(out) or (positive and any(value <= 0 for value in out)):
        raise ValueError(f"search.{name} values must be unique" + (" and positive" if positive else ""))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=HERE / "mhetase_alpha_h12_calibration.template.json")
    parser.add_argument("--records", type=Path, nargs="+", required=True,
                        help="One raw FEP-window JSON per independent replica")
    parser.add_argument("--summaries", type=Path, nargs="*", default=None,
                        help="Matching EVBOpenMM summary JSON files; required for native record_type=fep_window_records")
    parser.add_argument("--output-dir", type=Path, default=None)
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8"))
    if config.get("schema") != "mhetase_alpha_h12_calibration_v1":
        raise ValueError("Unsupported MHETase alpha/H12 calibration config schema")
    summaries = args.summaries or [None] * len(args.records)
    if len(summaries) != len(args.records):
        raise ValueError("Provide exactly one summary per record, or omit summaries only for legacy tagged records")

    targets = config["targets"]
    barrier = _finite(targets["activation_barrier"]["value_kcal_mol"], "activation barrier target")
    reaction = _finite(targets["reaction_free_energy"]["value_kcal_mol"], "reaction free-energy target")
    search = config["search"]
    alphas = _grid(search.get("alpha_values_kcal_mol"), "alpha_values_kcal_mol")
    h12s = _grid(search.get("h12_values_kcal_mol"), "h12_values_kcal_mol", positive=True)
    if len(alphas) * len(h12s) > int(search.get("max_grid_points", 20000)):
        raise ValueError("Requested alpha/H12 grid exceeds max_grid_points")
    n_bins = int(config["analysis"]["n_gap_bins"])
    min_points = int(config["analysis"]["min_points_per_bin"])
    if n_bins < 2 or min_points < 1:
        raise ValueError("Invalid analysis binning configuration")

    replicas = [load_replica(path.resolve(), None if summary is None else summary.resolve(),
                             n_bins=n_bins, min_points=min_points)
                for path, summary in zip(args.records, summaries)]
    if len(replicas) < int(search.get("minimum_replicas", 2)):
        raise ValueError("Too few independent raw FEP replicas")
    seeds = [rep["seed"] for rep in replicas]
    known_seeds = [seed for seed in seeds if seed is not None]
    if len(known_seeds) != len(seeds) or len(set(known_seeds)) != len(known_seeds):
        raise ValueError("Every replica must have a recorded, unique random seed")
    metadata = {(rep["temperature"], rep["n_bins"], rep["min_points"], rep["state_names"]) for rep in replicas}
    if len(metadata) != 1:
        raise ValueError("Replicas disagree in temperature, binning, or state order")
    temperature, _, _, states = next(iter(metadata))
    kT = 0.00831446261815324 * temperature
    bases = [analyze_mapping_fep_umbrella_records(
        rep["windows"], state_names=states, kT_kj_mol=kT, skip_samples=0,
        n_gap_bins=n_bins, min_points_per_bin=min_points, input_energy_unit="kJ/mol")
        for rep in replicas]

    rows = []
    for alpha in alphas:
        for h12 in h12s:
            barriers, reactions, shapes = [], [], []
            for rep, base in zip(replicas, bases):
                result = analyze_evb_profile_records(
                    rep["windows"], state_names=states, base_analysis=base,
                    diabatic_offsets_kcal_mol=(0.0, alpha),
                    coupling_matrix_kcal_mol=((0.0, h12), (h12, 0.0)),
                    reaction_coordinate_states=(0, 1), skip_samples=0,
                    n_gap_bins=n_bins, min_points_per_bin=min_points,
                    input_energy_unit="kJ/mol", reference="reactant")
                shapes.append(result["profile_shape"])
                if result["dg_dagger_kcal_mol"] is None or result["dg0_kcal_mol"] is None:
                    barriers, reactions = [], []
                    break
                barriers.append(float(result["dg_dagger_kcal_mol"]))
                reactions.append(float(result["dg0_kcal_mol"]))
            if len(barriers) != len(replicas):
                rows.append({"alpha_kcal_mol": alpha, "h12_kcal_mol": h12,
                             "valid": False, "profile_shapes": ";".join(shapes), "score_kcal2": None})
                continue
            bm, rm = mean(barriers), mean(reactions)
            rb, rr = bm - barrier, rm - reaction
            rows.append({"alpha_kcal_mol": alpha, "h12_kcal_mol": h12, "valid": True,
                         "barrier_mean_kcal_mol": bm,
                         "barrier_sem_kcal_mol": stdev(barriers) / math.sqrt(len(barriers)),
                         "barrier_target_kcal_mol": barrier, "barrier_residual_kcal_mol": rb,
                         "reaction_free_energy_mean_kcal_mol": rm,
                         "reaction_free_energy_sem_kcal_mol": stdev(reactions) / math.sqrt(len(reactions)),
                         "reaction_free_energy_target_kcal_mol": reaction,
                         "reaction_free_energy_residual_kcal_mol": rr,
                         "score_kcal2": rb * rb + rr * rr, "profile_shapes": ";".join(shapes)})
    valid = sorted((row for row in rows if row["valid"]), key=lambda row: row["score_kcal2"])
    if not valid:
        raise RuntimeError("No grid point resolves both endpoint basins and a barrier")
    out = args.output_dir.resolve() if args.output_dir else args.records[0].resolve().parent / "alpha_h12_calibration"
    out.mkdir(parents=True, exist_ok=True)
    fields = sorted({key for row in rows for key in row})
    with (out / "alpha_h12_grid.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    result = {
        "schema": "mhetase_alpha_h12_fit_result_v1",
        "status": "candidate_fit_requires_scientific_review",
        "fit_scope": ["state_offset_alpha_kcal_mol", "constant_coupling_H12_kcal_mol"],
        "target_pair": targets,
        "target_pair_method_note": config.get("target_pair_method_note"),
        "fit_objective": "Equal-weight sum of squared residuals in kcal/mol for the activation barrier and reaction free energy.",
        "replicas": [{"records": str(rep["path"]), "summary": None if rep["summary_path"] is None else str(rep["summary_path"]), "seed": rep["seed"]} for rep in replicas],
        "replica_count": len(replicas),
        "best_grid_candidate": valid[0],
        "next_candidates": valid[:min(10, len(valid))],
        "grid": {"alpha_values_kcal_mol": alphas, "h12_values_kcal_mol": h12s},
        "interpretation": "Conditional on fixed reviewed endpoint Systems and fixed Morse/soft-pair terms. This postprocessor does not validate the His relay or C1-O2 valence path.",
        "files": {"grid_csv": str(out / "alpha_h12_grid.csv")},
    }
    (out / "alpha_h12_fit_result.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"status": result["status"], "best_grid_candidate": result["best_grid_candidate"],
                      "result_json": str(out / "alpha_h12_fit_result.json"), "grid_csv": str(out / "alpha_h12_grid.csv")}, indent=2))

if __name__ == "__main__":
    main()
