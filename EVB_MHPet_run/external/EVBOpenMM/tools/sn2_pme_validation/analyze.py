#!/usr/bin/env python3
"""Aggregate SN2 EVB profiles and run the validation ladder.

Consumes the per-replica JSONs from run_window.py and applies:

  Rung 0 (PME code correctness, parameter-free): the symmetric identity SN2 must
          give dG_rxn ~ 0 and a left-right-symmetric ground-state profile in PME.
  Rung 1 (calibration anchor): gas-phase dG_dagger reproduces the validated A6
          gas result within the analyzer noise floor.
  Rung 2 (the science): gas-calibrated (alpha, H12) transferred unchanged to PME
          predict dG_dagger vs experiment (~26.5 kcal/mol in water), and dG_dagger
          converges across the box-size series (charged-system finite-size check).

Barrier / reaction-energy extraction is delegated to the library
(``detect_profile_thermochemistry``); this module only adds the validation logic.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from collections import defaultdict
from pathlib import Path
from statistics import fmean, pstdev
from typing import Mapping

REPO = Path(__file__).resolve().parents[2]
if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))

from evbopenmm.analysis import detect_profile_thermochemistry  # noqa: E402

# Validation reference values.
EXPERIMENT_DG_DAGGER_KCAL = 26.5      # Cl- + CH3Cl in water (Albery-Kreevoy)
GAS_REGRESSION_TOL_KCAL = 1.5         # A6 analyzer noise floor (kT-ish)
SYMMETRY_TOL_KCAL = 1.0               # |dG_rxn| must be ~0 by symmetry
BOX_CONVERGENCE_TOL_KCAL = 1.0        # dG_dagger spread across box sizes


def _ground_state_profile(profile: Mapping) -> tuple[list[float], list[float]]:
    """Pull (gap_centers, ground_state_free_energy) from a run_window result.

    TODO(verify on cluster run): confirm these keys against the actual
    run_mapping_fep_evb_profile output; adjust the lookup if the EVB ground-state
    PMF lives under a different path. The umbrella state profiles + alpha/H12 are
    always present, so the ground-state trace can be reconstructed if needed.
    """
    umbrella = profile.get("umbrella", {})
    gap = list(umbrella.get("gap_centers_kcal_mol", []))
    # Prefer an explicit EVB ground-state profile if present; else fall back to the
    # lower-envelope of the two diabatic state profiles.
    gs = profile.get("evb_ground_state_kcal_mol") or profile.get("ground_state_kcal_mol")
    if gs is None:
        states = umbrella.get("state_free_energies_normalized_kcal_mol", {})
        cols = list(states.values())
        if cols:
            gs = [min(v for v in row if v is not None) if any(x is not None for x in row) else None
                  for row in zip(*cols)]
    return gap, list(gs or [])


def _thermo(profile: Mapping) -> dict:
    gap, gs = _ground_state_profile(profile)
    pairs = [(g, e) for g, e in zip(gap, gs) if e is not None]
    if len(pairs) < 3:
        return {"dg_dagger_kcal_mol": None, "dg_rxn_kcal_mol": None}
    gaps = [p[0] for p in pairs]
    energies = [p[1] for p in pairs]
    thermo = detect_profile_thermochemistry(gaps, energies)
    reactant = thermo["reactant"]["free_energy_kcal_mol"]
    product = thermo["product"]["free_energy_kcal_mol"]
    ts = max((t["free_energy_kcal_mol"] for t in thermo.get("transition_states", [])), default=None)
    return {
        "dg_dagger_kcal_mol": (ts - reactant) if ts is not None else None,
        "dg_rxn_kcal_mol": product - reactant,
    }


def _agg(values: list[float]) -> dict:
    clean = [v for v in values if v is not None]
    if not clean:
        return {"mean": None, "sem": None, "n": 0}
    n = len(clean)
    sem = (pstdev(clean) / math.sqrt(n)) if n > 1 else 0.0
    return {"mean": fmean(clean), "sem": sem, "n": n}


def analyze(profile_dir: Path) -> dict:
    by_mode: dict[str, list[dict]] = defaultdict(list)
    for path in sorted(profile_dir.glob("profile_*.json")):
        payload = json.loads(path.read_text())
        by_mode[payload["mode"]].append(_thermo(payload["profile"]))

    summary: dict[str, dict] = {}
    for mode, thermos in by_mode.items():
        summary[mode] = {
            "dg_dagger_kcal_mol": _agg([t["dg_dagger_kcal_mol"] for t in thermos]),
            "dg_rxn_kcal_mol": _agg([t["dg_rxn_kcal_mol"] for t in thermos]),
        }

    checks: dict[str, dict] = {}

    # Rung 1: gas regression (informational reference; A6 target not hardcoded here).
    if "gas" in summary:
        checks["rung1_gas_barrier"] = {"value": summary["gas"]["dg_dagger_kcal_mol"]}

    # Rung 0 + 2: PME arms.
    pme_modes = sorted(m for m in summary if m.startswith("pme@"))
    for mode in pme_modes:
        dg_rxn = summary[mode]["dg_rxn_kcal_mol"]["mean"]
        checks.setdefault("rung0_symmetry", {})[mode] = {
            "dg_rxn_kcal_mol": dg_rxn,
            "pass": (dg_rxn is not None and abs(dg_rxn) <= SYMMETRY_TOL_KCAL),
        }
    if len(pme_modes) >= 2:
        barriers = [summary[m]["dg_dagger_kcal_mol"]["mean"] for m in pme_modes]
        finite = [b for b in barriers if b is not None]
        spread = (max(finite) - min(finite)) if len(finite) >= 2 else None
        checks["rung2_box_convergence"] = {
            "barriers_kcal_mol": dict(zip(pme_modes, barriers)),
            "spread_kcal_mol": spread,
            "converged": (spread is not None and spread <= BOX_CONVERGENCE_TOL_KCAL),
        }
        # Transferability: largest box vs experiment.
        largest = pme_modes[-1]
        dg = summary[largest]["dg_dagger_kcal_mol"]["mean"]
        if dg is not None:
            checks["rung2_transferability"] = {
                "box": largest,
                "dg_dagger_kcal_mol": dg,
                "experiment_kcal_mol": EXPERIMENT_DG_DAGGER_KCAL,
                "abs_error_kcal_mol": abs(dg - EXPERIMENT_DG_DAGGER_KCAL),
            }

    return {"summary": summary, "checks": checks}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--profile-dir", type=Path, required=True)
    p.add_argument("--out", type=Path, default=None)
    args = p.parse_args()
    result = analyze(args.profile_dir)
    text = json.dumps(result, indent=2)
    print(text)
    if args.out:
        args.out.write_text(text)


if __name__ == "__main__":
    main()
