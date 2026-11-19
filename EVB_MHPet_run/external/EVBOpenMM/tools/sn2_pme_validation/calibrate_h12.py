#!/usr/bin/env python3
"""Calibrate the constant H12 so the GAS EVB barrier matches the QM gas barrier.

For the symmetric identity SN2, alpha = 0 and a single constant H12 sets the
adiabatic barrier height. This bisects H12 until the gas-phase EVB ground-state
barrier equals config.GAS_QM_BARRIER_KCAL (7.31 kcal/mol from the MN5 gp scan).

Cluster-side (GPU + OpenFF). Uses shorter sampling than production for speed; the
calibrated H12 then feeds the full gas+PME runs (run_window.py / config).

Monotonicity: larger H12 lowers the adiabatic crossing, so the barrier decreases
monotonically with H12 — a clean bisection target.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import openmm

THIS = Path(__file__).resolve().parent
if str(THIS) not in sys.path:
    sys.path.insert(0, str(THIS))

from analyze import _thermo  # noqa: E402  (shared barrier extraction)
from build import build_gas  # noqa: E402
from config import DEFAULT, GAS_QM_BARRIER_KCAL, load_qm_overrides  # noqa: E402


def _gas_barrier_at_hij(evb, hij_kcal_mol: float, *, eq_steps: int, prod_steps: int) -> float | None:
    s = DEFAULT.sampling
    result = evb.run_mapping_fep_evb_profile(
        lambda_start=s.lambda_start, lambda_end=s.lambda_end, lambda_step=s.lambda_step,
        equilibration_steps=eq_steps, production_steps=prod_steps, sample_interval=s.sample_interval,
        reaction_coordinate_coefficients=list(s.reaction_coordinate_coefficients),
        alpha_kcal_mol=0.0, hij_kcal_mol=hij_kcal_mol,
        temperature=s.temperature_k, timestep=s.timestep_fs, friction=s.friction_per_ps,
        platform=openmm.Platform.getPlatformByName("CUDA"),
    )
    return _thermo(result)["dg_dagger_kcal_mol"]


def calibrate(qm_json: Path | None, *, hij_lo: float, hij_hi: float, tol: float,
              max_iter: int, eq_steps: int, prod_steps: int) -> dict:
    config = load_qm_overrides(DEFAULT, qm_json) if qm_json else DEFAULT
    evb = build_gas(config)  # build once; only the H12 global changes between evals
    target = GAS_QM_BARRIER_KCAL

    history = []
    lo, hi = hij_lo, hij_hi
    best = None
    for it in range(max_iter):
        mid = 0.5 * (lo + hi)
        barrier = _gas_barrier_at_hij(evb, mid, eq_steps=eq_steps, prod_steps=prod_steps)
        history.append({"iter": it, "hij_kcal_mol": mid, "barrier_kcal_mol": barrier})
        print(f"[calibrate] iter {it}: H12={mid:.3f} -> barrier={barrier} (target {target})")
        if barrier is None:
            break
        best = {"hij_kcal_mol": mid, "barrier_kcal_mol": barrier}
        if abs(barrier - target) <= tol:
            break
        # barrier decreases as H12 increases
        if barrier > target:
            lo = mid
        else:
            hi = mid
    return {"target_barrier_kcal_mol": target, "calibrated": best, "history": history}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--qm-json", type=Path, default=THIS / "qm_data" / "morse.json")
    p.add_argument("--hij-lo", type=float, default=0.0)
    p.add_argument("--hij-hi", type=float, default=60.0)
    p.add_argument("--tol", type=float, default=0.3)
    p.add_argument("--max-iter", type=int, default=12)
    p.add_argument("--eq-steps", type=int, default=10_000)
    p.add_argument("--prod-steps", type=int, default=40_000)
    p.add_argument("--out", type=Path, default=THIS / "qm_data" / "h12_calibration.json")
    args = p.parse_args()
    result = calibrate(args.qm_json, hij_lo=args.hij_lo, hij_hi=args.hij_hi, tol=args.tol,
                       max_iter=args.max_iter, eq_steps=args.eq_steps, prod_steps=args.prod_steps)
    args.out.write_text(json.dumps(result, indent=2))
    print(f"[calibrate] wrote {args.out}: {result['calibrated']}")


if __name__ == "__main__":
    main()
