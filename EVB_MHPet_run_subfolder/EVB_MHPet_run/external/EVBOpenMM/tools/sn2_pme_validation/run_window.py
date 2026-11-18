#!/usr/bin/env python3
"""Run one SN2 EVB mapping-FEP replica for one mode (gas | pme@<padding>).

Cluster-side entry point (one MN5-ACC array task = one (mode, replica)). Builds
the system via build.py, runs the two-state mapping-FEP EVB profile, and writes a
JSON with the profile (dG_dagger, dG_rxn, gap bins) for analyze.py to aggregate.

Relative paths only; anchor outputs to --output-dir.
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

from build import build_for_mode  # noqa: E402
from config import DEFAULT, SN2ValidationConfig, load_qm_overrides  # noqa: E402


def _resolve_config(qm_json: Path | None) -> SN2ValidationConfig:
    config = DEFAULT
    if qm_json is not None:
        config = load_qm_overrides(config, qm_json)
    return config


def run(mode: str, replica: int, output_dir: Path, qm_json: Path | None) -> Path:
    config = _resolve_config(qm_json)
    evb = build_for_mode(config, mode)
    s = config.sampling
    h = config.hamiltonian

    platform = openmm.Platform.getPlatformByName("CUDA")
    seed = 1000 * (replica + 1) + hash(mode) % 997

    result = evb.run_mapping_fep_evb_profile(
        lambda_start=s.lambda_start,
        lambda_end=s.lambda_end,
        lambda_step=s.lambda_step,
        equilibration_steps=s.equilibration_steps,
        production_steps=s.production_steps,
        sample_interval=s.sample_interval,
        reaction_coordinate_coefficients=list(s.reaction_coordinate_coefficients),
        alpha_kcal_mol=h.alpha_kcal_mol,
        hij_kcal_mol=h.hij_kcal_mol,
        temperature=s.temperature_k,
        timestep=s.timestep_fs,
        friction=s.friction_per_ps,
        random_seed=seed,
        platform=platform,
        output_directory=str(output_dir),
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    payload = {
        "mode": mode,
        "replica": replica,
        "alpha_kcal_mol": h.alpha_kcal_mol,
        "hij_kcal_mol": h.hij_kcal_mol,
        "morse": vars(config.morse),
        "profile": result,
    }
    out = output_dir / f"profile_{mode.replace('@', '_')}_rep{replica}.json"
    out.write_text(json.dumps(payload, default=str, indent=2))
    print(f"[run_window] wrote {out}")
    return out


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mode", required=True, help="'gas' or 'pme@<padding>' (e.g. pme@1.6)")
    p.add_argument("--replica", type=int, default=0)
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--qm-json", type=Path, default=None,
                   help="qmbio morse_fit fitter JSON to override Morse params.")
    args = p.parse_args()
    run(args.mode, args.replica, args.output_dir, args.qm_json)


if __name__ == "__main__":
    main()
