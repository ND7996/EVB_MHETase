"""NVE energy-drift sweep on the SN2 gas-phase adiabatic surface.

A4 of the direct-adiabatic plan
(``docs/evb_adiabatic_dynamics_plan.md``). Runs ``build_nve_adiabatic_integrator``
on the SN2 gas fixture at a configurable list of timesteps and reports:

- the linear drift of total energy ``KE + E_-`` (kJ/mol/ps);
- the RMS fluctuation of total energy (kJ/mol);
- the throughput of the integrator (steps/s).

Defaults: ``--timesteps-fs 0.5 1.0 2.0`` × ``--production-ps 5.0`` on
``--platform CUDA``. Output is a markdown-friendly table emitted to stdout
and (when ``--output`` is given) appended to a file.

Run via the conda env that has CUDA + openff:

    /home/martin/miniconda3/envs/openmm/bin/python tools/adiabatic/nve_drift_benchmark.py \\
        --timesteps-fs 0.5 1.0 2.0 --production-ps 5.0

The corresponding light-weight regression test is
``tests/test_adiabatic_nve_drift.py``.
"""

from __future__ import annotations

import argparse
import math
import sys
import time
from pathlib import Path
from typing import Sequence

import openmm
from openmm import app, unit

REPO_ROOT = Path(__file__).resolve().parents[2]
SRC = REPO_ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))
TOOLS_SN2 = REPO_ROOT / "tools" / "sn2"
if str(TOOLS_SN2) not in sys.path:
    sys.path.insert(0, str(TOOLS_SN2))

from evbopenmm import EVBSystem  # noqa: E402
from evbopenmm.prep import PreparedBundle  # noqa: E402
from evbopenmm.sampling import build_nve_adiabatic_integrator  # noqa: E402
from build_sn2_system import SN2_MORSE_PARAMETERS  # noqa: E402


DEFAULT_FIXTURE = REPO_ROOT / "tests" / "fixtures" / "sn2" / "gas"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--bundle-dir",
        type=Path,
        default=DEFAULT_FIXTURE,
        help="Path to the prepared SN2 gas bundle (default: tests/fixtures/sn2/gas).",
    )
    p.add_argument(
        "--timesteps-fs",
        nargs="+",
        type=float,
        default=[0.5, 1.0, 2.0],
        help="List of timesteps in fs to sweep (default: 0.5 1.0 2.0).",
    )
    p.add_argument(
        "--production-ps",
        type=float,
        default=5.0,
        help="Production length in ps for each row (default: 5.0).",
    )
    p.add_argument(
        "--sample-stride-fs",
        type=float,
        default=50.0,
        help="Sampling stride for E_total snapshots, in fs (default: 50).",
    )
    p.add_argument(
        "--coupling-amplitude-kj-mol",
        type=float,
        default=20.0,
        help="A in H_12 = A·exp(-μ·ΔV²) (default: 20 kJ/mol ≈ 5 kcal/mol).",
    )
    p.add_argument("--coupling-width-per-kj2-mol2", type=float, default=0.0)
    p.add_argument("--diabatic-offset-kj-mol", type=float, default=0.0)
    p.add_argument("--temperature-kelvin", type=float, default=300.0)
    p.add_argument("--random-seed", type=int, default=1234)
    p.add_argument(
        "--platform",
        type=str,
        default="CUDA",
        help="OpenMM platform (default: CUDA).",
    )
    p.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Optional file to write a markdown report to (replaces existing).",
    )
    return p.parse_args()


def _linear_slope(times: Sequence[float], values: Sequence[float]) -> float:
    n = len(times)
    if n < 2:
        raise ValueError("At least two samples required for a slope estimate.")
    sum_t = sum(times)
    sum_v = sum(values)
    sum_tt = sum(t * t for t in times)
    sum_tv = sum(t * v for t, v in zip(times, values))
    denom = n * sum_tt - sum_t * sum_t
    if denom == 0.0:
        raise ValueError("Degenerate time array (zero variance).")
    return (n * sum_tv - sum_t * sum_v) / denom


def _read_e_minus(integ: openmm.CustomIntegrator) -> float:
    e_u = float(integ.getGlobalVariableByName("E_U"))
    e_s1 = float(integ.getGlobalVariableByName("E_S1"))
    e_s2 = float(integ.getGlobalVariableByName("E_S2"))
    denom = float(integ.getGlobalVariableByName("denom"))
    alpha = float(integ.getGlobalVariableByName("alpha_kj"))
    return 0.5 * ((e_u + e_s1) + (e_u + e_s2) + alpha - denom)


def _measure_drift(
    *,
    evb: EVBSystem,
    timestep_fs: float,
    production_ps: float,
    sample_stride_fs: float,
    coupling_amplitude_kj_mol: float,
    coupling_width_per_kj2_mol2: float,
    diabatic_offset_kj_mol: float,
    temperature_kelvin: float,
    random_seed: int,
    platform: openmm.Platform,
) -> dict[str, float]:
    masks = evb._adiabatic_force_group_masks()
    integrator = build_nve_adiabatic_integrator(
        timestep=timestep_fs * unit.femtosecond,
        force_group_masks=masks,
        coupling_amplitude_kj_mol=coupling_amplitude_kj_mol,
        coupling_width_per_kj2_mol2=coupling_width_per_kj2_mol2,
        diabatic_offset_kj_mol=diabatic_offset_kj_mol,
    )
    topology = evb._modellers[evb._evb_system_source_state].topology
    sim = app.Simulation(topology, evb._evb_system_scaffold, integrator, platform)
    sim.context.setPositions(evb.evb_initial_positions)

    # Indicator-mode minimisation (see docstring of EVBSystem.run_adiabatic_md).
    evb._apply_indicator_lambdas(
        sim.context, active_state=evb._evb_system_source_state
    )
    sim.minimizeEnergy(maxIterations=200)
    full_indicator = {state: 1.0 for state in evb.state_names}
    evb._apply_context_lambdas(sim.context, full_indicator)
    sim.context.setVelocitiesToTemperature(temperature_kelvin * unit.kelvin, random_seed)

    sample_stride_steps = max(1, int(round(sample_stride_fs / timestep_fs)))
    n_steps = int(round(production_ps * 1000.0 / timestep_fs))
    n_samples = n_steps // sample_stride_steps
    if n_samples < 2:
        raise ValueError(
            f"production_ps={production_ps} is too short for sample_stride_fs={sample_stride_fs} "
            f"at timestep_fs={timestep_fs}."
        )

    times_ps: list[float] = []
    e_total: list[float] = []
    t_start = time.time()
    for sample_idx in range(n_samples):
        sim.step(sample_stride_steps)
        ke = float(
            sim.context.getState(getEnergy=True)
            .getKineticEnergy()
            .value_in_unit(unit.kilojoules_per_mole)
        )
        e_minus = _read_e_minus(integrator)
        times_ps.append((sample_idx + 1) * sample_stride_steps * timestep_fs * 1e-3)
        e_total.append(ke + e_minus)
    elapsed = time.time() - t_start

    drift = _linear_slope(times_ps, e_total)
    mean_e = sum(e_total) / len(e_total)
    rms = math.sqrt(
        sum((value - mean_e) ** 2 for value in e_total) / max(len(e_total) - 1, 1)
    )
    return {
        "timestep_fs": timestep_fs,
        "production_ps": production_ps,
        "n_samples": len(e_total),
        "drift_kj_per_mol_per_ps": drift,
        "rms_kj_per_mol": rms,
        "mean_total_kj_per_mol": mean_e,
        "steps_per_second": n_steps / elapsed if elapsed > 0 else float("inf"),
    }


def _format_table(rows: list[dict[str, float]], *, platform_name: str) -> str:
    lines = [
        f"# NVE drift on SN2 gas-phase adiabatic surface (platform: {platform_name})",
        "",
        "| dt [fs] | drift [kJ/mol/ps] | RMS [kJ/mol] | mean E_total [kJ/mol] | steps/s | n samples |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for r in rows:
        lines.append(
            f"| {r['timestep_fs']:.2f} | {r['drift_kj_per_mol_per_ps']:+.4f} | "
            f"{r['rms_kj_per_mol']:.3f} | {r['mean_total_kj_per_mol']:.3f} | "
            f"{r['steps_per_second']:.1f} | {r['n_samples']} |"
        )
    return "\n".join(lines)


def main() -> None:
    args = parse_args()

    bundle = PreparedBundle.from_parameter_bundle_json(
        args.bundle_dir / "parameter_bundle.json",
        base_dir=args.bundle_dir,
    )
    evb = EVBSystem.from_prepared_bundle(
        bundle, reactive_morse_parameters=SN2_MORSE_PARAMETERS
    )
    platform = openmm.Platform.getPlatformByName(args.platform)

    rows: list[dict[str, float]] = []
    for dt in args.timesteps_fs:
        print(f"[benchmark] dt={dt:.2f} fs ...", flush=True)
        row = _measure_drift(
            evb=evb,
            timestep_fs=float(dt),
            production_ps=float(args.production_ps),
            sample_stride_fs=float(args.sample_stride_fs),
            coupling_amplitude_kj_mol=float(args.coupling_amplitude_kj_mol),
            coupling_width_per_kj2_mol2=float(args.coupling_width_per_kj2_mol2),
            diabatic_offset_kj_mol=float(args.diabatic_offset_kj_mol),
            temperature_kelvin=float(args.temperature_kelvin),
            random_seed=int(args.random_seed),
            platform=platform,
        )
        rows.append(row)
        print(
            f"[benchmark] dt={dt:.2f} fs  drift={row['drift_kj_per_mol_per_ps']:+.4f} kJ/mol/ps "
            f"rms={row['rms_kj_per_mol']:.3f}  steps/s={row['steps_per_second']:.1f}",
            flush=True,
        )

    table = _format_table(rows, platform_name=platform.getName())
    print()
    print(table)
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(table + "\n", encoding="utf-8")
        print(f"\n[benchmark] wrote {args.output}")


if __name__ == "__main__":
    main()
