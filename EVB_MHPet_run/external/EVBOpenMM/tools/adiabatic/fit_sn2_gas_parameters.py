"""Fit EVB coupling H_12 and offset alpha for the SN2 gas-phase fixture.

A6 prerequisite: produce the (H_12, alpha) pair the adiabatic
validation will use. Runs a small mapping-FEP campaign on the
``tests/fixtures/sn2/gas/`` bundle and fits against the canonical
gas-phase targets:

- ΔG‡ = 13.9 kcal/mol (Chandrasekhar, Smith & Jorgensen, JACS 1985)
- ΔG₀ = 0.0 kcal/mol (identity reaction is symmetric by construction)

Output: ``docs/sn2_adiabatic_validation_inputs.json`` with the fitted
parameters, the achieved profile values, and provenance metadata.

Run once locally:

    /home/martin/miniconda3/envs/openmm/bin/python \\
        tools/adiabatic/fit_sn2_gas_parameters.py
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import openmm

REPO_ROOT = Path(__file__).resolve().parents[2]
SRC = REPO_ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))
TOOLS_SN2 = REPO_ROOT / "tools" / "sn2"
if str(TOOLS_SN2) not in sys.path:
    sys.path.insert(0, str(TOOLS_SN2))

from evbopenmm import EVBSystem  # noqa: E402
from evbopenmm.prep import PreparedBundle  # noqa: E402
from build_sn2_system import SN2_MORSE_PARAMETERS  # noqa: E402


DEFAULT_FIXTURE = REPO_ROOT / "tests" / "fixtures" / "sn2" / "gas"
DEFAULT_OUTPUT = REPO_ROOT / "docs" / "sn2_adiabatic_validation_inputs.json"

TARGET_DG_DAGGER_KCAL = 13.9
TARGET_DG0_KCAL = 0.0


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bundle-dir", type=Path, default=DEFAULT_FIXTURE)
    p.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    p.add_argument("--lambda-start", type=float, default=0.95)
    p.add_argument("--lambda-end", type=float, default=0.05)
    p.add_argument("--lambda-step", type=float, default=-0.02, help="Lambda stride (default -0.02 -> 46 windows).")
    p.add_argument("--equilibration-steps", type=int, default=2000)
    p.add_argument("--production-steps", type=int, default=20000)
    p.add_argument("--sample-interval", type=int, default=10)
    p.add_argument("--pre-equilibration-steps", type=int, default=5000)
    p.add_argument("--restraint-k-start-kcal-mol-a2", type=float, default=2.0)
    p.add_argument("--restraint-k-end-kcal-mol-a2", type=float, default=0.0)
    p.add_argument(
        "--production-restraint-k-kcal-mol-a2",
        type=float,
        default=1.0,
        help=(
            "Production-time harmonic positional restraint on heavy solute atoms (C + 2*Cl), "
            "in kcal/mol/Å². Default 1.0 keeps SN2 gas-phase ions from drifting apart "
            "during FEP windows. Pass 0.0 to disable."
        ),
    )
    p.add_argument("--temperature-kelvin", type=float, default=300.0)
    p.add_argument("--timestep-fs", type=float, default=1.0)
    p.add_argument("--friction-per-ps", type=float, default=5.0)
    p.add_argument("--random-seed", type=int, default=20260425)
    p.add_argument("--platform", type=str, default="CUDA")
    p.add_argument("--initial-h12-kcal", type=float, default=5.0)
    p.add_argument("--initial-alpha-kcal", type=float, default=0.0)
    p.add_argument(
        "--h12-bound-kcal",
        type=float,
        default=20.0,
        help="Symmetric H_12 bound in kcal/mol passed to the optimizer (default ±20).",
    )
    p.add_argument(
        "--constrain-alpha-zero",
        action="store_true",
        help=(
            "Force alpha = 0 by passing diabatic_offset_pattern=() to the fitter. "
            "Use for identity (symmetric) reactions where the diabatic offset is "
            "fixed by symmetry — prevents the optimizer from absorbing FEP "
            "asymmetry artifacts into a non-physical alpha."
        ),
    )
    p.add_argument("--n-gap-bins", type=int, default=40)
    p.add_argument("--min-points-per-bin", type=int, default=5)
    return p.parse_args()


def main() -> None:
    args = parse_args()

    bundle = PreparedBundle.from_parameter_bundle_json(
        args.bundle_dir / "parameter_bundle.json", base_dir=args.bundle_dir
    )
    evb = EVBSystem.from_prepared_bundle(
        bundle, reactive_morse_parameters=SN2_MORSE_PARAMETERS
    )
    state_names = evb.state_names
    print(f"[fit] states: {state_names}, atoms: {evb.states[state_names[0]].n_atoms}")

    platform = openmm.Platform.getPlatformByName(args.platform)
    print(f"[fit] platform: {platform.getName()}")

    n_restrained = 0
    if args.production_restraint_k_kcal_mol_a2 > 0.0:
        # Add a CustomExternalForce to keep C + both Cl atoms near their
        # prepared positions throughout production. Without this the
        # gas-phase ions drift apart and the FEP barrier is dominated by
        # escape energy rather than chemistry.
        heavy_indices = [
            atom.index
            for atom in evb._modellers[evb._evb_system_source_state].topology.atoms()
            if atom.element is not None
            and int(atom.element.atomic_number) > 1
        ]
        from openmm import unit as openmm_unit_inner

        positions_nm = evb.evb_initial_positions
        kJ_per_kcal = 4.184
        # k_kcal_mol_per_A2 -> k_kJ_mol_per_nm2 = k_kcal_mol_per_A2 * 4.184 * 100
        k_kj_per_nm2 = float(args.production_restraint_k_kcal_mol_a2) * kJ_per_kcal * 100.0
        force = openmm.CustomExternalForce(
            "0.5 * k_restraint * ((x - x0)^2 + (y - y0)^2 + (z - z0)^2)"
        )
        force.addGlobalParameter("k_restraint", k_kj_per_nm2)
        force.addPerParticleParameter("x0")
        force.addPerParticleParameter("y0")
        force.addPerParticleParameter("z0")
        for idx in heavy_indices:
            v = positions_nm[idx]

            def _comp(component) -> float:
                if hasattr(component, "value_in_unit"):
                    return float(component.value_in_unit(openmm_unit_inner.nanometer))
                return float(component)

            force.addParticle(int(idx), [_comp(v[0]), _comp(v[1]), _comp(v[2])])
        evb._evb_system_scaffold.addForce(force)
        n_restrained = len(heavy_indices)
        print(
            f"[fit] production restraint: k={args.production_restraint_k_kcal_mol_a2} "
            f"kcal/mol/Å² on {n_restrained} heavy atoms ({heavy_indices})"
        )

    from openmm import unit as openmm_unit

    n_windows = max(1, int(round(abs((args.lambda_start - args.lambda_end) / args.lambda_step))) + 1)
    print(
        f"[fit] mapping FEP: lambda {args.lambda_start} -> {args.lambda_end} step {args.lambda_step} "
        f"({n_windows} windows), equilibration={args.equilibration_steps}, "
        f"production={args.production_steps}, pre_equil={args.pre_equilibration_steps} (with k_start={args.restraint_k_start_kcal_mol_a2} kcal/mol/Å²), "
        f"friction={args.friction_per_ps} 1/ps, timestep={args.timestep_fs} fs"
    )
    t0 = time.time()
    window_records = evb.collect_mapping_fep_samples(
        lambda_start=float(args.lambda_start),
        lambda_end=float(args.lambda_end),
        lambda_step=float(args.lambda_step),
        equilibration_steps=int(args.equilibration_steps),
        production_steps=int(args.production_steps),
        sample_interval=int(args.sample_interval),
        temperature=float(args.temperature_kelvin),
        timestep=float(args.timestep_fs),
        friction=float(args.friction_per_ps),
        random_seed=int(args.random_seed),
        platform=platform,
        pre_equilibration=args.pre_equilibration_steps > 0,
        pre_equilibration_lambda=float(args.lambda_start),
        pre_equilibration_random_seed=int(args.random_seed),
        pre_equilibration_solute_restraints=args.pre_equilibration_steps > 0,
        pre_equilibration_solute_restraint_k_start=(
            float(args.restraint_k_start_kcal_mol_a2)
            * openmm_unit.kilocalorie_per_mole / openmm_unit.angstrom ** 2
        ),
        pre_equilibration_solute_restraint_k_end=(
            float(args.restraint_k_end_kcal_mol_a2)
            * openmm_unit.kilocalorie_per_mole / openmm_unit.angstrom ** 2
        ),
    )
    sampling_time = time.time() - t0
    print(
        f"[fit] sampling done in {sampling_time:.1f} s "
        f"({len(window_records)} windows × {args.production_steps // args.sample_interval} samples each)"
    )

    print(
        f"[fit] fitting against ΔG‡={TARGET_DG_DAGGER_KCAL} kcal/mol, "
        f"ΔG₀={TARGET_DG0_KCAL} kcal/mol"
    )
    t1 = time.time()
    fit_kwargs = dict(
        coupling_pattern=[(state_names[0], state_names[1])],
        target_dg_dagger_kcal_mol=TARGET_DG_DAGGER_KCAL,
        target_dg0_kcal_mol=TARGET_DG0_KCAL,
        initial_couplings_kcal_mol={(state_names[0], state_names[1]): float(args.initial_h12_kcal)},
        temperature=float(args.temperature_kelvin),
        n_gap_bins=int(args.n_gap_bins),
        min_points_per_bin=int(args.min_points_per_bin),
        input_energy_unit="kJ/mol",
        coupling_bounds_kcal_mol=(
            -float(args.h12_bound_kcal),
            float(args.h12_bound_kcal),
        ),
    )
    if args.constrain_alpha_zero:
        # Force alpha = 0: pass an empty offset pattern, so the fitter
        # varies only the coupling. Identity (symmetric) reactions
        # require this — alpha is fixed by symmetry, not a free knob.
        fit_kwargs["diabatic_offset_pattern"] = ()
        print("[fit] alpha constrained to 0 (--constrain-alpha-zero)")
    else:
        fit_kwargs["initial_offsets_kcal_mol"] = {
            state_names[1]: float(args.initial_alpha_kcal)
        }
    fit = evb.fit_evb_parameters(window_records, **fit_kwargs)
    fit_time = time.time() - t1

    # The fitting layer canonicalizes pairs (alphabetical), so the dict key
    # may be (state_b, state_a) even though we passed (state_a, state_b).
    couplings = fit["best_couplings_kcal_mol"]
    assert len(couplings) == 1, f"expected one coupling pair, got {couplings!r}"
    fitted_h12 = float(next(iter(couplings.values())))
    # When alpha is constrained, the fitter returns an empty offsets dict.
    fitted_alpha = float(
        fit["best_offsets_kcal_mol"].get(state_names[1], 0.0)
    )
    achieved_dg_dagger = fit["best_dg_dagger_kcal_mol"]
    achieved_dg0 = fit["best_dg0_kcal_mol"]
    print(
        f"[fit] fit done in {fit_time:.1f} s. "
        f"H12={fitted_h12:.4f} kcal/mol  α={fitted_alpha:.4f} kcal/mol  "
        f"objective={fit['objective_kcal2_mol2']:.4g}"
    )
    print(
        f"[fit]   final ΔG‡ = {achieved_dg_dagger if achieved_dg_dagger is not None else 'N/A'} kcal/mol "
        f"(target {TARGET_DG_DAGGER_KCAL})"
    )
    print(
        f"[fit]   final ΔG₀ = {achieved_dg0 if achieved_dg0 is not None else 'N/A'} kcal/mol "
        f"(target {TARGET_DG0_KCAL})"
    )
    if fit["warnings"]:
        for w in fit["warnings"]:
            print(f"[fit] warning: {w}")

    KJ_PER_KCAL = 4.184
    payload = {
        "system": "SN2 gas-phase (Cl⁻ + CH₃Cl + Cl⁻)",
        "fixture": str(args.bundle_dir.relative_to(REPO_ROOT)),
        "fit": {
            "h12_kcal_mol": fitted_h12,
            "alpha_kcal_mol": fitted_alpha,
            "h12_kj_mol": fitted_h12 * KJ_PER_KCAL,
            "alpha_kj_mol": fitted_alpha * KJ_PER_KCAL,
        },
        "achieved_thermochemistry_kcal_mol": {
            "dg_dagger": None if achieved_dg_dagger is None else float(achieved_dg_dagger),
            "dg0": None if achieved_dg0 is None else float(achieved_dg0),
            "objective_kcal2_mol2": float(fit["objective_kcal2_mol2"]),
            "optimizer_success": bool(fit["optimizer"]["success"]),
            "warnings": list(fit["warnings"]),
        },
        "targets_kcal_mol": {
            "dg_dagger": TARGET_DG_DAGGER_KCAL,
            "dg0": TARGET_DG0_KCAL,
            "source": "Chandrasekhar, Smith & Jorgensen, JACS 1985 (gas-phase identity SN2)",
        },
        "sampling": {
            "lambda_start": float(args.lambda_start),
            "lambda_end": float(args.lambda_end),
            "lambda_step": float(args.lambda_step),
            "n_windows": n_windows,
            "equilibration_steps": int(args.equilibration_steps),
            "production_steps": int(args.production_steps),
            "sample_interval": int(args.sample_interval),
            "pre_equilibration_steps": int(args.pre_equilibration_steps),
            "restraint_k_start_kcal_mol_a2": float(args.restraint_k_start_kcal_mol_a2),
            "restraint_k_end_kcal_mol_a2": float(args.restraint_k_end_kcal_mol_a2),
            "production_restraint_k_kcal_mol_a2": float(args.production_restraint_k_kcal_mol_a2),
            "n_heavy_atoms_restrained": int(n_restrained),
            "temperature_kelvin": float(args.temperature_kelvin),
            "timestep_fs": float(args.timestep_fs),
            "friction_per_ps": float(args.friction_per_ps),
            "random_seed": int(args.random_seed),
            "platform": platform.getName(),
            "sampling_seconds": sampling_time,
            "fit_seconds": fit_time,
        },
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")
    print(f"[fit] wrote {args.output}")


if __name__ == "__main__":
    main()
