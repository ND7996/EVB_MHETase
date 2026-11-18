"""A6.2: SN2 adiabatic-vs-mapping-FEP methodological validation.

Runs both methods on the SN2 gas-phase fixture with the same EVB
Hamiltonian (``H_12``, ``α``) and reconstructs the free-energy profile
``G(ΔV)`` from each. If the integrator and umbrella restraint are
correctly implemented, both profiles must agree within statistical
error — that is the methodological consistency test.

Pipeline
--------

1. **Adiabatic umbrella sweep** — N windows on ``ΔV``, each running
   ``EVBSystem.run_adiabatic_md`` with ``umbrella_force_constant_per_kj_mol``
   set so the gap distributions overlap.
2. **WHAM/MBAR reconstruction** — pymbar 4 ``FES`` to bin the trace
   samples and produce ``G(ΔV)`` on the adiabatic surface.
3. **Mapping-FEP comparison** — ``run_mapping_fep_evb_profile`` at the
   same ``(H_12, α)`` for the reference profile.
4. **Compare** — overlay both ``G(ΔV)`` curves; report
   ``ΔG‡_adia`` and ``ΔG‡_FEP`` with their difference.

The expected output for a passing test: the two profiles overlay
within sampling noise (a few kT) over the dV range that both methods
sample. ``ΔG‡_adia`` and ``ΔG‡_FEP`` should agree to within ~kT ≈ 2.5
kJ/mol per replicate.
"""

from __future__ import annotations

import argparse
import csv as _csv
import json
import sys
import time
from pathlib import Path

import numpy as np
import openmm
from openmm import unit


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


# Symmetric H_12 fit on QM Morse with α constrained to 0 (identity SN2
# requires α = 0 by symmetry; allowing the optimizer to vary α just
# absorbs FEP sampling asymmetry into a non-physical offset).
# Values from `fit_sn2_gas_parameters.py --constrain-alpha-zero`.
DEFAULT_H12_KCAL = 20.0           # |H_12| = 83.68 kJ/mol (sign irrelevant since H_12² in eigenvalue)
DEFAULT_ALPHA_KCAL = 0.0          # α    = 0 by identity-reaction symmetry
DEFAULT_TEMPERATURE_K = 300.0
KJ_PER_KCAL = 4.184
GAS_CONSTANT_KJ_PER_MOL_PER_K = 0.00831446261815324


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--bundle-dir", type=Path, default=REPO_ROOT / "tests/fixtures/sn2/gas")
    # EVB Hamiltonian
    p.add_argument("--h12-kcal-mol", type=float, default=DEFAULT_H12_KCAL)
    p.add_argument("--alpha-kcal-mol", type=float, default=DEFAULT_ALPHA_KCAL)
    p.add_argument("--temperature-k", type=float, default=DEFAULT_TEMPERATURE_K)
    # Umbrella sweep
    p.add_argument("--n-windows", type=int, default=11)
    p.add_argument("--dv-center-min-kcal", type=float, default=-250.0)
    p.add_argument("--dv-center-max-kcal", type=float, default=+250.0)
    p.add_argument(
        "--umbrella-k-per-kcal",
        type=float,
        default=4.0e-3,
        help="Umbrella K in (kcal/mol)^-1; default 4e-3 → σ ≈ 12 kcal/mol "
             "(half the 50 kcal/mol window spacing).",
    )
    p.add_argument("--equilibration-steps", type=int, default=2000)
    p.add_argument("--production-steps", type=int, default=40000)
    p.add_argument("--report-interval-steps", type=int, default=20)
    p.add_argument("--timestep-fs", type=float, default=0.5)
    p.add_argument("--friction-per-ps", type=float, default=5.0)
    # Mapping-FEP comparison
    p.add_argument("--fep-lambda-step", type=float, default=-0.04)
    p.add_argument("--fep-equilibration-steps", type=int, default=2000)
    p.add_argument("--fep-production-steps", type=int, default=20000)
    p.add_argument("--fep-pre-equilibration-steps", type=int, default=5000)
    p.add_argument("--fep-restraint-k-kcal-mol-a2", type=float, default=2.0)
    # Common
    p.add_argument("--random-seed", type=int, default=20260426)
    p.add_argument("--platform", default="CUDA")
    p.add_argument("--out-root", type=Path, default=REPO_ROOT / "scans/sn2_adiabatic_validation")
    p.add_argument("--skip-adiabatic", action="store_true", help="Reuse existing adiabatic traces if present.")
    p.add_argument("--skip-fep", action="store_true", help="Reuse existing FEP profile if present.")
    return p.parse_args(argv)


def _load_evb(bundle_dir: Path) -> EVBSystem:
    bundle = PreparedBundle.from_parameter_bundle_json(
        bundle_dir / "parameter_bundle.json", base_dir=bundle_dir
    )
    return EVBSystem.from_prepared_bundle(
        bundle, reactive_morse_parameters=SN2_MORSE_PARAMETERS
    )


# ---------------------------------------------------------------------------
# Adiabatic umbrella sweep
# ---------------------------------------------------------------------------


def run_adiabatic_umbrella_sweep(args, evb: EVBSystem):
    out_root = args.out_root / "adiabatic_umbrella"
    out_root.mkdir(parents=True, exist_ok=True)
    centers_kcal = np.linspace(args.dv_center_min_kcal, args.dv_center_max_kcal, args.n_windows)
    K_kcal = float(args.umbrella_k_per_kcal)

    # Convert to kJ/mol — the integrator works in kJ/mol.
    K_kj = K_kcal / KJ_PER_KCAL  # K in (kJ/mol)^-1 = K in (kcal/mol)^-1 / 4.184
    centers_kj = centers_kcal * KJ_PER_KCAL
    h12_kj = args.h12_kcal_mol * KJ_PER_KCAL
    alpha_kj = args.alpha_kcal_mol * KJ_PER_KCAL

    print(
        f"[a6.2] umbrella sweep: {args.n_windows} windows, "
        f"dV ∈ [{args.dv_center_min_kcal:+.1f}, {args.dv_center_max_kcal:+.1f}] kcal/mol "
        f"(spacing {(args.dv_center_max_kcal-args.dv_center_min_kcal)/(args.n_windows-1):.1f}), "
        f"K = {K_kcal:.2e} (kcal/mol)⁻¹"
    )

    rows = []
    for i, (center_kcal, center_kj) in enumerate(zip(centers_kcal, centers_kj)):
        window_dir = out_root / f"window_{i:02d}"
        trace_path = window_dir / "adiabatic_trace.csv"
        summary_path = window_dir / "summary.json"

        if args.skip_adiabatic and trace_path.exists() and summary_path.exists():
            summary = json.loads(summary_path.read_text())
            n_samples = int(summary.get("summary", summary).get("n_samples", 0))
            print(f"[a6.2] window {i:2d}/{args.n_windows} dV0={center_kcal:+7.1f} kcal/mol  (reusing: n={n_samples})")
        else:
            t0 = time.time()
            print(f"[a6.2] window {i:2d}/{args.n_windows} dV0={center_kcal:+7.1f} kcal/mol  ", end="", flush=True)
            result = evb.run_adiabatic_md(
                coupling_amplitude_kj_mol=h12_kj,
                diabatic_offset_kj_mol=alpha_kj,
                integrator="langevin_middle",
                temperature_kelvin=args.temperature_k,
                friction_per_ps=args.friction_per_ps,
                timestep_fs=args.timestep_fs,
                production_steps=args.production_steps,
                equilibration_steps=args.equilibration_steps,
                report_interval_steps=args.report_interval_steps,
                minimise_first=True,
                random_seed=int(args.random_seed) + i,
                platform=str(args.platform),
                output_directory=window_dir,
                umbrella_force_constant_per_kj_mol=float(K_kj),
                umbrella_dv_center_kj_mol=float(center_kj),
            )
            n_samples = result["summary"]["n_samples"]
            print(f"({time.time()-t0:5.1f}s, n={n_samples}, mean dV = {result['summary']['mean_dV_kj_mol']/KJ_PER_KCAL:+7.1f} kcal/mol)")

        rows.append({
            "window": i,
            "dv_center_kj_mol": float(center_kj),
            "dv_center_kcal_mol": float(center_kcal),
            "k_kcal_inv": K_kcal,
            "k_kj_inv": K_kj,
            "trace_csv": str(trace_path),
        })
    return rows


# ---------------------------------------------------------------------------
# WHAM / MBAR reconstruction
# ---------------------------------------------------------------------------


def reconstruct_adiabatic_profile(args, sweep_rows):
    """Use pymbar 4's FES to reconstruct G(dV) from the umbrella samples."""
    from pymbar import FES

    n_windows = len(sweep_rows)
    centers_kj = np.array([r["dv_center_kj_mol"] for r in sweep_rows])
    K_kj = float(sweep_rows[0]["k_kj_inv"])
    kT_kj = GAS_CONSTANT_KJ_PER_MOL_PER_K * args.temperature_k
    beta = 1.0 / kT_kj

    # Load all dV samples per window
    sample_arrays = []
    n_k = []
    for r in sweep_rows:
        path = Path(r["trace_csv"])
        with path.open("r", newline="") as f:
            reader = _csv.DictReader(f)
            samples = np.array([float(row["dV_kj_mol"]) for row in reader])
        sample_arrays.append(samples)
        n_k.append(len(samples))
    n_k = np.array(n_k, dtype=int)
    n_total = int(n_k.sum())
    dV_all_kj = np.concatenate(sample_arrays)

    # u_kn[k, n] = β · 0.5 · K · (ΔV_n - center_k)^2  (bias of window k applied to sample n)
    u_kn = np.zeros((n_windows, n_total), dtype=float)
    for k in range(n_windows):
        u_kn[k] = beta * 0.5 * K_kj * (dV_all_kj - centers_kj[k]) ** 2

    print(f"[a6.2] WHAM: {n_windows} windows, total {n_total} samples")

    # Compute the unbiased u_n for FES (zero in our case — adiabatic surface
    # is the unbiased ensemble).
    u_n_unbiased = np.zeros(n_total)

    # Bin grid (kJ/mol) — slightly tighter than the umbrella grid
    bin_edges_kj = np.linspace(
        sweep_rows[0]["dv_center_kj_mol"] - 50.0 * KJ_PER_KCAL,
        sweep_rows[-1]["dv_center_kj_mol"] + 50.0 * KJ_PER_KCAL,
        61,
    )

    fes = FES(u_kn, n_k, mbar_options={"verbose": False})
    fes.generate_fes(
        u_n_unbiased,
        dV_all_kj,
        fes_type="histogram",
        histogram_parameters={"bin_edges": [bin_edges_kj]},
    )
    bin_centers_kj = 0.5 * (bin_edges_kj[:-1] + bin_edges_kj[1:])
    # Restrict the evaluation grid to bins that actually contain samples,
    # so pymbar's histogram lookup never KeyErrors on an empty bin.
    sample_bin_indices = np.unique(np.digitize(dV_all_kj, bin_edges_kj) - 1)
    valid_mask = (sample_bin_indices >= 0) & (sample_bin_indices < bin_centers_kj.size)
    populated_indices = sample_bin_indices[valid_mask]
    populated_centers_kj = bin_centers_kj[populated_indices]
    populated_result = fes.get_fes(
        populated_centers_kj, reference_point="from-lowest", uncertainty_method=None
    )

    # Inflate populated results back to the full grid (NaN where no samples).
    f_i_kT_full = np.full(bin_centers_kj.size, np.nan, dtype=float)
    f_i_kT_full[populated_indices] = np.array(populated_result["f_i"], dtype=float)
    result = {"f_i": f_i_kT_full}

    # FES result is in units of kT (dimensionless) when generated this way.
    f_i_kT = np.array(result["f_i"], dtype=float)
    f_i_kj = f_i_kT * kT_kj
    f_i_kcal = f_i_kj / KJ_PER_KCAL

    finite_mask = np.isfinite(f_i_kj)
    if finite_mask.any():
        dG_dagger_kcal = float(np.nanmax(f_i_kcal[finite_mask]) - np.nanmin(f_i_kcal[finite_mask]))
    else:
        dG_dagger_kcal = float("nan")

    return {
        "bin_centers_kj_mol": bin_centers_kj.tolist(),
        "bin_centers_kcal_mol": (bin_centers_kj / KJ_PER_KCAL).tolist(),
        "G_kj_mol": f_i_kj.tolist(),
        "G_kcal_mol": f_i_kcal.tolist(),
        "n_samples_per_window": n_k.tolist(),
        "umbrella_centers_kj_mol": centers_kj.tolist(),
        "kT_kj_mol": float(kT_kj),
        "dG_dagger_kcal_mol": dG_dagger_kcal,
    }


# ---------------------------------------------------------------------------
# Mapping-FEP reference run (same H_12, α)
# ---------------------------------------------------------------------------


def run_mapping_fep(args, evb: EVBSystem):
    out_root = args.out_root / "mapping_fep"
    out_root.mkdir(parents=True, exist_ok=True)

    summary_path = out_root / "fep_summary.json"
    if args.skip_fep and summary_path.exists():
        print("[a6.2] mapping-FEP: reusing existing fep_summary.json")
        return json.loads(summary_path.read_text())

    print(
        f"[a6.2] mapping FEP: lambda 0.95 → 0.05 step {args.fep_lambda_step}, "
        f"production={args.fep_production_steps}, pre_equil={args.fep_pre_equilibration_steps}"
    )
    t0 = time.time()
    profile = evb.run_mapping_fep_evb_profile(
        lambda_start=0.95,
        lambda_end=0.05,
        lambda_step=float(args.fep_lambda_step),
        equilibration_steps=int(args.fep_equilibration_steps),
        production_steps=int(args.fep_production_steps),
        sample_interval=10,
        temperature=float(args.temperature_k),
        timestep=1.0,
        friction=float(args.friction_per_ps),
        random_seed=int(args.random_seed),
        platform=openmm.Platform.getPlatformByName(str(args.platform)),
        alpha_kcal_mol=float(args.alpha_kcal_mol),
        hij_kcal_mol=float(args.h12_kcal_mol),
        n_gap_bins=40,
        min_points_per_bin=5,
        pre_equilibration=True,
        pre_equilibration_lambda=0.95,
        pre_equilibration_random_seed=int(args.random_seed),
        pre_equilibration_solute_restraints=True,
        pre_equilibration_solute_restraint_k_start=(
            float(args.fep_restraint_k_kcal_mol_a2) * unit.kilocalorie_per_mole / unit.angstrom ** 2
        ),
        pre_equilibration_solute_restraint_k_end=0.0 * unit.kilocalorie_per_mole / unit.angstrom ** 2,
        output_directory=out_root,
    )
    print(f"  ({time.time()-t0:.1f}s)")

    thermo = profile["thermochemistry"]
    state_norm = profile["umbrella"]["state_free_energies_normalized_kcal_mol"]
    state_raw = profile["umbrella"]["state_free_energies_kcal_mol"]

    # Pull the canonical EVB ground-state profile from evb_profile.csv —
    # this is the adiabatic G(ΔV) the FEP run already reconstructed
    # using the same H_12, α; we compare *this* against the umbrella+WHAM
    # reconstruction directly (no need to project per-state profiles).
    evb_profile_path = out_root / "evb_profile.csv"
    fep_gap_kcal: list[float] = []
    fep_g_kcal: list[float] = []
    if evb_profile_path.exists():
        with evb_profile_path.open("r", newline="") as f:
            for row in _csv.DictReader(f):
                g = row.get("evb_ground_min_norm", "").strip()
                gap = row.get("gap_center", "").strip()
                if g and gap:
                    try:
                        fep_g_kcal.append(float(g))
                        fep_gap_kcal.append(float(gap))
                    except ValueError:
                        continue

    summary = {
        "umbrella_gap_centers_kcal_mol": list(profile["umbrella"]["gap_centers_kcal_mol"]),
        "umbrella_state_free_energies_kcal_mol": {
            name: list(values) for name, values in state_raw.items()
        },
        "umbrella_state_free_energies_normalized_kcal_mol": {
            name: list(values) for name, values in state_norm.items()
        },
        "state_names": list(state_norm.keys()),
        "evb_ground_profile": {
            "gap_kcal_mol": fep_gap_kcal,
            "G_kcal_mol": fep_g_kcal,
        },
        "thermochemistry": {
            "dg_dagger_kcal_mol": thermo.get("dg_dagger_kcal_mol"),
            "dg0_kcal_mol": thermo.get("dg0_kcal_mol"),
            "warnings": list(thermo.get("warnings", ())),
        },
    }
    summary_path.write_text(json.dumps(summary, indent=2, default=str))
    return summary


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------


def _evb_ground_state_kcal(v1_kcal, v2_kcal, alpha_kcal, h12_kcal):
    """E_- of the 2x2 EVB Hamiltonian, used to project the FEP umbrella
    profile (which gives one ``G_state(ΔV)`` per state) onto the
    adiabatic surface."""
    arr = np.asarray
    v1, v2 = arr(v1_kcal, dtype=float), arr(v2_kcal, dtype=float)
    d = (v2 + alpha_kcal) - v1
    r = np.sqrt(d * d + 4.0 * h12_kcal ** 2)
    return 0.5 * (v1 + v2 + alpha_kcal - r)


def make_plot(args, profile_adia, profile_fep, out_path: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7.0, 5.0), dpi=120)

    # Adiabatic curve
    bin_kcal = np.array(profile_adia["bin_centers_kcal_mol"])
    g_adia = np.array(profile_adia["G_kcal_mol"])
    finite = np.isfinite(g_adia)
    if finite.any():
        g_adia_shifted = g_adia - np.nanmin(g_adia[finite])
        ax.plot(bin_kcal[finite], g_adia_shifted[finite], "-o", ms=4, lw=1.4,
                color="#1f77b4", label="adiabatic + umbrella (WHAM)")

    # Mapping-FEP curve: read the canonical EVB ground-state profile that
    # the FEP analysis already reconstructed at the same (H_12, α). This
    # is the apples-to-apples G(ΔV) on E_- — no need to re-project.
    fep_evb = profile_fep.get("evb_ground_profile", {})
    fep_gap_kcal = np.array(fep_evb.get("gap_kcal_mol", []), dtype=float)
    fep_g_kcal = np.array(fep_evb.get("G_kcal_mol", []), dtype=float)
    if fep_gap_kcal.size and fep_g_kcal.size:
        finite_fep = np.isfinite(fep_g_kcal)
        if finite_fep.any():
            g_fep_shifted = fep_g_kcal - np.nanmin(fep_g_kcal[finite_fep])
            ax.plot(fep_gap_kcal[finite_fep], g_fep_shifted[finite_fep], "--s", ms=4, lw=1.4,
                    color="#d62728", label="mapping-FEP (canonical EVB profile)")

    ax.set_xlabel("ΔV [kcal/mol]")
    ax.set_ylabel("G(ΔV) on E₋ [kcal/mol]")
    ax.set_title(
        f"SN2 gas-phase methodological consistency\n"
        f"H₁₂ = {args.h12_kcal_mol:.3f} kcal/mol, α = {args.alpha_kcal_mol:+.3f} kcal/mol"
    )
    ax.legend(loc="best")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_path)
    print(f"[a6.2] wrote {out_path}")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main(argv=None):
    args = parse_args(argv)
    args.out_root.mkdir(parents=True, exist_ok=True)
    print(
        f"[a6.2] H_12 = {args.h12_kcal_mol:.3f} kcal/mol "
        f"({args.h12_kcal_mol*KJ_PER_KCAL:.4f} kJ/mol), "
        f"α = {args.alpha_kcal_mol:+.3f} kcal/mol "
        f"({args.alpha_kcal_mol*KJ_PER_KCAL:+.4f} kJ/mol)"
    )

    evb = _load_evb(args.bundle_dir)
    print(f"[a6.2] fixture: {evb.states[evb.state_names[0]].n_atoms} atoms")

    print()
    sweep_rows = run_adiabatic_umbrella_sweep(args, evb)

    print()
    profile_adia = reconstruct_adiabatic_profile(args, sweep_rows)
    print(f"[a6.2] WHAM ΔG‡_adia ≈ {profile_adia['dG_dagger_kcal_mol']:.3f} kcal/mol")

    print()
    # Re-build EVB from scratch — the umbrella sweep modified the simulation context state.
    evb = _load_evb(args.bundle_dir)
    profile_fep = run_mapping_fep(args, evb)
    fep_dg = profile_fep["thermochemistry"].get("dg_dagger_kcal_mol")
    print(f"[a6.2] mapping-FEP ΔG‡_FEP = {fep_dg} kcal/mol")

    out_json = args.out_root / "validation_results.json"
    out_json.write_text(json.dumps({
        "config": {k: (str(v) if isinstance(v, Path) else v) for k, v in vars(args).items()},
        "adiabatic_umbrella": profile_adia,
        "mapping_fep": profile_fep,
        "windows": sweep_rows,
    }, indent=2, default=str))
    print(f"[a6.2] wrote {out_json}")

    plot_path = args.out_root / "validation_comparison.png"
    make_plot(args, profile_adia, profile_fep, plot_path)

    # Summary box
    print()
    print("=" * 70)
    print("                METHODOLOGICAL CONSISTENCY SUMMARY")
    print("=" * 70)
    print(f"  EVB Hamiltonian: H_12 = {args.h12_kcal_mol:.3f} kcal/mol, "
          f"α = {args.alpha_kcal_mol:+.3f} kcal/mol")
    print(f"  ΔG‡ (adiabatic+umbrella) ≈ {profile_adia['dG_dagger_kcal_mol']:.3f} kcal/mol")
    print(f"  ΔG‡ (mapping-FEP)        = {fep_dg} kcal/mol")
    if fep_dg is not None and np.isfinite(profile_adia['dG_dagger_kcal_mol']):
        delta = profile_adia['dG_dagger_kcal_mol'] - float(fep_dg)
        print(f"  Δ                         = {delta:+.3f} kcal/mol "
              f"({delta*KJ_PER_KCAL:+.2f} kJ/mol; "
              f"kT @ 300 K ≈ 0.596 kcal/mol)")


if __name__ == "__main__":
    main()
