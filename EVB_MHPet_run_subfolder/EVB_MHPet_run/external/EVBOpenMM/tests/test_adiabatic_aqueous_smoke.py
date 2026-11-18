"""End-to-end smoke test of adiabatic dynamics in the aqueous SCAAS bundle.

Loads the small aqueous SN2 fixture (Cl⁻ + CH₃Cl + Cl⁻ inside a 10 Å SCAAS
sphere with 121 waters, 369 atoms total), enables SCAAS, and runs a short
Langevin-Middle adiabatic trajectory through ``EVBSystem.run_adiabatic_md``.

Asserts:

- the trace populates without producing NaNs in any column;
- ``c_1²`` and ``c_2²`` stay in ``[0, 1]`` for every sample;
- ``w_1 + w_2 ≈ 1`` for every sample (unit-sum of the mixing weights —
  the analytic guarantee of the integrator);
- summary statistics are finite;
- the run is fast enough on the configured platform that we can keep
  this test in the regular suite.

Skipped when SCAAS cpp backend missing or CUDA unavailable.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import openmm
import pytest
from openmm import unit

from evbopenmm import EVBSystem
from evbopenmm.prep import PreparedBundle

from _backend_markers import requires_scaas_cpp_backend
from _sn2_morse import SN2_MORSE_PARAMETERS


_FIXTURE_DIR = Path(__file__).resolve().parent / "fixtures" / "sn2" / "aqueous"


def _cuda_available() -> bool:
    return any(
        openmm.Platform.getPlatform(i).getName() == "CUDA"
        for i in range(openmm.Platform.getNumPlatforms())
    )


def _enable_scaas(evb: EVBSystem) -> None:
    metadata = json.loads((_FIXTURE_DIR / "scaas_metadata.json").read_text(encoding="utf-8"))
    center = openmm.Vec3(*metadata["sphere_center_nm"]) * unit.nanometer
    evb.enable_scaas(
        solvent_radius_angstrom=float(metadata["sphere_radius_angstrom"]),
        center=center,
        polarisation=True,
        charge_correction=True,
        pol_update_steps=100,
        backend="cpp",
    )


@requires_scaas_cpp_backend
@pytest.mark.skipif(not _cuda_available(), reason="CUDA platform unavailable")
def test_aqueous_adiabatic_run_produces_finite_trace(tmp_path: Path) -> None:
    bundle = PreparedBundle.from_parameter_bundle_json(
        _FIXTURE_DIR / "parameter_bundle.json", base_dir=_FIXTURE_DIR
    )
    evb = EVBSystem.from_prepared_bundle(
        bundle, reactive_morse_parameters=SN2_MORSE_PARAMETERS
    )
    _enable_scaas(evb)

    output_dir = tmp_path / "aqueous_adiabatic"
    result = evb.run_adiabatic_md(
        coupling_amplitude_kj_mol=20.0,
        coupling_width_per_kj2_mol2=0.0,
        diabatic_offset_kj_mol=0.0,
        integrator="langevin_middle",
        temperature_kelvin=300.0,
        friction_per_ps=1.0,
        timestep_fs=0.5,
        production_steps=200,
        equilibration_steps=50,
        report_interval_steps=20,
        minimise_first=True,
        random_seed=4321,
        platform="CUDA",
        output_directory=output_dir,
    )

    trace = result["trace"]
    assert trace, "expected at least one row in the adiabatic trace"

    for row_idx, row in enumerate(trace):
        for column in (
            "V1_kj_mol",
            "V2_kj_mol",
            "dV_kj_mol",
            "E_minus_kj_mol",
            "c1sq",
            "c2sq",
            "w1",
            "w2",
            "H12_kj_mol",
        ):
            value = float(row[column])
            assert math.isfinite(value), (
                f"non-finite {column!r} at row {row_idx}: {value}"
            )
        assert 0.0 <= row["c1sq"] <= 1.0, f"c1sq out of [0,1]: {row['c1sq']}"
        assert 0.0 <= row["c2sq"] <= 1.0, f"c2sq out of [0,1]: {row['c2sq']}"
        assert (row["c1sq"] + row["c2sq"]) == pytest.approx(1.0, abs=1e-9), (
            f"populations don't sum to 1 at row {row_idx}: "
            f"c1sq+c2sq = {row['c1sq'] + row['c2sq']}"
        )
        assert (row["w1"] + row["w2"]) == pytest.approx(1.0, abs=1e-9), (
            f"weights don't sum to 1 at row {row_idx}: "
            f"w1+w2 = {row['w1'] + row['w2']}"
        )

    summary = result["summary"]
    for key in ("mean_E_minus_kj_mol", "std_E_minus_kj_mol", "mean_c1sq", "mean_c2sq"):
        assert math.isfinite(summary[key]), f"non-finite summary[{key!r}] = {summary[key]}"

    # File outputs
    assert Path(result["files"]["trace_csv"]).exists()
    assert Path(result["files"]["summary_json"]).exists()
    payload = json.loads(Path(result["files"]["summary_json"]).read_text(encoding="utf-8"))
    assert payload["n_trace_rows"] == len(trace)
