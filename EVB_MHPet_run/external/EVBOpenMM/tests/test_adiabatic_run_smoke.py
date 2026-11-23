"""End-to-end smoke test for ``EVBSystem.run_adiabatic_md``.

Build the water-dimer two-state EVB scaffold (the canonical lightweight
fixture used by phase-A tests), run a small adiabatic budget, and check:

- the returned dict has the documented shape (``trace`` / ``summary`` /
  ``config`` / ``files``);
- when ``output_directory`` is given, ``adiabatic_trace.csv`` and
  ``summary.json`` exist with the expected schema;
- the trace has the expected number of rows for the production budget
  divided by ``report_interval_steps``;
- summary statistics agree with what a direct walk over the trace would
  produce.

SCAAS is not exercised here — that lands in A5.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from evbopenmm import EVBSystem


WATER_DIMER_REACTANT_PDB = """\
ATOM      1  O   HOH A   1       0.000   0.000   0.000  1.00  0.00           O
ATOM      2  H1  HOH A   1       0.957   0.000   0.000  1.00  0.00           H
ATOM      3  H2  HOH A   1      -0.240   0.927   0.000  1.00  0.00           H
ATOM      4  O   HOH A   2       5.000   0.000   0.000  1.00  0.00           O
ATOM      5  H1  HOH A   2       5.957   0.000   0.000  1.00  0.00           H
ATOM      6  H2  HOH A   2       4.760   0.927   0.000  1.00  0.00           H
TER
END
"""

WATER_DIMER_PRODUCT_PDB = """\
ATOM      1  O   HOH A   1       0.100   0.000   0.000  1.00  0.00           O
ATOM      2  H1  HOH A   1       1.057   0.000   0.000  1.00  0.00           H
ATOM      3  H2  HOH A   1      -0.140   0.927   0.000  1.00  0.00           H
ATOM      4  O   HOH A   2       5.100   0.000   0.000  1.00  0.00           O
ATOM      5  H1  HOH A   2       6.057   0.000   0.000  1.00  0.00           H
ATOM      6  H2  HOH A   2       4.860   0.927   0.000  1.00  0.00           H
TER
END
"""


def _atom_mapping() -> dict[tuple[str, str, int, str], tuple[str, str, int, str]]:
    mapping: dict[tuple[str, str, int, str], tuple[str, str, int, str]] = {}
    for residue_id in (1, 2):
        for atom_name in ("O", "H1", "H2"):
            mapping[("reactant", "A", residue_id, atom_name)] = (
                "product",
                "A",
                residue_id,
                atom_name,
            )
    return mapping


def _build_two_state_evb(tmp_path: Path) -> EVBSystem:
    reactant = tmp_path / "reactant.pdb"
    product = tmp_path / "product.pdb"
    reactant.write_text(WATER_DIMER_REACTANT_PDB, encoding="utf-8")
    product.write_text(WATER_DIMER_PRODUCT_PDB, encoding="utf-8")

    evb = EVBSystem(
        reactant=reactant,
        product=product,
        atom_mapping=_atom_mapping(),
        auto_build_forces=False,
    )
    evb.build_evb_system(initial_state="reactant")
    evb.add_vdw_forces()
    evb.add_bond_forces()
    evb.add_angle_forces()
    evb.add_torsion_forces()
    return evb


_EXPECTED_TRACE_HEADER = (
    "step",
    "time_ps",
    "V1_kj_mol",
    "V2_kj_mol",
    "dV_kj_mol",
    "E_minus_kj_mol",
    "c1sq",
    "c2sq",
    "w1",
    "w2",
    "H12_kj_mol",
    "U_umbrella_kj_mol",
    "dV_center_kj_mol",
    "K_umbrella_per_kj_mol",
)


def test_run_adiabatic_md_writes_trace_and_summary(tmp_path: Path) -> None:
    evb = _build_two_state_evb(tmp_path)

    output_dir = tmp_path / "adiabatic_run"
    result = evb.run_adiabatic_md(
        coupling_amplitude_kj_mol=20.0,
        coupling_width_per_kj2_mol2=0.0,
        diabatic_offset_kj_mol=0.0,
        integrator="langevin_middle",
        temperature_kelvin=300.0,
        friction_per_ps=1.0,
        timestep_fs=0.5,
        production_steps=20,
        equilibration_steps=10,
        report_interval_steps=5,
        minimise_first=True,
        random_seed=12345,
        output_directory=output_dir,
    )

    assert set(result.keys()) == {"trace", "summary", "config", "files"}
    assert result["files"]["trace_csv"] == str(output_dir / "adiabatic_trace.csv")
    assert result["files"]["summary_json"] == str(output_dir / "summary.json")
    assert result["files"]["coordinates_dcd"] is None  # no coord interval set

    trace_path = Path(result["files"]["trace_csv"])
    assert trace_path.exists()
    with trace_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        assert tuple(header) == _EXPECTED_TRACE_HEADER
        rows = list(reader)
    # 20 production steps / 5 step stride = 4 reports.
    assert len(rows) == 4

    summary_path = Path(result["files"]["summary_json"])
    payload = json.loads(summary_path.read_text(encoding="utf-8"))
    assert set(payload.keys()) == {"summary", "config", "n_trace_rows"}
    assert payload["n_trace_rows"] == 4
    assert payload["summary"]["n_samples"] == 4
    assert payload["config"]["coupling_amplitude_kj_mol"] == pytest.approx(20.0)
    assert payload["config"]["integrator"] == "langevin_middle"


def test_run_adiabatic_md_in_memory_no_output_directory(tmp_path: Path) -> None:
    evb = _build_two_state_evb(tmp_path)

    result = evb.run_adiabatic_md(
        coupling_amplitude_kj_mol=20.0,
        production_steps=10,
        report_interval_steps=5,
        minimise_first=True,
        random_seed=42,
        output_directory=None,
    )
    assert result["files"]["trace_csv"] is None
    assert result["files"]["summary_json"] is None
    # In-memory trace still populated.
    assert result["summary"]["n_samples"] == 2
    assert len(result["trace"]) == 2
    for row in result["trace"]:
        assert set(_EXPECTED_TRACE_HEADER) <= set(row.keys())


def test_run_adiabatic_md_emits_dcd_when_coord_interval_set(tmp_path: Path) -> None:
    evb = _build_two_state_evb(tmp_path)

    output_dir = tmp_path / "adiabatic_run_with_coords"
    result = evb.run_adiabatic_md(
        coupling_amplitude_kj_mol=20.0,
        production_steps=10,
        report_interval_steps=5,
        coord_interval_steps=5,
        minimise_first=False,
        random_seed=7,
        output_directory=output_dir,
    )
    coord_path = result["files"]["coordinates_dcd"]
    assert coord_path is not None
    assert Path(coord_path).exists()
    assert Path(coord_path).stat().st_size > 0
    # Topology PDB lands next to the DCD.
    assert (output_dir / "coordinates.pdb").exists()


def test_run_adiabatic_md_rejects_invalid_integrator(tmp_path: Path) -> None:
    evb = _build_two_state_evb(tmp_path)
    with pytest.raises(ValueError, match="Unknown integrator"):
        evb.run_adiabatic_md(
            coupling_amplitude_kj_mol=10.0,
            production_steps=10,
            integrator="rk4",
        )


def test_run_adiabatic_md_rejects_zero_production(tmp_path: Path) -> None:
    evb = _build_two_state_evb(tmp_path)
    with pytest.raises(ValueError, match="production_steps"):
        evb.run_adiabatic_md(
            coupling_amplitude_kj_mol=10.0,
            production_steps=0,
        )


def test_run_adiabatic_md_umbrella_columns_track_inputs(tmp_path: Path) -> None:
    """When umbrella K and dV_center are passed, the trace records them on
    every row and the U_umbrella column is non-zero whenever ΔV ≠ dV_center.
    """

    evb = _build_two_state_evb(tmp_path)

    K = 0.01
    dV_center = 50.0
    output_dir = tmp_path / "adiabatic_umbrella_smoke"
    result = evb.run_adiabatic_md(
        coupling_amplitude_kj_mol=20.0,
        production_steps=10,
        report_interval_steps=5,
        minimise_first=True,
        random_seed=99,
        output_directory=output_dir,
        umbrella_force_constant_per_kj_mol=K,
        umbrella_dv_center_kj_mol=dV_center,
    )
    assert result["config"]["umbrella_force_constant_per_kj_mol"] == pytest.approx(K)
    assert result["config"]["umbrella_dv_center_kj_mol"] == pytest.approx(dV_center)
    for row in result["trace"]:
        assert row["K_umbrella_per_kj_mol"] == pytest.approx(K)
        assert row["dV_center_kj_mol"] == pytest.approx(dV_center)
        # U_umbrella = 0.5 * K * (dV - dV_center)^2 must match the trace's
        # other columns at every sample.
        expected_u = 0.5 * K * (row["dV_kj_mol"] - dV_center) ** 2
        assert row["U_umbrella_kj_mol"] == pytest.approx(expected_u, abs=1e-6, rel=1e-6)
