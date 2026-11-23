from __future__ import annotations

import math

import numpy as np
import pytest

from evbopenmm.scaas import (
    SCAASShellDefinition,
    SCAASWaterMolecule,
    compute_polarization_snapshot_python,
)


def _build_water_positions(radius_nm: float, theta_rad: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    oxygen = np.array([radius_nm, 0.0, 0.0], dtype=float)
    dipole_direction = np.array([math.cos(theta_rad), math.sin(theta_rad), 0.0], dtype=float)
    hydrogen_1 = oxygen + 0.05 * dipole_direction
    hydrogen_2 = oxygen + 0.05 * dipole_direction
    return oxygen, hydrogen_1, hydrogen_2


def _synthetic_snapshot_positions() -> tuple[np.ndarray, tuple[SCAASWaterMolecule, ...]]:
    molecules = []
    positions: list[np.ndarray] = []
    thetas = (0.55, 0.55, 1.10, 0.20)
    radii = (1.92, 1.88, 1.22, 0.35)
    for residue_id, (radius_nm, theta_rad) in enumerate(zip(radii, thetas), start=1):
        oxygen, hydrogen_1, hydrogen_2 = _build_water_positions(radius_nm, theta_rad)
        base_index = len(positions)
        positions.extend((oxygen, hydrogen_1, hydrogen_2))
        molecules.append(
            SCAASWaterMolecule(
                oxygen_index=base_index,
                hydrogen1_index=base_index + 1,
                hydrogen2_index=base_index + 2,
                residue_name="HOH",
                residue_id=residue_id,
            )
        )
    return np.asarray(positions, dtype=float), tuple(molecules)


def _reference_q6_snapshot(
    *,
    positions_nm: np.ndarray,
    molecules: tuple[SCAASWaterMolecule, ...],
    shells: tuple[SCAASShellDefinition, ...],
    center_nm: tuple[float, float, float],
    update_correction: bool,
    charge_correction: bool,
    step: int,
    update_interval: int,
    theta_corr: tuple[float, ...],
    theta_corr_accumulator: tuple[float, ...],
) -> dict[str, object]:
    theta_corr_local = [float(value) for value in theta_corr]
    theta_corr_accumulator_local = [float(value) for value in theta_corr_accumulator]
    charge_correction_update = bool(
        update_correction
        and charge_correction
        and shells
        and step > 0
        and update_interval > 0
        and (step % update_interval) == 0
    )
    if charge_correction_update:
        for shell_idx, shell in enumerate(shells):
            theta_corr_local[shell_idx] += (
                theta_corr_accumulator_local[shell_idx] / float(update_interval) - math.acos(shell.cstb)
            )
            theta_corr_accumulator_local[shell_idx] = 0.0

    center = np.asarray(center_nm, dtype=float)
    theta = []
    radial = []
    for molecule in molecules:
        oxygen = positions_nm[molecule.oxygen_index]
        hydrogen_1 = positions_nm[molecule.hydrogen1_index]
        hydrogen_2 = positions_nm[molecule.hydrogen2_index]
        dipole = hydrogen_1 + hydrogen_2 - 2.0 * oxygen
        radial_vector = oxygen - center
        dipole_norm = float(np.linalg.norm(dipole))
        radial_norm = float(np.linalg.norm(radial_vector))
        radial.append(radial_norm)
        if dipole_norm <= 1e-12 or radial_norm <= 1e-12:
            theta.append(0.0)
            continue
        scp = float(np.dot(dipole, radial_vector) / (dipole_norm * radial_norm))
        scp = max(-1.0, min(1.0, scp))
        theta.append(math.acos(scp))

    shell_members = [[] for _ in shells]
    if shells:
        inner_boundary = shells[-1].outer_radius_nm - shells[-1].thickness_nm
        for mol_idx, radius in enumerate(radial):
            if radius <= inner_boundary:
                continue
            shell_idx = 0
            for candidate in range(len(shells) - 1, 0, -1):
                if radius <= shells[candidate].outer_radius_nm:
                    shell_idx = candidate
                    break
            shell_members[shell_idx].append(mol_idx)

    active = [0.0 for _ in molecules]
    targets = [0.0 for _ in molecules]
    corrections = [0.0 for _ in molecules]
    shell_average_theta: list[float | None] = [None for _ in shells]
    for shell_idx, members in enumerate(shell_members):
        members.sort(key=lambda mol_idx: (theta[mol_idx], mol_idx))
        if not members:
            continue
        shell_theta_sum = 0.0
        for rank, mol_idx in enumerate(members, start=1):
            arg = 1.0 + (1.0 - 2.0 * float(rank)) / float(len(members))
            theta0 = math.acos(max(-1.0, min(1.0, arg)))
            theta0 = theta0 - 1.5 * math.sin(theta0) * shells[shell_idx].cstb
            theta0 = max(0.0, min(math.pi, theta0))
            active[mol_idx] = 1.0
            targets[mol_idx] = theta0
            corrections[mol_idx] = theta_corr_local[shell_idx]
            shell_theta_sum += theta[mol_idx]
        shell_average_theta[shell_idx] = shell_theta_sum / float(len(members))
        if update_correction and charge_correction:
            theta_corr_accumulator_local[shell_idx] += shell_average_theta[shell_idx]

    return {
        "active": tuple(active),
        "targets": tuple(targets),
        "corrections": tuple(corrections),
        "theta_corr": tuple(theta_corr_local),
        "theta_corr_accumulator": tuple(theta_corr_accumulator_local),
        "theta": tuple(theta),
        "radial_nm": tuple(radial),
        "shell_members": tuple(tuple(member for member in members) for members in shell_members),
        "shell_average_theta": tuple(shell_average_theta),
        "charge_correction_update": charge_correction_update,
    }


def _default_shells() -> tuple[SCAASShellDefinition, ...]:
    return (
        SCAASShellDefinition(index=1, outer_radius_nm=2.0, thickness_nm=0.05, cstb=0.20),
        SCAASShellDefinition(index=2, outer_radius_nm=1.95, thickness_nm=0.10, cstb=-0.10),
        SCAASShellDefinition(index=3, outer_radius_nm=1.85, thickness_nm=0.15, cstb=0.05),
    )


def test_snapshot_matches_q6_reference_without_charge_correction() -> None:
    positions_nm, molecules = _synthetic_snapshot_positions()
    shells = _default_shells()
    snapshot = compute_polarization_snapshot_python(
        positions_nm=positions_nm,
        molecules=molecules,
        shells=shells,
        center_nm=(0.0, 0.0, 0.0),
        update_correction=True,
        charge_correction=False,
        step=37,
        update_interval=100,
        theta_corr=(0.2, -0.15, 0.05),
        theta_corr_accumulator=(0.0, 0.0, 0.0),
    )
    reference = _reference_q6_snapshot(
        positions_nm=positions_nm,
        molecules=molecules,
        shells=shells,
        center_nm=(0.0, 0.0, 0.0),
        update_correction=True,
        charge_correction=False,
        step=37,
        update_interval=100,
        theta_corr=(0.2, -0.15, 0.05),
        theta_corr_accumulator=(0.0, 0.0, 0.0),
    )

    assert snapshot.charge_correction_update is False
    assert snapshot.shell_members == reference["shell_members"]
    assert snapshot.active == reference["active"]
    assert snapshot.corrections == reference["corrections"]
    assert snapshot.theta_corr == reference["theta_corr"]
    assert snapshot.theta_corr_accumulator == reference["theta_corr_accumulator"]
    assert snapshot.targets == pytest.approx(reference["targets"], rel=0.0, abs=1e-12)


def test_snapshot_matches_q6_reference_with_charge_correction_update() -> None:
    positions_nm, molecules = _synthetic_snapshot_positions()
    shells = _default_shells()
    snapshot = compute_polarization_snapshot_python(
        positions_nm=positions_nm,
        molecules=molecules,
        shells=shells,
        center_nm=(0.0, 0.0, 0.0),
        update_correction=True,
        charge_correction=True,
        step=100,
        update_interval=100,
        theta_corr=(0.25, -0.10, 0.05),
        theta_corr_accumulator=(120.0, 80.0, 45.0),
    )
    reference = _reference_q6_snapshot(
        positions_nm=positions_nm,
        molecules=molecules,
        shells=shells,
        center_nm=(0.0, 0.0, 0.0),
        update_correction=True,
        charge_correction=True,
        step=100,
        update_interval=100,
        theta_corr=(0.25, -0.10, 0.05),
        theta_corr_accumulator=(120.0, 80.0, 45.0),
    )

    assert snapshot.charge_correction_update is True
    assert snapshot.shell_members == reference["shell_members"]
    assert snapshot.active == reference["active"]
    assert snapshot.targets == pytest.approx(reference["targets"], rel=0.0, abs=1e-12)
    assert snapshot.theta_corr == pytest.approx(reference["theta_corr"], rel=0.0, abs=1e-12)
    assert snapshot.theta_corr_accumulator == pytest.approx(
        reference["theta_corr_accumulator"], rel=0.0, abs=1e-12
    )
    for actual, expected in zip(snapshot.shell_average_theta, reference["shell_average_theta"], strict=True):
        if expected is None:
            assert actual is None
        else:
            assert actual == pytest.approx(expected, rel=0.0, abs=1e-12)
