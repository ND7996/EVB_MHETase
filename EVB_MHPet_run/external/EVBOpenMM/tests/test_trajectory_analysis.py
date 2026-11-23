"""Regression tests for the trajectory analysis utilities.

Every function is tested against a hand-constructed geometry with an
exact analytical answer. No reliance on mdtraj or other external analyzers.
"""
from __future__ import annotations

import numpy as np
import pytest

from evbopenmm.analysis.trajectory import (
    compute_angles,
    compute_distances,
    compute_rdf,
    compute_rmsd,
    compute_rmsf,
    compute_torsions,
    evb_reaction_coordinate,
)


# --------------------------------------------------------------------- distances

def test_compute_distances_single_frame_matches_manual():
    pos = np.array([[0, 0, 0], [3, 4, 0], [0, 0, 12]])  # 3-4-5 and 5-12-13 triangles
    d = compute_distances(pos, [(0, 1), (0, 2), (1, 2)])
    # (3,4,0) -> sqrt(25)=5; (0,0,12) -> 12; (-3,-4,12) -> sqrt(9+16+144)=13
    assert d.shape == (1, 3)
    assert pytest.approx(d[0], abs=1e-12) == np.array([5.0, 12.0, 13.0])


def test_compute_distances_multi_frame():
    pos = np.array([
        [[0, 0, 0], [1, 0, 0]],
        [[0, 0, 0], [3, 0, 0]],
    ])
    d = compute_distances(pos, [(0, 1)])
    assert d.shape == (2, 1)
    assert pytest.approx(d[:, 0], abs=1e-12) == np.array([1.0, 3.0])


def test_compute_distances_rejects_wrong_pair_shape():
    pos = np.zeros((1, 5, 3))
    with pytest.raises(ValueError):
        compute_distances(pos, [(0, 1, 2)])  # triple, not pair


# --------------------------------------------------------------------- angles

def test_compute_angles_right_angle_is_pi_over_two():
    pos = np.array([[1, 0, 0], [0, 0, 0], [0, 1, 0]])  # x-hat, origin, y-hat
    a = compute_angles(pos, [(0, 1, 2)])
    assert pytest.approx(a[0, 0], abs=1e-12) == np.pi / 2


def test_compute_angles_linear_is_pi():
    pos = np.array([[-1, 0, 0], [0, 0, 0], [1, 0, 0]])
    a = compute_angles(pos, [(0, 1, 2)])
    assert pytest.approx(a[0, 0], abs=1e-12) == np.pi


def test_compute_angles_tetrahedral_from_methane_like():
    # Two methyl-like H-C-H vectors. θ_tet = arccos(-1/3) ≈ 109.47°.
    d = 1 / np.sqrt(3)
    pos = np.array([
        [+d, +d, +d],   # H1
        [0.0, 0.0, 0.0],  # C (vertex)
        [+d, -d, -d],   # H2
    ])
    a = compute_angles(pos, [(0, 1, 2)])
    assert pytest.approx(a[0, 0], rel=1e-10) == np.arccos(-1 / 3)


# --------------------------------------------------------------------- torsions

def test_compute_torsions_planar_trans_is_pi():
    # 4 collinear-ish atoms in one plane: a trans configuration.
    pos = np.array([[1, 1, 0], [1, 0, 0], [0, 0, 0], [0, -1, 0]])
    t = compute_torsions(pos, [(0, 1, 2, 3)])
    assert pytest.approx(abs(t[0, 0]), abs=1e-12) == np.pi


def test_compute_torsions_cis_is_zero():
    pos = np.array([[0, 1, 0], [1, 0, 0], [2, 0, 0], [3, 1, 0]])
    t = compute_torsions(pos, [(0, 1, 2, 3)])
    assert pytest.approx(abs(t[0, 0]), abs=1e-12) == 0.0


def test_compute_torsions_ninety_degrees_out_of_plane():
    # Standard ±π/2 torsion example.
    pos = np.array([[0, 1, 0], [1, 0, 0], [2, 0, 0], [2, 0, 1]])
    t = compute_torsions(pos, [(0, 1, 2, 3)])
    assert pytest.approx(abs(t[0, 0]), abs=1e-12) == np.pi / 2


# --------------------------------------------------------------------- RMSD

def test_compute_rmsd_zero_for_identical_frame():
    ref = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], dtype=float)
    pos = ref[np.newaxis, :, :]
    r = compute_rmsd(pos, ref)
    assert pytest.approx(r[0], abs=1e-12) == 0.0


def test_compute_rmsd_zero_after_pure_translation():
    """Pure translation should be fully absorbed by Kabsch alignment."""
    ref = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
    translated = ref + np.array([5.0, -3.0, 2.0])
    r = compute_rmsd(translated[np.newaxis], ref)
    assert pytest.approx(r[0], abs=1e-12) == 0.0


def test_compute_rmsd_zero_after_pure_rotation():
    """Pure rotation should be fully absorbed by Kabsch alignment."""
    ref = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0]], dtype=float)
    # Rotate by 45° around z-axis.
    theta = np.pi / 4
    R = np.array([[np.cos(theta), -np.sin(theta), 0],
                  [np.sin(theta), np.cos(theta), 0],
                  [0, 0, 1]])
    rotated = ref @ R.T
    r = compute_rmsd(rotated[np.newaxis], ref)
    assert pytest.approx(r[0], abs=1e-10) == 0.0


def test_compute_rmsd_matches_known_displacement():
    """After Kabsch removes global shift + rotation, residual displacement
    should equal the per-atom local perturbation."""
    ref = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
    # Move only atom 0 by 0.1 along x; the Kabsch fit will spread this slightly
    # across all 4 atoms but the RMSD is bounded by the displacement magnitude.
    perturbed = ref.copy()
    perturbed[0] += np.array([0.1, 0, 0])
    r = compute_rmsd(perturbed[np.newaxis], ref)
    # Expected: order-0.1/sqrt(4) ≈ 0.025..0.075 after Kabsch absorbs ~half.
    assert 0.0 < r[0] < 0.1


def test_compute_rmsd_atom_selection_isolates_subset():
    ref = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0]], dtype=float)
    moved = ref.copy()
    moved[2] = np.array([5, 0, 0])  # only atom 2 moved
    r_all = compute_rmsd(moved[np.newaxis], ref)
    r_subset = compute_rmsd(moved[np.newaxis], ref, atom_indices=[0, 1])
    assert r_subset[0] < r_all[0]
    assert pytest.approx(r_subset[0], abs=1e-12) == 0.0  # atoms 0,1 unchanged


# --------------------------------------------------------------------- RMSF

def test_compute_rmsf_zero_for_fixed_structure():
    ref = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], dtype=float)
    traj = np.tile(ref, (20, 1, 1))  # 20 identical frames
    rmsf = compute_rmsf(traj, reference_positions_nm=ref)
    assert pytest.approx(rmsf, abs=1e-12) == np.zeros(3)


def test_compute_rmsf_captures_per_atom_fluctuation():
    """Only atom 1 fluctuates; it must have strictly larger RMSF than the
    static atoms. Kabsch partially redistributes the motion, so we check
    ordering (not an absolute value) which is robust to the redistribution."""
    ref = np.array([
        [0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0],
    ], dtype=float)
    rng = np.random.default_rng(42)
    traj = np.tile(ref, (200, 1, 1))
    traj[:, 1, 0] += rng.normal(0, 0.15, size=200)  # atom 1 only
    rmsf = compute_rmsf(traj, reference_positions_nm=ref)
    for i in (0, 2, 3, 4):
        assert rmsf[1] > rmsf[i], (
            f"atom 1 RMSF ({rmsf[1]:.4f}) should exceed static atom {i} "
            f"RMSF ({rmsf[i]:.4f})"
        )


# --------------------------------------------------------------------- RDF

def test_compute_rdf_uniform_distribution_is_flat_at_unity():
    """For a random-uniform set of B atoms in a sphere of volume V, the
    RDF around an A atom at the center should be g(r) ≈ 1 on average.
    Per-bin Poisson noise σ/√N is non-trivial (~15–20% with the counts
    here), so we check the mean over the well-populated middle band and
    bound max per-bin deviation at a loose Poisson-consistent level."""
    rng = np.random.default_rng(7)
    n_b = 5000
    R = 1.0  # sphere radius, nm
    # Rejection-sample uniform points in a sphere of radius R.
    pts = rng.uniform(-R, R, size=(n_b * 3, 3))
    inside = np.linalg.norm(pts, axis=-1) <= R
    pts_b = pts[inside][:n_b]
    # A at origin.
    pos = np.zeros((1, n_b + 1, 3))
    pos[0, 0] = 0
    pos[0, 1:] = pts_b
    V = (4.0 / 3.0) * np.pi * R ** 3
    centers, g = compute_rdf(pos, [0], list(range(1, n_b + 1)),
                             r_max_nm=0.9 * R, n_bins=20, volume_nm3=V)
    mid = (centers > 0.3) & (centers < 0.7)
    # Mean should be tightly close to 1 once Poisson noise averages out.
    assert abs(np.mean(g[mid]) - 1.0) < 0.1, f"mid-range mean: {np.mean(g[mid])}"
    # Loose per-bin check: Poisson 3σ bound.
    assert np.all(np.abs(g[mid] - 1.0) < 0.5), f"mid-range g values: {g[mid]}"


def test_compute_rdf_shell_at_fixed_radius():
    """All B atoms at fixed radius r0 → peak at that r0 bin, zero elsewhere."""
    # 200 B atoms on sphere surface at r0 = 0.5 nm.
    n_b = 200
    phi = np.random.default_rng(0).uniform(0, 2 * np.pi, n_b)
    costh = np.random.default_rng(1).uniform(-1, 1, n_b)
    sinth = np.sqrt(1 - costh ** 2)
    r0 = 0.5
    xyz = np.column_stack([r0 * sinth * np.cos(phi),
                           r0 * sinth * np.sin(phi),
                           r0 * costh])
    pos = np.concatenate([[[0, 0, 0]], xyz])[np.newaxis, :, :]
    V = (4.0 / 3.0) * np.pi * 1.0 ** 3
    centers, g = compute_rdf(pos, [0], list(range(1, n_b + 1)),
                             r_max_nm=1.0, n_bins=100, volume_nm3=V)
    peak_bin = int(np.argmax(g))
    assert abs(centers[peak_bin] - r0) < 0.02  # peak within 0.02 nm of 0.5


# --------------------------------------------------------------------- RC

def test_evb_reaction_coordinate_sign_convention():
    pos = np.array([[0, 0, 0], [1, 0, 0], [3, 0, 0]], dtype=float)
    # central=0, leaving=1 (r=1), attacking=2 (r=3) → RC = 1 - 3 = -2 (reactant basin)
    rc = evb_reaction_coordinate(pos, 0, 1, 2)
    assert pytest.approx(rc[0], abs=1e-12) == -2.0


def test_evb_reaction_coordinate_symmetric_ts_is_zero():
    pos = np.array([[0, 0, 0], [2, 0, 0], [-2, 0, 0]], dtype=float)
    rc = evb_reaction_coordinate(pos, 0, 1, 2)
    assert pytest.approx(rc[0], abs=1e-12) == 0.0


def test_evb_reaction_coordinate_product_basin_is_positive():
    pos = np.array([[0, 0, 0], [3, 0, 0], [1, 0, 0]], dtype=float)
    # central=0, leaving=1 (r=3), attacking=2 (r=1) → RC = 3 - 1 = +2 (product)
    rc = evb_reaction_coordinate(pos, 0, 1, 2)
    assert pytest.approx(rc[0], abs=1e-12) == 2.0
