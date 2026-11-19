"""Regression tests for LRA group-contribution analysis.

The module under test (`evbopenmm.analysis.group_contributions`) decomposes
⟨ΔE_r⟩ per residue from a trajectory sampled at a single λ endpoint, and
combines two such ensembles into LRA + reorganization energies.

We test against analytical Coulomb/LJ values on a 2-atom solute + 2 single-
atom "residues" system with hand-crafted charges/σ/ε so the expected per-
residue ΔE is trivial to compute by hand.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from types import SimpleNamespace

import numpy as np
import openmm
import pytest
from openmm import app, unit

from evbopenmm.analysis.group_contributions import (
    COULOMB_CONSTANT_KJ_NM_PER_E2,
    IONIZED_RESIDUE_NAMES,
    KJ_PER_KCAL,
    WARSHEL_SCALING,
    compute_per_residue_delta_e,
    compute_per_solute_atom_delta_e,
    lra_per_residue,
    summarize_lra,
)


def _make_nonbonded_force(n_particles: int, charges: list[float],
                          sigmas_nm: list[float], epsilons_kj: list[float]) -> openmm.NonbondedForce:
    """Build a NonbondedForce with given per-atom (charge, σ, ε)."""
    nb = openmm.NonbondedForce()
    nb.setNonbondedMethod(openmm.NonbondedForce.NoCutoff)
    for i in range(n_particles):
        nb.addParticle(
            charges[i] * unit.elementary_charge,
            sigmas_nm[i] * unit.nanometer,
            epsilons_kj[i] * unit.kilojoules_per_mole,
        )
    return nb


def _make_system_with_nb(n_particles: int, *, charges, sigmas_nm, epsilons_kj) -> openmm.System:
    sys = openmm.System()
    for _ in range(n_particles):
        sys.addParticle(1.0 * unit.dalton)
    nb = _make_nonbonded_force(n_particles, charges, sigmas_nm, epsilons_kj)
    sys.addForce(nb)
    return sys


def _make_mock_evb_system(reactant_sys, product_sys):
    """Return a tiny object exposing just the attribute the module needs."""
    return SimpleNamespace(_state_systems={"reactant": reactant_sys, "product": product_sys})


def _make_topology(n_atoms: int, residue_names: list[str]) -> app.Topology:
    """Build a minimal OpenMM Topology with one atom per residue.

    For multi-atom residues, provide repeated residue names in adjacent slots
    and they'll be grouped — but for our simple test we use one atom per residue.
    """
    top = app.Topology()
    chain = top.addChain(id="A")
    elems = {"C": app.Element.getBySymbol("C"),
             "O": app.Element.getBySymbol("O"),
             "H": app.Element.getBySymbol("H"),
             "N": app.Element.getBySymbol("N")}
    for i, name in enumerate(residue_names):
        res = top.addResidue(name, chain)
        top.addAtom(f"X{i}", elems.get(name[:1], elems["C"]), res)
    return top


def test_per_residue_delta_e_matches_analytical_two_charge_case():
    """Minimal 3-atom system: 1 Q-atom + 2 non-Q "residues". Per-residue ΔE
    should equal the analytical Coulomb + LJ pair contribution."""
    # Atom 0 = Q-atom: charge changes between states; σ=0.3 nm, ε=0.5 kJ/mol (same in both states)
    # Atom 1 = residue "WAT" non-Q: fixed charge 0.5 e, σ=0.25 nm, ε=0.3 kJ/mol
    # Atom 2 = residue "GLU" non-Q: fixed charge -0.8 e, σ=0.28 nm, ε=0.4 kJ/mol
    qA = [+0.5, +0.5, -0.8]   # state A: Q-atom charge = +0.5
    qB = [-0.3, +0.5, -0.8]   # state B: Q-atom charge = -0.3
    sigmas = [0.30, 0.25, 0.28]
    epsilons = [0.5, 0.3, 0.4]
    reactant_sys = _make_system_with_nb(3, charges=qA, sigmas_nm=sigmas, epsilons_kj=epsilons)
    product_sys = _make_system_with_nb(3, charges=qB, sigmas_nm=sigmas, epsilons_kj=epsilons)
    evb = _make_mock_evb_system(reactant_sys, product_sys)
    topo = _make_topology(3, ["SOL", "WAT", "GLU"])  # SOL placeholder for solute

    # Single-frame positions (nm): Q at origin; residue atoms offset by known distances.
    positions = np.array([
        [0.0, 0.0, 0.0],   # Q atom
        [0.4, 0.0, 0.0],   # WAT at 0.4 nm
        [0.0, 0.6, 0.0],   # GLU at 0.6 nm
    ])

    contribs = compute_per_residue_delta_e(
        evb, topo, positions,
        solute_atom_indices=[0],
        state_A="reactant", state_B="product",
        lj_combining="lorentz-berthelot",
    )

    # Index by residue name.
    by_name = {c.residue_name: c for c in contribs}
    assert set(by_name) == {"WAT", "GLU"}  # SOL is entirely solute; skipped.

    # WAT: r=0.4 nm, q_Q change = qB[0] - qA[0] = -0.3 - 0.5 = -0.8
    # ΔE_elec(WAT) = k * q_res * (q_Q_B - q_Q_A) / r
    #             = 138.935 * 0.5 * (-0.8) / 0.4    kJ/mol
    #             = -138.935 kJ/mol
    #             = -33.205 kcal/mol
    expected_wat_elec_kj = COULOMB_CONSTANT_KJ_NM_PER_E2 * 0.5 * (-0.8) / 0.4
    expected_wat_elec_kcal = expected_wat_elec_kj / KJ_PER_KCAL
    assert pytest.approx(by_name["WAT"].mean_elec, abs=1e-6) == expected_wat_elec_kcal

    # ΔE_vdw(WAT) = 0 because Q-atom σ, ε are unchanged between states.
    assert pytest.approx(by_name["WAT"].mean_vdw, abs=1e-9) == 0.0

    # GLU: r=0.6, ΔE_elec = 138.935 * (-0.8) * (-0.8) / 0.6  (q_res * Δq_Q)
    # = 138.935 * 1.066 ... wait: q_res = -0.8, Δq_Q = -0.8
    # ΔE_elec = k * q_res * Δq_Q / r = k * (-0.8) * (-0.8) / 0.6 = k * 0.64 / 0.6 = +148.198
    expected_glu_elec_kj = COULOMB_CONSTANT_KJ_NM_PER_E2 * (-0.8) * (-0.8) / 0.6
    expected_glu_elec_kcal = expected_glu_elec_kj / KJ_PER_KCAL
    assert pytest.approx(by_name["GLU"].mean_elec, abs=1e-6) == expected_glu_elec_kcal
    assert pytest.approx(by_name["GLU"].mean_vdw, abs=1e-9) == 0.0


def test_per_solute_atom_delta_e_matches_analytical():
    """Same 3-atom system as the per-residue analytical test, decomposed per
    Q-atom instead of per residue. The single Q-atom's ΔE_elec must equal the
    sum of its interactions with both environment atoms, and Φ_a must be the
    environment Coulomb potential at the Q-atom."""
    qA = [+0.5, +0.5, -0.8]
    qB = [-0.3, +0.5, -0.8]
    sigmas = [0.30, 0.25, 0.28]
    epsilons = [0.5, 0.3, 0.4]
    reactant_sys = _make_system_with_nb(3, charges=qA, sigmas_nm=sigmas, epsilons_kj=epsilons)
    product_sys = _make_system_with_nb(3, charges=qB, sigmas_nm=sigmas, epsilons_kj=epsilons)
    evb = _make_mock_evb_system(reactant_sys, product_sys)
    topo = _make_topology(3, ["SOL", "WAT", "GLU"])
    positions = np.array([[0.0, 0.0, 0.0], [0.4, 0.0, 0.0], [0.0, 0.6, 0.0]])

    atoms = compute_per_solute_atom_delta_e(
        evb, topo, positions, solute_atom_indices=[0],
        state_A="reactant", state_B="product")
    assert len(atoms) == 1
    a0 = atoms[0]
    assert a0.solute_atom_index == 0
    assert pytest.approx(a0.delta_q_e, abs=1e-12) == -0.8  # qB[0]-qA[0]

    # Φ_a = k·(q_WAT/0.4 + q_GLU/0.6) / KJ_PER_KCAL  (kcal/mol/e)
    phi_kj = COULOMB_CONSTANT_KJ_NM_PER_E2 * (0.5 / 0.4 + (-0.8) / 0.6)
    assert pytest.approx(a0.mean_phi, abs=1e-6) == phi_kj / KJ_PER_KCAL
    # ΔE_elec,a = Δq·Φ_a
    assert pytest.approx(a0.mean_elec, abs=1e-6) == (-0.8) * phi_kj / KJ_PER_KCAL
    assert pytest.approx(a0.mean_vdw, abs=1e-9) == 0.0


def test_per_solute_atom_total_matches_per_residue_total():
    """The two decompositions are consistent marginalizations: summing ΔE over
    all solute atoms equals summing ΔE over all residues (both = total
    solute↔environment ΔE). Uses a 4-atom system with 2 Q-atoms + 2 env
    residues and a 2-frame trajectory."""
    # atoms 0,1 = solute (charges change); 2,3 = environment residues (fixed).
    qA = [+0.4, -0.2, +0.5, -0.7]
    qB = [-0.1, +0.3, +0.5, -0.7]
    sigmas = [0.30, 0.31, 0.25, 0.28]
    epsilons = [0.5, 0.6, 0.3, 0.4]
    rsys = _make_system_with_nb(4, charges=qA, sigmas_nm=sigmas, epsilons_kj=epsilons)
    psys = _make_system_with_nb(4, charges=qB, sigmas_nm=sigmas, epsilons_kj=epsilons)
    evb = _make_mock_evb_system(rsys, psys)
    topo = _make_topology(4, ["SOL", "SOL", "WAT", "GLU"])  # atoms 0,1 both in SOL residue
    frames = np.array([
        [[0.0, 0.0, 0.0], [0.15, 0.0, 0.0], [0.5, 0.1, 0.0], [0.0, 0.55, 0.2]],
        [[0.0, 0.0, 0.0], [0.16, 0.02, 0.0], [0.45, 0.2, 0.1], [0.1, 0.6, 0.1]],
    ])
    kw = dict(solute_atom_indices=[0, 1], state_A="reactant", state_B="product")

    per_res = compute_per_residue_delta_e(evb, topo, frames, **kw)
    per_atom = compute_per_solute_atom_delta_e(evb, topo, frames, **kw)

    res_elec = sum(c.delta_e_elec_kcal_mol for c in per_res)   # (n_frames,)
    res_vdw = sum(c.delta_e_vdw_kcal_mol for c in per_res)
    atom_elec = sum(a.delta_e_elec_kcal_mol for a in per_atom)
    atom_vdw = sum(a.delta_e_vdw_kcal_mol for a in per_atom)

    np.testing.assert_allclose(atom_elec, res_elec, atol=1e-9)
    np.testing.assert_allclose(atom_vdw, res_vdw, atol=1e-9)
    assert {a.solute_atom_index for a in per_atom} == {0, 1}


def test_per_solute_atom_env_restriction_isolates_group():
    """env_atom_indices restricts the environment sum; restricting to WAT (atom 2)
    must reproduce exactly the WAT-only contribution, and WAT-only + GLU-only must
    sum to the full (all-environment) result."""
    qA = [+0.5, +0.5, -0.8]
    qB = [-0.3, +0.5, -0.8]
    sig = [0.30, 0.25, 0.28]
    eps = [0.5, 0.3, 0.4]
    evb = _make_mock_evb_system(
        _make_system_with_nb(3, charges=qA, sigmas_nm=sig, epsilons_kj=eps),
        _make_system_with_nb(3, charges=qB, sigmas_nm=sig, epsilons_kj=eps))
    topo = _make_topology(3, ["SOL", "WAT", "GLU"])
    positions = np.array([[0.0, 0.0, 0.0], [0.4, 0.0, 0.0], [0.0, 0.6, 0.0]])
    kw = dict(solute_atom_indices=[0], state_A="reactant", state_B="product")
    full = compute_per_solute_atom_delta_e(evb, topo, positions, **kw)[0]
    wat = compute_per_solute_atom_delta_e(evb, topo, positions, env_atom_indices=[1], **kw)[0]
    glu = compute_per_solute_atom_delta_e(evb, topo, positions, env_atom_indices=[2], **kw)[0]
    # WAT-only Φ = k·0.5/0.4
    assert pytest.approx(wat.mean_phi, abs=1e-6) == COULOMB_CONSTANT_KJ_NM_PER_E2 * (0.5 / 0.4) / KJ_PER_KCAL
    # groups partition the full result
    assert pytest.approx(wat.mean_elec + glu.mean_elec, abs=1e-9) == full.mean_elec


def test_per_solute_atom_cutoff_zeros_far_pairs():
    """A cutoff must zero the potential from environment atoms beyond it."""
    qA = [+0.5, +0.5, -0.8]
    qB = [-0.3, +0.5, -0.8]
    sig = [0.30, 0.25, 0.28]
    eps = [0.5, 0.3, 0.4]
    evb = _make_mock_evb_system(
        _make_system_with_nb(3, charges=qA, sigmas_nm=sig, epsilons_kj=eps),
        _make_system_with_nb(3, charges=qB, sigmas_nm=sig, epsilons_kj=eps))
    topo = _make_topology(3, ["SOL", "WAT", "GLU"])
    positions = np.array([[0.0, 0.0, 0.0], [0.4, 0.0, 0.0], [0.0, 0.6, 0.0]])
    # cutoff 0.5 nm keeps WAT (0.4) drops GLU (0.6)
    a0 = compute_per_solute_atom_delta_e(
        evb, topo, positions, solute_atom_indices=[0],
        state_A="reactant", state_B="product", cutoff_nm=0.5)[0]
    phi_kj = COULOMB_CONSTANT_KJ_NM_PER_E2 * (0.5 / 0.4)  # only WAT
    assert pytest.approx(a0.mean_phi, abs=1e-6) == phi_kj / KJ_PER_KCAL


def test_lra_combines_two_ensembles_identity_case():
    """For a toy identity-swap (ΔE_r = +c in state A, −c in state B), LRA = 0
    and reorg = c. Constructed from two hand-filled ResidueContribution lists."""
    from evbopenmm.analysis.group_contributions import ResidueContribution

    def mk(c: float, name: str, state: str):
        # constant ΔE_r over 100 frames.
        arr = np.full(100, c)
        return ResidueContribution(
            residue_index=7,
            residue_name=name,
            chain_id="A",
            atom_indices=(10, 11, 12),
            delta_e_elec_kcal_mol=arr.copy(),
            delta_e_vdw_kcal_mol=np.zeros_like(arr),
        )

    # Identity SN2 geometry: ⟨ΔE⟩ at reactant = +c, at product = −c.
    A = [mk(+4.0, "WAT", "reactant")]
    B = [mk(-4.0, "WAT", "product")]

    result = lra_per_residue(A, B, apply_warshel_scaling=False)
    assert len(result) == 1
    r = result[0]
    assert pytest.approx(r.lra_elec, abs=1e-12) == 0.0
    assert pytest.approx(r.reorg_elec, abs=1e-12) == 4.0  # ⟨ΔE⟩_A − LRA = +4 − 0
    assert r.warshel_scaled is False


def test_warshel_scaling_applied_only_to_ionized_residues():
    """ARG/LYS/HIP/GLU/ASP get 0.5× on electrostatic. Others unchanged."""
    from evbopenmm.analysis.group_contributions import ResidueContribution

    def mk(idx: int, name: str, c: float):
        arr = np.full(10, c)
        return ResidueContribution(
            residue_index=idx, residue_name=name, chain_id="A",
            atom_indices=(idx,),
            delta_e_elec_kcal_mol=arr.copy(),
            delta_e_vdw_kcal_mol=np.zeros_like(arr),
        )

    A = [mk(1, "GLU", 2.0), mk(2, "WAT", 2.0)]
    B = [mk(1, "GLU", 2.0), mk(2, "WAT", 2.0)]
    result = lra_per_residue(A, B, apply_warshel_scaling=True)

    by_name = {r.residue_name: r for r in result}
    # GLU is ionized: LRA = 0.5*(2+2) = 2.0, then Warshel-scaled → 1.0
    assert pytest.approx(by_name["GLU"].lra_elec, abs=1e-9) == 1.0
    assert by_name["GLU"].warshel_scaled is True
    # WAT is not ionized: unchanged at 2.0
    assert pytest.approx(by_name["WAT"].lra_elec, abs=1e-9) == 2.0
    assert by_name["WAT"].warshel_scaled is False


def test_ionized_residue_list_matches_warshel_1997_convention():
    """Lock in the standard Warshel ionized-residue set."""
    assert IONIZED_RESIDUE_NAMES == frozenset({"ARG", "LYS", "HIP", "GLU", "ASP"})
    assert WARSHEL_SCALING == 0.5


def test_trajectory_averaging_gives_mean_over_frames():
    """ΔE_r in the output should be the mean over frames, not a sum."""
    qA = [+1.0, +1.0]
    qB = [0.0, +1.0]
    sigmas = [0.3, 0.3]
    epsilons = [0.1, 0.1]
    reactant_sys = _make_system_with_nb(2, charges=qA, sigmas_nm=sigmas, epsilons_kj=epsilons)
    product_sys = _make_system_with_nb(2, charges=qB, sigmas_nm=sigmas, epsilons_kj=epsilons)
    evb = _make_mock_evb_system(reactant_sys, product_sys)
    topo = _make_topology(2, ["SOL", "WAT"])

    # Two frames: r = 0.5 nm and r = 1.0 nm.
    positions = np.array([
        [[0, 0, 0], [0.5, 0, 0]],
        [[0, 0, 0], [1.0, 0, 0]],
    ])
    contribs = compute_per_residue_delta_e(
        evb, topo, positions, solute_atom_indices=[0],
    )
    c = contribs[0]
    # ΔE_elec per frame: k * q_res * Δq_Q / r = k * 1 * (-1) / r
    de1 = -COULOMB_CONSTANT_KJ_NM_PER_E2 / 0.5
    de2 = -COULOMB_CONSTANT_KJ_NM_PER_E2 / 1.0
    expected_mean = 0.5 * (de1 + de2) / KJ_PER_KCAL
    assert pytest.approx(c.mean_elec, abs=1e-6) == expected_mean
    assert c.delta_e_elec_kcal_mol.size == 2


def test_cutoff_zeroes_distant_pairs():
    """With cutoff applied, pairs beyond cutoff contribute 0."""
    qA = [+1.0, +1.0]
    qB = [0.0, +1.0]
    sigmas = [0.3, 0.3]
    epsilons = [0.1, 0.1]
    evb = _make_mock_evb_system(
        _make_system_with_nb(2, charges=qA, sigmas_nm=sigmas, epsilons_kj=epsilons),
        _make_system_with_nb(2, charges=qB, sigmas_nm=sigmas, epsilons_kj=epsilons),
    )
    topo = _make_topology(2, ["SOL", "WAT"])
    # Water at 2.0 nm; cutoff 1.0 nm should zero it.
    positions = np.array([[0, 0, 0], [2.0, 0, 0]])
    contribs = compute_per_residue_delta_e(
        evb, topo, positions, solute_atom_indices=[0], cutoff_nm=1.0,
    )
    assert contribs[0].mean_elec == 0.0
    assert contribs[0].mean_vdw == 0.0


def test_reaction_field_matches_analytical_barker_watts():
    """RF kernel Φ_a = k·q_env·(1/r + k_rf r² − c_rf) with conductor coeffs
    (k_rf = 1/2rc³, c_rf = 3/2rc). WAT at 0.4 nm inside a 0.5 nm cutoff; GLU at
    0.6 nm dropped."""
    qA = [+0.5, +0.5, -0.8]
    qB = [-0.3, +0.5, -0.8]
    sig = [0.30, 0.25, 0.28]
    eps = [0.5, 0.3, 0.4]
    evb = _make_mock_evb_system(
        _make_system_with_nb(3, charges=qA, sigmas_nm=sig, epsilons_kj=eps),
        _make_system_with_nb(3, charges=qB, sigmas_nm=sig, epsilons_kj=eps))
    topo = _make_topology(3, ["SOL", "WAT", "GLU"])
    positions = np.array([[0.0, 0.0, 0.0], [0.4, 0.0, 0.0], [0.0, 0.6, 0.0]])
    rc = 0.5
    a0 = compute_per_solute_atom_delta_e(
        evb, topo, positions, solute_atom_indices=[0],
        state_A="reactant", state_B="product",
        cutoff_nm=rc, reaction_field=True)[0]
    k_rf = 1.0 / (2.0 * rc ** 3)
    c_rf = 3.0 / (2.0 * rc)
    kernel = 1.0 / 0.4 + k_rf * 0.4 ** 2 - c_rf
    phi_kj = COULOMB_CONSTANT_KJ_NM_PER_E2 * 0.5 * kernel      # only WAT (GLU beyond cutoff)
    assert pytest.approx(a0.mean_phi, abs=1e-6) == phi_kj / KJ_PER_KCAL
    assert pytest.approx(a0.mean_elec, abs=1e-6) == (-0.8) * phi_kj / KJ_PER_KCAL


def test_reaction_field_kernel_vanishes_at_cutoff():
    """The Barker-Watts kernel is C0-continuous to zero at r=cutoff, so an
    environment atom sitting exactly at the cutoff contributes nothing."""
    qA = [+0.5, +0.5]
    qB = [-0.3, +0.5]
    evb = _make_mock_evb_system(
        _make_system_with_nb(2, charges=qA, sigmas_nm=[0.3, 0.25], epsilons_kj=[0.5, 0.3]),
        _make_system_with_nb(2, charges=qB, sigmas_nm=[0.3, 0.25], epsilons_kj=[0.5, 0.3]))
    topo = _make_topology(2, ["SOL", "WAT"])
    positions = np.array([[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]])  # WAT exactly at cutoff
    a0 = compute_per_solute_atom_delta_e(
        evb, topo, positions, solute_atom_indices=[0],
        state_A="reactant", state_B="product",
        cutoff_nm=0.5, reaction_field=True)[0]
    assert pytest.approx(a0.mean_phi, abs=1e-9) == 0.0


def test_reaction_field_is_cutoff_stable_for_net_charged_solute():
    """The whole point: a NET-charged solute's bare 1/r total oscillates with
    cutoff, but the RF total is stable. Build a shell of alternating env charges
    and check RF varies far less than bare across a cutoff sweep."""
    rng = np.random.default_rng(0)
    n_env = 60
    # solute: single +1 atom (net charge). env: random positions in a 2 nm box, net -1.
    env_pos = rng.uniform(-1.0, 1.0, size=(n_env, 3))
    env_q = rng.uniform(-1.0, 1.0, size=n_env)
    env_q -= (env_q.sum() + 1.0) / n_env       # make total system neutral-ish (solute +1)
    qA = [+1.0] + list(env_q)
    qB = [0.0] + list(env_q)                    # Δq on solute = -1
    sig = [0.3] * (n_env + 1); eps = [0.1] * (n_env + 1)
    evb = _make_mock_evb_system(
        _make_system_with_nb(n_env + 1, charges=qA, sigmas_nm=sig, epsilons_kj=eps),
        _make_system_with_nb(n_env + 1, charges=qB, sigmas_nm=sig, epsilons_kj=eps))
    topo = _make_topology(n_env + 1, ["SOL"] + ["WAT"] * n_env)
    positions = np.vstack([[0.0, 0.0, 0.0], env_pos])
    kw = dict(solute_atom_indices=[0], state_A="reactant", state_B="product")
    cuts = [0.6, 0.8, 1.0]
    bare = [compute_per_solute_atom_delta_e(evb, topo, positions, cutoff_nm=c, **kw)[0].mean_phi for c in cuts]
    rf = [compute_per_solute_atom_delta_e(evb, topo, positions, cutoff_nm=c, reaction_field=True, **kw)[0].mean_phi for c in cuts]
    assert np.ptp(rf) < np.ptp(bare)            # RF spread smaller than bare spread


def test_reaction_field_requires_cutoff():
    qA = [+0.5, +0.5]; qB = [-0.3, +0.5]
    evb = _make_mock_evb_system(
        _make_system_with_nb(2, charges=qA, sigmas_nm=[0.3, 0.25], epsilons_kj=[0.5, 0.3]),
        _make_system_with_nb(2, charges=qB, sigmas_nm=[0.3, 0.25], epsilons_kj=[0.5, 0.3]))
    topo = _make_topology(2, ["SOL", "WAT"])
    positions = np.array([[0.0, 0.0, 0.0], [0.4, 0.0, 0.0]])
    with pytest.raises(ValueError, match="reaction_field=True requires cutoff_nm"):
        compute_per_solute_atom_delta_e(
            evb, topo, positions, solute_atom_indices=[0], reaction_field=True)


def test_reaction_field_coeffs_conductor_and_finite():
    from evbopenmm.analysis.group_contributions import _reaction_field_coeffs
    rc = 0.5
    k_inf, c_inf = _reaction_field_coeffs(rc, math.inf)
    assert pytest.approx(k_inf, abs=1e-12) == 1.0 / (2.0 * rc ** 3)
    assert pytest.approx(c_inf, abs=1e-12) == 3.0 / (2.0 * rc)
    e = 78.0
    k_e, c_e = _reaction_field_coeffs(rc, e)
    assert pytest.approx(k_e, abs=1e-12) == (1.0 / rc ** 3) * (e - 1.0) / (2.0 * e + 1.0)
    assert pytest.approx(c_e, abs=1e-12) == (1.0 / rc) * (3.0 * e) / (2.0 * e + 1.0)
    # finite high dielectric approaches the conductor limit
    assert k_e < k_inf and abs(k_e - k_inf) / k_inf < 0.02
    with pytest.raises(ValueError, match="rf_dielectric must be"):
        _reaction_field_coeffs(rc, 0.5)


def test_summarize_lra_sorts_by_absolute_magnitude():
    from evbopenmm.analysis.group_contributions import LRAResult

    rs = [
        LRAResult(residue_index=1, residue_name="WAT", chain_id="A",
                  lra_elec=+2.0, lra_vdw=+0.1, reorg_elec=0.0, reorg_vdw=0.0,
                  warshel_scaled=False, n_frames_A=100, n_frames_B=100),
        LRAResult(residue_index=2, residue_name="GLU", chain_id="A",
                  lra_elec=-5.0, lra_vdw=+0.2, reorg_elec=0.0, reorg_vdw=0.0,
                  warshel_scaled=True, n_frames_A=100, n_frames_B=100),
        LRAResult(residue_index=3, residue_name="HOH", chain_id="A",
                  lra_elec=+0.1, lra_vdw=+0.0, reorg_elec=0.0, reorg_vdw=0.0,
                  warshel_scaled=False, n_frames_A=100, n_frames_B=100),
    ]
    out = summarize_lra(rs, top_n=3)
    # GLU (|LRA|=4.8) should appear before WAT (|LRA|=2.1) before HOH (|LRA|=0.1).
    glu_pos = out.find("GLU")
    wat_pos = out.find("WAT")
    hoh_pos = out.find("HOH")
    assert 0 < glu_pos < wat_pos < hoh_pos
    # Warshel marker present only on GLU's line.
    assert "*" in out.split("\n")[2]  # third line is GLU (header + header fmt + first row)
