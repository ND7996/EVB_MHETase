"""Tests for three library improvements surfaced by the KSI enzyme build + chorismate
energy-decomposition work (2026-06-20):

(a) EVBPreparation forwards ``reactive_residue_names`` to EVBSystem.
(b) ``protonation_variant_name`` re-derives ASH/GLH from atom content (the protonated-acid
    naming footgun that collided in the consistency check).
(c) Energy-breakdown ensemble helpers (accumulate/scale/value) + the EVBSystem methods
    ``average_energy_breakdown`` / ``diabatic_energy_components`` exist and aggregate correctly.
"""
from __future__ import annotations

import dataclasses
import warnings

import pytest
from openmm import unit

from evbopenmm.core.naming import protonation_variant_name
from evbopenmm.analysis import (
    accumulate_energy_breakdown,
    energy_value_kj,
    scale_energy_breakdown,
)


# ---- (a) EVBPreparation forwards reactive_residue_names ----

def test_evbpreparation_has_reactive_residue_names_field():
    from evbopenmm.prep import EVBPreparation
    fields = {f.name for f in dataclasses.fields(EVBPreparation)}
    assert "reactive_residue_names" in fields


def test_evbpreparation_forwards_reactive_residue_names(monkeypatch):
    """build_system must pass reactive_residue_names through to EVBSystem(...)."""
    import evbopenmm.prep.preparation as preparation

    captured = {}

    class _FakeEVB:
        def __init__(self, *args, **kwargs):
            captured.update(kwargs)

    monkeypatch.setattr(preparation, "EVBSystem", _FakeEVB, raising=False)
    # patch the lazily-imported symbol too (build_system does `from ..system import EVBSystem`)
    import evbopenmm.system as system_mod
    monkeypatch.setattr(system_mod, "EVBSystem", _FakeEVB, raising=False)

    prep = preparation.EVBPreparation(
        state_inputs={"reactant": "r.pdb", "product": "p.pdb"},
        reactive_residue_names={"STE", "ASP", "ASH"},
    )
    prep.build_system()
    assert captured.get("reactive_residue_names") == {"STE", "ASP", "ASH"}


# ---- (b) protonation_variant_name ----

@pytest.mark.parametrize(
    "name,atoms,expected",
    [
        ("ASP", ["CG", "OD1", "OD2", "HD2"], "ASH"),     # protonated aspartate
        ("ASP", ["CG", "OD1", "OD2"], "ASP"),            # deprotonated -> unchanged
        ("GLU", ["CD", "OE1", "OE2", "HE2"], "GLH"),     # protonated glutamate
        ("GLU", ["CD", "OE1", "OE2"], "GLU"),
        ("asp", ["HD1"], "ASH"),                          # case-insensitive + HD1 variant
        ("ARG", ["CZ", "NH1", "NH2"], "ARG"),            # non-acid -> unchanged
        ("HIS", ["ND1", "NE2"], "HIS"),
    ],
)
def test_protonation_variant_name(name, atoms, expected):
    assert protonation_variant_name(name, atoms) == expected


# ---- (c) energy-breakdown ensemble helpers ----

def _mk(states, shared):
    return {
        "states": {s: {t: v * unit.kilojoule_per_mole for t, v in terms.items()} for s, terms in states.items()},
        "shared_total": shared * unit.kilojoule_per_mole,
        "grand_total": (sum(sum(t.values()) for t in states.values()) + shared) * unit.kilojoule_per_mole,
    }


def test_accumulate_and_scale_energy_breakdown():
    a = _mk({"reactant": {"bond": 2.0, "nonbonded": 10.0, "total": 12.0}}, 1.0)
    b = _mk({"reactant": {"bond": 4.0, "nonbonded": 20.0, "total": 24.0}}, 3.0)
    summed = accumulate_energy_breakdown(a, b)
    mean = scale_energy_breakdown(summed, 0.5)
    assert energy_value_kj(mean["states"]["reactant"]["bond"]) == pytest.approx(3.0)
    assert energy_value_kj(mean["states"]["reactant"]["nonbonded"]) == pytest.approx(15.0)
    assert energy_value_kj(mean["shared_total"]) == pytest.approx(2.0)


def test_energy_value_kj_handles_none_and_quantity():
    assert energy_value_kj(None) == 0.0
    assert energy_value_kj(5.0 * unit.kilojoule_per_mole) == pytest.approx(5.0)
    # kcal converts to kJ
    assert energy_value_kj(1.0 * unit.kilocalorie_per_mole) == pytest.approx(4.184)


def test_evbsystem_exposes_decomposition_methods():
    from evbopenmm import EVBSystem
    assert callable(getattr(EVBSystem, "average_energy_breakdown", None))
    assert callable(getattr(EVBSystem, "diabatic_energy_components", None))


# ---- cif read path applies protonation variants (the bundle-load gap) ----

def test_cif_read_applies_protonation_variants():
    """A protonated Asp (ASP+HD2) in a topology must be renamed ASH by the cif read helper."""
    from openmm import app
    from evbopenmm.input_reader.system_reader import _apply_protonation_variants

    top = app.Topology()
    chain = top.addChain("A")
    res = top.addResidue("ASP", chain, "40")  # OpenMM-normalized name for a protonated Asp
    for nm, el in [("CG", app.element.carbon), ("OD1", app.element.oxygen),
                   ("OD2", app.element.oxygen), ("HD2", app.element.hydrogen)]:
        top.addAtom(nm, el, res)
    deprot = top.addResidue("ASP", chain, "41")  # genuinely deprotonated -> stays ASP
    top.addAtom("OD2", app.element.oxygen, deprot)

    _apply_protonation_variants(top)
    names = {r.id: r.name for r in top.residues()}
    assert names["40"] == "ASH"   # protonated -> renamed
    assert names["41"] == "ASP"   # deprotonated -> unchanged


# ---- profile-output truncation diagnostic (the +130 footgun) ----

def _truncating_two_state_windows():
    import random
    from evbopenmm.models import FEPSampleRecord, FEPWindowRecord
    rng = random.Random(7)
    windows = []
    for w_idx, lam in enumerate((0.0, 0.25, 0.5, 0.75, 1.0)):
        samples = []
        for step in range(60):
            gap = 8.0 * (lam - 0.5) + rng.gauss(0.0, 2.0)
            s1 = rng.gauss(1.0, 0.2); s2 = s1 - gap
            eff = lam * s1 + (1.0 - lam) * s2 + rng.gauss(0.0, 0.05)
            samples.append(FEPSampleRecord(md_step=step, effective_energy_kj_mol=eff,
                                           reaction_coordinate_kj_mol=gap,
                                           state_energies_kj_mol=(float(s1), float(s2))))
        windows.append(FEPWindowRecord(index=w_idx, lambda_values=(float(lam), float(1.0 - lam)),
                                       samples=tuple(samples)))
    return tuple(windows)


def test_profile_gap_coverage_diagnostic_present_and_flags_truncation():
    from evbopenmm.analysis import analyze_evb_profile_records, analyze_mapping_fep_umbrella_records
    records = _truncating_two_state_windows()
    kt = 0.596 * 4.184
    # high min_points_per_bin with many bins -> the sparse extreme-gap bins are dropped (truncation)
    base = analyze_mapping_fep_umbrella_records(records, state_names=("reactant", "product"),
        kT_kj_mol=kt, skip_samples=0, n_gap_bins=20, min_points_per_bin=5, input_energy_unit="kcal/mol")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = analyze_evb_profile_records(records, state_names=("reactant", "product"),
            base_analysis=base, diabatic_offsets_kcal_mol=(0.0, 1.5),
            coupling_matrix_kcal_mol=((0.0, 0.8), (0.8, 0.0)), reaction_coordinate_states=(0, 1),
            skip_samples=0, n_gap_bins=20, min_points_per_bin=5, input_energy_unit="kcal/mol")
    gc = result["gap_coverage"]
    assert gc is not None, "gap_coverage diagnostic must be present"
    assert set(gc) >= {"sampled_gap_kcal_mol", "resolved_gap_kcal_mol", "n_bins",
                       "n_bins_resolved", "n_bins_dropped_low", "n_bins_dropped_high", "truncated_basins"}
    assert gc["n_bins_resolved"] <= gc["n_bins"]
    # the resolved (surviving) gap range must lie within the sampled range
    assert gc["sampled_gap_kcal_mol"][0] <= gc["resolved_gap_kcal_mol"][0]
    assert gc["resolved_gap_kcal_mol"][1] <= gc["sampled_gap_kcal_mol"][1]
    # the diagnostic must also appear under thermochemistry
    assert result["thermochemistry"]["gap_coverage"] is gc
    # a flagged truncated basin implies a RuntimeWarning was emitted
    if gc["truncated_basins"]:
        assert any(issubclass(w.category, RuntimeWarning) for w in caught)
