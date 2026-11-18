"""Build the SN2 EVBSystem in gas or periodic-PME mode from one config.

One source of truth for both arms of the validation so they can only differ by
the boundary condition. Build order mirrors the EVBSystem auto-build sequence
(vdw -> bonded -> Morse -> reactive soft-pair) plus the state-dependent 1-3 patch,
applied explicitly *after* solvation so the periodic rebuild can't drop the
reactive forces.

NOTE (verify on the OpenFF env): the exact post-solvation reactive-rebuild
interaction is only exercised here on the full SN2 system (needs OpenFF, so MN5
or a local OpenFF env). Rung 1 (gas regression vs the A6 result) is the gate that
confirms this build reproduces the validated gas-phase profile before trusting
the PME arm.
"""

from __future__ import annotations

import sys
from pathlib import Path

from openmm import unit

from config import ATOM_MAPPING, SN2ValidationConfig

REPO = Path(__file__).resolve().parents[2]
if str(REPO / "src") not in sys.path:
    sys.path.insert(0, str(REPO / "src"))

from evbopenmm import EVBSystem  # noqa: E402
from evbopenmm.models import MorseBondParameter  # noqa: E402


def _new_system(config: SN2ValidationConfig) -> EVBSystem:
    return EVBSystem(
        reactant=config.reactant_pdb,
        product=config.product_pdb,
        atom_mapping=dict(ATOM_MAPPING),
        ligand_sdf_files=dict(config.ligand_sdf_files),
        ligand_charges=dict(config.ligand_charges),
        parameterization_output=config.parameterization_output,
        reactive_morse_parameters=MorseBondParameter(
            r0_nm=config.morse.r0_nm,
            de_kj_mol=config.morse.de_kj_mol,
            alpha_per_nm=config.morse.alpha_per_nm,
        ),
        auto_build_forces=False,  # build explicitly, post-solvation
        verbose=False,
    )


def _finish_forces(evb: EVBSystem, config: SN2ValidationConfig, *, mm_cutoff_nm: float) -> None:
    """Apply the full force surface in the canonical order."""
    evb.add_vdw_forces(mm_cutoff_distance=mm_cutoff_nm, qm_cutoff_distance=mm_cutoff_nm)
    evb.add_bond_forces()
    evb.add_angle_forces()
    evb.add_torsion_forces()
    morse = MorseBondParameter(
        r0_nm=config.morse.r0_nm,
        de_kj_mol=config.morse.de_kj_mol,
        alpha_per_nm=config.morse.alpha_per_nm,
    )
    evb.replace_reactive_bonds_with_morse(morse)
    evb.add_reactive_softpair_vdw_forces()
    # Reactive SN2 changes 1-2/1-3 topology between diabats; restore per state.
    evb.add_state_dependent_onethree_exclusion_patches()


def build_gas(config: SN2ValidationConfig) -> EVBSystem:
    """Gas-phase (non-periodic) EVB system — the alpha/H12 calibration anchor."""
    evb = _new_system(config)
    # Large cutoff is harmless for a 6-atom solute; keeps all interactions.
    _finish_forces(evb, config, mm_cutoff_nm=2.0)
    return evb


def build_pme(config: SN2ValidationConfig, *, padding_nm: float) -> EVBSystem:
    """Periodic-PME EVB system at a given solvent padding (box-size series)."""
    evb = _new_system(config)
    evb.solvate_periodic_box_states(
        padding=padding_nm * unit.nanometer,
        neutralize=config.neutralize,
        nonbonded_cutoff=config.pme_nonbonded_cutoff_nm,
        rebuild_forces=False,            # we build explicitly below
    )
    _finish_forces(evb, config, mm_cutoff_nm=config.pme_nonbonded_cutoff_nm)
    return evb


def build_for_mode(config: SN2ValidationConfig, mode: str) -> EVBSystem:
    """Dispatch: 'gas' or 'pme@<padding>'."""
    if mode == "gas":
        return build_gas(config)
    if mode.startswith("pme@"):
        padding = float(mode.split("@", 1)[1])
        return build_pme(config, padding_nm=padding)
    raise ValueError(f"Unknown mode {mode!r}; expected 'gas' or 'pme@<padding>'.")
