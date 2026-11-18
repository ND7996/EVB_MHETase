"""Configuration for the CH3Cl + Cl- identity-SN2 gas-vs-PME EVB validation.

Single source of truth for the validation campaign so the gas and periodic-PME
arms can't silently drift. QM-derived numbers (Morse parameters, the gas-phase
profile that calibrates alpha/H12) come from the ORCA jobs set up under
/gpfs/projects/bsc72/mfloor/sn2_evb_qm (MN5 gp). Fields marked ``# TODO(QM)``
are placeholders until those land; ``load_qm_overrides`` patches them in from the
fitter JSON.

Reaction: Cl- + CH3Cl  ->  ClCH3 + Cl-  (symmetric identity SN2).
Knowns for the validation: dG_rxn = 0 by symmetry; experimental dG_dagger in
water ~ 26.5 kcal/mol (Albery-Kreevoy).
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Mapping, Sequence

REPO = Path(__file__).resolve().parents[2]
TUTORIAL = REPO / "tutorials/scaas_mapping_fep/ch3cl_cl_evb_scaas_mapping_fep_walkthrough"
INPUTS = TUTORIAL / "inputs"

# Atom mapping reactant->product (same convention as tools/probe_*.py).
ATOM_MAPPING: dict = {
    ("reactant", "A", 1, "C1"): ("product", "B", 2, "C1"),
    ("reactant", "A", 1, "H1"): ("product", "B", 2, "H1"),
    ("reactant", "A", 1, "H2"): ("product", "B", 2, "H2"),
    ("reactant", "A", 1, "H3"): ("product", "B", 2, "H3"),
    ("reactant", "A", 1, "CL1"): ("product", "A", 1, "CL1"),
    ("reactant", "B", 2, "CL1"): ("product", "B", 2, "CL1"),
}


@dataclass(frozen=True)
class MorseParams:
    """C-Cl reactive-bond Morse parameters (EVBOpenMM units).

    Values from the QM scan (MN5 gp job 41335592, B3LYP/def2-TZVP relaxed C-Cl
    scan of CH3Cl) fit by qmbio.morse_fit (rms 1.10 kcal/mol). See sn2_evb_qm/morse.json.
    """

    r0_nm: float = 0.18192        # 1.819 A
    de_kj_mol: float = 423.23     # 101.2 kcal/mol
    alpha_per_nm: float = 14.076  # 1.408 /A


@dataclass(frozen=True)
class EVBHamiltonian:
    """Diabatic shift and off-diagonal coupling, calibrated to the gas QM profile.

    For the symmetric identity SN2, alpha = 0 (degenerate diabatic minima) and a
    single constant H12 reproduces the gas barrier. The distance-dependent option
    A*exp(-mu*(r-r0)) (analysis.evb_distance_coupling_kj_mol) is available if a
    constant H12 cannot fit the gas profile.
    """

    alpha_kcal_mol: float = 0.0       # symmetric reaction -> 0 (QM well asymmetry 0.21 kcal/mol)
    hij_kcal_mol: float = 0.0         # CALIBRATE: tune so gas EVB barrier == GAS_QM_BARRIER_KCAL
    # Optional distance-dependent coupling (used only if hij_decay_per_nm != 0).
    hij_decay_per_nm: float = 0.0
    hij_reference_distance_nm: float = 0.0


# Gas-phase QM calibration targets (MN5 gp job 41335592, [Cl-CH3-Cl]- B3LYP/def2-TZVP).
GAS_QM_BARRIER_KCAL = 7.31     # central barrier above the ion-dipole well
GAS_QM_TS_DISTANCE_A = 2.40    # symmetric TS C-Cl distance
GAS_QM_WELL_ASYMMETRY_KCAL = 0.21  # ~0 -> identity reaction, alpha = 0


@dataclass(frozen=True)
class SamplingParams:
    lambda_start: float = 1.0
    lambda_end: float = 0.0
    lambda_step: float = -0.02            # 51 windows
    equilibration_steps: int = 20_000     # 20 ps/window at 1 fs (see phase-0 lesson)
    production_steps: int = 100_000       # 100 ps/window
    sample_interval: int = 10
    temperature_k: float = 300.0
    timestep_fs: float = 1.0
    friction_per_ps: float = 1.0
    reaction_coordinate_coefficients: tuple = (1.0, -1.0)
    n_replicas: int = 5                   # to the analyzer noise floor


@dataclass(frozen=True)
class SN2ValidationConfig:
    reactant_pdb: Path = INPUTS / "pdb/CH3Cl_Cl-.pdb"
    product_pdb: Path = INPUTS / "pdb/Cl-_CH3Cl.pdb"
    ligand_sdf_files: Mapping[str, Path] = field(
        default_factory=lambda: {
            "CCL": INPUTS / "mol/CH3Cl.sdf",
            "CL": INPUTS / "mol/Cl-.sdf",
        }
    )
    ligand_charges: Mapping[str, float] = field(
        default_factory=lambda: {"CCL": 0.0, "CL": -1.0}
    )
    parameterization_output: Path = TUTORIAL / "outputs/walkthrough_run/openff_cache"

    morse: MorseParams = field(default_factory=MorseParams)
    hamiltonian: EVBHamiltonian = field(default_factory=EVBHamiltonian)
    sampling: SamplingParams = field(default_factory=SamplingParams)

    # Periodic-PME cutoff and the box-size convergence series (paddings, nm).
    # The charged (-1) system has a box-size-dependent finite-size contribution to
    # dG_dagger (the TS charge distribution differs from reactant); converge it.
    pme_nonbonded_cutoff_nm: float = 1.0
    pme_box_paddings_nm: Sequence[float] = (1.2, 1.6, 2.0)
    neutralize: bool = True               # PME wants a net-neutral box

    # Modes to run. "gas" is the calibration anchor; "pme@<pad>" are the periodic arms.
    @property
    def modes(self) -> list[str]:
        return ["gas"] + [f"pme@{p:.1f}" for p in self.pme_box_paddings_nm]


def load_qm_overrides(config: SN2ValidationConfig, qm_json: Path) -> SN2ValidationConfig:
    """Patch Morse (and optionally H12) from a qmbio morse_fit fitter JSON payload.

    Expects the ``as_evb_payload()`` shape: {r0_nm, de_kj_mol, alpha_per_nm}.
    H12 calibration from the gas profile is a separate step (see analyze.calibrate).
    """
    payload = json.loads(Path(qm_json).read_text())
    # qmbio morse_fit emits {"recommended": {"evb_morse_bond_parameter": {...}}};
    # also accept a bare {r0_nm, de_kj_mol, alpha_per_nm} dict.
    bond = payload.get("recommended", {}).get("evb_morse_bond_parameter", payload)
    morse = MorseParams(
        r0_nm=float(bond["r0_nm"]),
        de_kj_mol=float(bond["de_kj_mol"]),
        alpha_per_nm=float(bond["alpha_per_nm"]),
    )
    return replace(config, morse=morse)


DEFAULT = SN2ValidationConfig()
