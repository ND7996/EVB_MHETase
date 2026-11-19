"""Build the SN2 (Cl- + CH3Cl) EVB system for a given environment.

The reactive soft-pair on forming/breaking C-Cl pairs is now built in to
``EVBSystem.__init__`` automatically (parity-default behaviour); this module
just wires the SN2-specific atom mapping, ligand inputs, and ``ccl_cl.fep``
per-atom reactive soft-pair parameters into the constructor.

The script is the local-only smoke-test helper -- the cluster pipeline goes
via ``prepare_sn2_bundle.py`` + ``run_sn2_replica.py`` instead.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import openmm
from openmm import unit

from evbopenmm import EVBSystem
from evbopenmm.models import MorseBondParameter

Environment = Literal["gas", "aqueous"]

SN2_ATOM_MAPPING: dict[tuple[str, str, int, str], tuple[str, str, int, str]] = {
    ("reactant", "A", 1, "C1"): ("product", "B", 2, "C1"),
    ("reactant", "A", 1, "H1"): ("product", "B", 2, "H1"),
    ("reactant", "A", 1, "H2"): ("product", "B", 2, "H2"),
    ("reactant", "A", 1, "H3"): ("product", "B", 2, "H3"),
    ("reactant", "A", 1, "CL1"): ("product", "A", 1, "CL1"),
    ("reactant", "B", 2, "CL1"): ("product", "B", 2, "CL1"),
}

# reactive soft-pair per-atom-type parameters from Q6's ``ccl_cl.fep`` for the
# Cl- + CH3Cl system. Cited in system.py:1869-1872. Used as the validated
# baseline for the SN2 reactive C-Cl interaction.
SN2_SOFTPAIR_PARAMETERS: dict[str, tuple[float, float]] = {
    "C": (91.0, 2.5),
    "Cl": (90.0, 2.5),
}

# Morse parameters for the reactive C-Cl bond. QM-derived from a
# constrained-relaxed B3LYP/def2-TZVP scan of CH3Cl (atoms C1, H1, H2,
# H3, CL1; H-C-H angles + C-H bonds frozen at the reactant geometry to
# preserve the bond's intrinsic dissociation cost and avoid double-
# counting CH3 reorganisation that the EVB harmonic-angle layer
# already supplies). 25 scan points, r in [1.479, 4.350] A. Fit RMS
# residual: 0.70 kcal/mol.
#
# Provenance: scans/sn2_ccl/morse_results.json (constrained mode);
# pipeline: tools/adiabatic/morse/setup_sn2_morse_scans.py +
# qmbio.applications.morse_fit.fitter.
#
# Notes
# - D_e = 121 kcal/mol is the *diabatic* dissociation (closed-shell
#   singlet held throughout the scan), not the experimental adiabatic
#   ~84 kcal/mol (CH3* + Cl* radical-pair limit). Diabatic is what EVB
#   wants — V_1 represents "still bonded as state 1" everywhere.
# - constrained > relaxed by 15.6 kcal/mol on this fixture; the
#   relaxed value would double-count CH3 reorganisation.
SN2_MORSE_PARAMETERS = MorseBondParameter(
    r0_nm=0.180584,          # 1.806 A
    de_kj_mol=505.9274,      # 120.92 kcal/mol (diabatic dissociation)
    alpha_per_nm=13.6466,    # 1.365 1/A
)

SCAAS_SPHERE_RADIUS_ANGSTROM_DEFAULT = 25.0


def sn2_inputs_directory(repo_root: Path) -> Path:
    """Return the canonical in-repo SN2 input directory used by the walkthrough."""
    return (
        repo_root
        / "tutorials"
        / "scaas_mapping_fep"
        / "ch3cl_cl_evb_scaas_mapping_fep_walkthrough"
        / "inputs"
    )


@dataclass(frozen=True)
class BuildMetadata:
    environment: Environment
    sphere_radius_angstrom: float | None
    sphere_center_nm: tuple[float, float, float] | None
    solvent_molecule_count: int | None


def build_sn2_system(
    *,
    environment: Environment,
    repo_root: Path,
    parameterization_output: Path,
    sphere_radius_angstrom: float = SCAAS_SPHERE_RADIUS_ANGSTROM_DEFAULT,
    verbose: bool = False,
) -> tuple[EVBSystem, BuildMetadata]:
    """Return an ``EVBSystem`` configured for the SN2 study at ``environment``."""

    inputs = sn2_inputs_directory(repo_root)
    reactant_pdb = inputs / "pdb" / "CH3Cl_Cl-.pdb"
    product_pdb = inputs / "pdb" / "Cl-_CH3Cl.pdb"
    if not reactant_pdb.exists() or not product_pdb.exists():
        raise FileNotFoundError(
            f"SN2 PDBs not found under {inputs}. Expected CH3Cl_Cl-.pdb and Cl-_CH3Cl.pdb."
        )

    ligand_sdf_files = {
        "CCL": inputs / "mol" / "CH3Cl.sdf",
        "CL": inputs / "mol" / "Cl-.sdf",
    }
    ligand_charges = {"CCL": 0.0, "CL": -1.0}

    evb = EVBSystem(
        reactant=reactant_pdb,
        product=product_pdb,
        atom_mapping=SN2_ATOM_MAPPING,
        ligand_sdf_files=ligand_sdf_files,
        ligand_charges=ligand_charges,
        parameterization_output=parameterization_output,
        verbose=verbose,
        softpair_parameters_by_atom_type=SN2_SOFTPAIR_PARAMETERS,
        reactive_morse_parameters=SN2_MORSE_PARAMETERS,
    )

    if environment == "gas":
        return evb, BuildMetadata(
            environment=environment,
            sphere_radius_angstrom=None,
            sphere_center_nm=None,
            solvent_molecule_count=None,
        )

    if environment != "aqueous":
        raise ValueError(
            f"Unknown environment {environment!r}; expected 'gas' or 'aqueous'."
        )

    solvation = evb.solvate_scaas_sphere_states(
        solvent_radius_angstrom=sphere_radius_angstrom,
        reference_state="reactant",
        sphere_buffer_angstrom=2.0,
        neutralize=False,
        ionic_strength=None,
    )
    center_nm = tuple(float(x) for x in solvation["sphere_center_nm"])
    center_vec = openmm.Vec3(*center_nm) * unit.nanometer
    scaas = evb.enable_scaas(
        solvent_radius_angstrom=sphere_radius_angstrom,
        center=center_vec,
        polarisation=True,
        charge_correction=True,
        pol_update_steps=100,
        backend="cpp",
    )

    return evb, BuildMetadata(
        environment=environment,
        sphere_radius_angstrom=float(sphere_radius_angstrom),
        sphere_center_nm=center_nm,
        solvent_molecule_count=int(scaas["solvent_molecule_count"]),
    )
