"""Pre-parameterize the SN2 system once and write PreparedBundles for the
two environments (gas and aqueous).

This is the **build-once-locally** step of the SN2 pipeline. It must run in an
environment that has openff-toolkit + rdkit + openmmforcefields available
(EVBOpenMM's ``[openff]`` optional-dependency group). The bundles it writes
are then shipped to MN5 where the cluster-side jobs load them via
``EVBSystem.from_prepared_bundle`` — at which point only OpenMM (and
``evbopenmm`` itself) is required, **no openff stack**.

Two bundles are produced because solvation requires the openff residue
templates for the solute, so we must run it locally:

- ``<output-dir>/gas/parameter_bundle.json`` — bare reactant + product, no
  solvent. Used directly for gas-phase replicas.
- ``<output-dir>/aqueous/parameter_bundle.json`` — solute pre-solvated in a
  SCAAS sphere of the protocol radius (25 Å by default). A sidecar
  ``aqueous/scaas_metadata.json`` records the sphere center so cluster-side
  ``enable_scaas`` can be called with the same geometry.

The reactive soft-pair on forming/breaking C-Cl pairs is part of the
default ``EVBSystem.__init__`` build (parity-validated against Q6); the
SN2-specific ``ccl_cl.fep`` per-atom values are passed through via
``softpair_parameters_by_atom_type``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import openmm
from openmm import unit

REPO_ROOT = Path(__file__).resolve().parents[2]
SRC = REPO_ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from evbopenmm.prep import EVBPreparation  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_sn2_system import (  # noqa: E402
    SCAAS_SPHERE_RADIUS_ANGSTROM_DEFAULT,
    SN2_ATOM_MAPPING,
    SN2_MORSE_PARAMETERS,
    SN2_SOFTPAIR_PARAMETERS,
    sn2_inputs_directory,
)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--output-dir",
        type=Path,
        required=True,
        help="Parent directory; gas/ and aqueous/ bundle subdirs are written under it.",
    )
    p.add_argument(
        "--sphere-radius-angstrom",
        type=float,
        default=SCAAS_SPHERE_RADIUS_ANGSTROM_DEFAULT,
        help="SCAAS sphere radius for the aqueous bundle (protocol default: 25 Å).",
    )
    p.add_argument(
        "--smirnoff-forcefield",
        default="openff-2.2.0.offxml",
    )
    p.add_argument("--charge-method", default="am1bcc")
    p.add_argument("--verbose", action="store_true")
    p.add_argument(
        "--skip-gas",
        action="store_true",
        help="Skip building the gas bundle (e.g. if it's already up-to-date).",
    )
    p.add_argument(
        "--skip-aqueous",
        action="store_true",
        help="Skip building the aqueous (SCAAS sphere) bundle.",
    )
    p.add_argument(
        "--skip-periodic",
        action="store_true",
        help="Skip building the periodic (PME) bundle(s).",
    )
    p.add_argument(
        "--pme-paddings-nm",
        type=float,
        nargs="+",
        default=[1.2, 1.6, 2.0],
        help="Solvent paddings (nm) for the periodic box-size series; one bundle each.",
    )
    p.add_argument(
        "--pme-cutoff-nm",
        type=float,
        default=1.0,
        help="Real-space nonbonded cutoff for the periodic/PME bundles (PME handles long range).",
    )
    return p.parse_args()


def _make_prep(
    args: argparse.Namespace,
    parameterization_cache: Path,
    *,
    auto_build_forces: bool = True,
) -> EVBPreparation:
    inputs = sn2_inputs_directory(REPO_ROOT)
    state_inputs = {
        "reactant": inputs / "pdb" / "CH3Cl_Cl-.pdb",
        "product": inputs / "pdb" / "Cl-_CH3Cl.pdb",
    }
    ligand_sdf_files = {
        "CCL": inputs / "mol" / "CH3Cl.sdf",
        "CL": inputs / "mol" / "Cl-.sdf",
    }
    ligand_charges = {"CCL": 0.0, "CL": -1.0}

    return EVBPreparation(
        state_inputs=state_inputs,
        atom_mapping=SN2_ATOM_MAPPING,
        ligand_charges=ligand_charges,
        ligand_sdf_files=ligand_sdf_files,
        smirnoff_forcefield=args.smirnoff_forcefield,
        charge_method=args.charge_method,
        parameterization_output=parameterization_cache,
        verbose=args.verbose,
        auto_build_forces=auto_build_forces,
        softpair_parameters_by_atom_type=SN2_SOFTPAIR_PARAMETERS,
        reactive_morse_parameters=SN2_MORSE_PARAMETERS,
    )


def _build_gas_bundle(args: argparse.Namespace, output_dir: Path) -> None:
    parameterization_cache = output_dir / "openff_cache"
    parameterization_cache.mkdir(parents=True, exist_ok=True)
    prep = _make_prep(args, parameterization_cache)
    _, bundle = prep.prepare(output_directory=output_dir, write_bundle_json=True)
    print(f"[sn2.prepare] gas bundle written: {output_dir / 'parameter_bundle.json'}")
    for entry in bundle.prepared_states:
        print(f"  state '{entry.state_name}' -> {entry.system_xml_path}")


def _complete_atom_mapping(evb_system, base_mapping: dict) -> dict:
    """Extend ``base_mapping`` with identity entries for every solvent atom.

    Why: the user-supplied SN2 mapping only covers the reactive solute atoms,
    but ``EVBSystem.__init__`` (called via ``from_prepared_bundle``) requires
    *every* topology atom to appear in the mapping. After solvation we have
    waters in the topology; we paper this over with state_a-atom -> same-name
    state_b-atom identity entries (solvation propagates identical waters to
    each state, so the names line up).
    """
    state_names = evb_system.state_names
    if len(state_names) != 2:
        raise NotImplementedError(
            "Atom-mapping completion currently assumes a 2-state EVB system."
        )
    state_a, state_b = state_names
    complete = dict(base_mapping)
    topo_a = evb_system._modellers[state_a].topology
    for atom in topo_a.atoms():
        residue = atom.residue
        chain = residue.chain
        ref_a = (state_a, chain.id, int(residue.id), atom.name)
        if ref_a in complete:
            continue
        complete[ref_a] = (state_b, chain.id, int(residue.id), atom.name)
    return complete


def _build_aqueous_bundle(
    args: argparse.Namespace,
    output_dir: Path,
    sphere_radius_angstrom: float,
) -> None:
    parameterization_cache = output_dir / "openff_cache"
    parameterization_cache.mkdir(parents=True, exist_ok=True)
    prep = _make_prep(args, parameterization_cache)
    evb_system = prep.build_system()
    solvation = evb_system.solvate_scaas_sphere_states(
        solvent_radius_angstrom=sphere_radius_angstrom,
        reference_state="reactant",
        sphere_buffer_angstrom=2.0,
        neutralize=False,
        ionic_strength=None,
    )
    sphere_center_nm = tuple(float(x) for x in solvation["sphere_center_nm"])

    prep.atom_mapping = _complete_atom_mapping(evb_system, dict(SN2_ATOM_MAPPING))

    # Capture the post-solvation per-state systems via the same serializer the
    # prepare() shortcut uses.
    bundle = prep.serialize(evb_system, output_directory=output_dir, write_bundle_json=True)

    metadata_path = output_dir / "scaas_metadata.json"
    # ``solvate_scaas_sphere_states`` reports the count under
    # ``added_residue_count_reference`` (number of solvent residues added to
    # the reference state). ``enable_scaas`` later returns the same number as
    # ``solvent_molecule_count``; we mirror that name in the sidecar so callers
    # see one consistent key across prep + runtime.
    metadata_path.write_text(
        json.dumps(
            {
                "sphere_radius_angstrom": float(sphere_radius_angstrom),
                "sphere_center_nm": list(sphere_center_nm),
                "reference_state": "reactant",
                "solvent_molecule_count": int(solvation.get("added_residue_count_reference", 0)),
            },
            indent=2,
            sort_keys=True,
        )
    )
    print(f"[sn2.prepare] aqueous bundle written: {output_dir / 'parameter_bundle.json'}")
    print(f"[sn2.prepare] sphere center (nm): {sphere_center_nm}")
    print(f"[sn2.prepare] scaas metadata: {metadata_path}")
    for entry in bundle.prepared_states:
        print(f"  state '{entry.state_name}' -> {entry.system_xml_path}")


def _build_periodic_bundle(
    args: argparse.Namespace,
    output_dir: Path,
    *,
    padding_nm: float,
    cutoff_nm: float,
) -> None:
    """Periodic (PME) aqueous bundle at a given solvent padding.

    Built with ``auto_build_forces=False`` so that the cluster-side loader does
    NOT auto-build CutoffNonPeriodic forces; ``run_sn2_replica.py --environment
    periodic`` instead sets periodic mode, stamps the box, and builds the PME
    force surface. The ``pme_metadata.json`` sidecar carries the box vectors and
    cutoff so the runtime needs no OpenFF.
    """
    parameterization_cache = output_dir / "openff_cache"
    parameterization_cache.mkdir(parents=True, exist_ok=True)
    prep = _make_prep(args, parameterization_cache, auto_build_forces=False)
    evb_system = prep.build_system()
    solvation = evb_system.solvate_periodic_box_states(
        padding=padding_nm * unit.nanometer,
        neutralize=True,
        nonbonded_cutoff=cutoff_nm,
        rebuild_forces=False,
    )

    prep.atom_mapping = _complete_atom_mapping(evb_system, dict(SN2_ATOM_MAPPING))
    bundle = prep.serialize(evb_system, output_directory=output_dir, write_bundle_json=True)

    ref_state = evb_system._evb_system_source_state
    box = evb_system._states[ref_state].topology.getPeriodicBoxVectors()
    box_nm = [[float(box[i][j].value_in_unit(unit.nanometer)) for j in range(3)] for i in range(3)]

    metadata_path = output_dir / "pme_metadata.json"
    metadata_path.write_text(
        json.dumps(
            {
                "electrostatics_mode": solvation.get("electrostatics_mode", "per_state"),
                "ewald_error_tolerance": float(solvation.get("ewald_error_tolerance", 5e-4)),
                "nonbonded_cutoff_nm": float(cutoff_nm),
                "padding_nm": float(padding_nm),
                "box_vectors_nm": box_nm,
                "net_charge_e": float(solvation.get("net_charge_e", 0.0)),
                "reference_state": ref_state,
            },
            indent=2,
            sort_keys=True,
        )
    )
    print(f"[sn2.prepare] periodic bundle written: {output_dir / 'parameter_bundle.json'}")
    print(f"[sn2.prepare] box (nm diag): {[round(box_nm[i][i], 2) for i in range(3)]}  cutoff={cutoff_nm} nm")
    print(f"[sn2.prepare] pme metadata: {metadata_path}")
    for entry in bundle.prepared_states:
        print(f"  state '{entry.state_name}' -> {entry.system_xml_path}")


def main() -> None:
    args = parse_args()
    output_root = args.output_dir.resolve()
    output_root.mkdir(parents=True, exist_ok=True)

    if not args.skip_gas:
        _build_gas_bundle(args, output_root / "gas")
    if not args.skip_aqueous:
        _build_aqueous_bundle(args, output_root / "aqueous", args.sphere_radius_angstrom)
    if not args.skip_periodic:
        for padding in args.pme_paddings_nm:
            sub = output_root / f"periodic_pad{padding:.1f}"
            _build_periodic_bundle(args, sub, padding_nm=padding, cutoff_nm=args.pme_cutoff_nm)


if __name__ == "__main__":
    main()
