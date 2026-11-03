"""Explicit, no-sampling EVBOpenMM builder for the MHETase R/P endpoint model.

This module is an input adapter, not a runnable workflow manifest. Importing it
does not load structures, construct a System, evaluate energies, create a
Context, or run dynamics. Call ``build_mhetase_evb`` only after the P-state XML,
state-system audits, and fitted EVB parameters are available.
"""

from __future__ import annotations

import math
import json
from pathlib import Path
from typing import Mapping

if __package__:
    from .mhetase_reactive_pair_override import (
        DEFAULT_MAPPING_PATH,
        DEFAULT_QM_REGION_PATH,
        MHETaseEVBSystem,
        load_candidate_qm_region,
        load_full_atom_mapping,
    )
else:  # support direct invocation from this input folder
    from mhetase_reactive_pair_override import (
        DEFAULT_MAPPING_PATH,
        DEFAULT_QM_REGION_PATH,
        MHETaseEVBSystem,
        load_candidate_qm_region,
        load_full_atom_mapping,
    )

AtomReference = tuple[str, str, int, str]
ReactivePair = tuple[AtomReference, AtomReference]

EXPECTED_REACTIVE_PAIRS: tuple[ReactivePair, ...] = (
    (("R", "1", 183, "C1"), ("R", "1", 183, "O1")),
    (("R", "1", 20616, "O"), ("R", "1", 20616, "H2")),
    (("R", "1", 183, "C1"), ("R", "1", 20616, "O")),
    (("R", "1", 183, "O1"), ("R", "1", 20616, "H2")),
)


def load_fitted_parameter_record(path: str | Path) -> dict:
    """Load a completed, reviewed EVB parameter record; reject template/null values.

    The JSON record carries provenance and validation metadata alongside values.
    Its ``validation.status`` must be explicitly set to ``reviewed_validated``;
    this gate prevents an unfilled template or unreviewed pilot values from being
    passed accidentally. The record is an auditable assertion, not an automated
    scientific validation of the calculations it cites.
    """
    from evbopenmm.models import MorseBondParameter

    record_path = Path(path)
    record = json.loads(record_path.read_text(encoding="utf-8"))
    if record.get("schema") != "mhetase_evb_parameter_record_v1":
        raise ValueError("Unsupported or missing MHETase EVB parameter-record schema.")
    validation = record.get("validation", {})
    if validation.get("status") != "reviewed_validated":
        raise ValueError("Parameter record is not marked reviewed_validated; no EVB scaffold built.")
    if not validation.get("reviewed_by") or not validation.get("reference_data_ids"):
        raise ValueError("Record validation must name reviewer(s) and reference-data identifiers.")
    reference_ids = set(validation["reference_data_ids"])
    if validation.get("status") == "reviewed_validated":
        path_check = validation.get("mechanism_path_validation", {})
        required_observables = {
            "water_O_to_mobile_H",
            "His_NE2_to_mobile_H",
            "Ser_O_to_mobile_H",
            "C1_to_attacking_oxygen",
            "C1_to_leaving_oxygen",
            "C1_to_persistent_O2",
        }
        if path_check.get("status") != "reviewed_pass_two_state":
            raise ValueError(
                "A reviewed EVB record must pass the mapped His-relay/C1-O2 path check "
                "before it can be marked reviewed_validated."
            )
        if not path_check.get("path_energy_or_trajectory_files") or not path_check.get("reviewed_by"):
            raise ValueError("Path validation must cite method-matched path/energy evidence and reviewer(s).")
        if not path_check.get("acceptance_criteria") or not required_observables.issubset(
            set(path_check.get("verified_observables", []))
        ):
            raise ValueError("Path validation must document criteria and all six required observables.")
        if path_check.get("two_state_model_decision") != "two_state_supported":
            raise ValueError("The reviewed path evidence must explicitly support the two-state model.")
    required_validation = (
        "barrier_kcal_mol",
        "reaction_free_energy_kcal_mol",
        "uncertainty_method",
        "mechanism_fidelity_check",
        "parameter_sensitivity_check",
        "review_notes",
    )
    if any(validation.get(key) in (None, "", []) for key in required_validation):
        raise ValueError("Reviewed validation record must document profile, uncertainty, mechanism, and sensitivity checks.")
    for key in ("barrier_kcal_mol", "reaction_free_energy_kcal_mol"):
        if not math.isfinite(float(validation[key])):
            raise ValueError(f"Validation field {key} must be a finite number.")
    provenance = record.get("provenance", {})
    required_provenance = (
        "parameterization_route",
        "qm_method_and_basis_or_qmmm_model",
        "geometry_and_environment",
        "software_and_version",
        "fit_protocol",
    )
    missing_provenance = [key for key in required_provenance if not provenance.get(key)]
    if missing_provenance or not provenance.get("reference_data_files"):
        raise ValueError(
            "Record provenance is incomplete; missing fields/files: "
            f"{missing_provenance!r}"
        )

    raw_morse = record.get("reactive_morse_parameters")
    if not isinstance(raw_morse, list) or len(raw_morse) != len(EXPECTED_REACTIVE_PAIRS):
        raise ValueError("Record must provide exactly four per-pair Morse parameter entries.")
    morse_parameters = {}
    for entry in raw_morse:
        refs = entry.get("pair_R_references") if isinstance(entry, dict) else None
        if not isinstance(refs, list) or len(refs) != 2:
            raise ValueError(f"Invalid reactive pair entry: {entry!r}")
        if any(not isinstance(ref, list) or len(ref) != 4 for ref in refs):
            raise ValueError(f"Each reactive atom reference must have four fields: {entry!r}")
        pair = tuple((ref[0], str(ref[1]), int(ref[2]), str(ref[3])) for ref in refs)
        values = entry.get("parameters", {})
        if not entry.get("fit_reference_id"):
            raise ValueError(f"Morse entry lacks its fit-reference identifier: {entry!r}")
        if entry["fit_reference_id"] not in reference_ids:
            raise ValueError(f"Morse fit reference is not listed in validation.reference_data_ids: {entry!r}")
        raw_values = (values.get("r0_nm"), values.get("de_kj_mol"), values.get("alpha_per_nm"))
        if not all(value is not None and math.isfinite(float(value)) and float(value) > 0.0 for value in raw_values):
            raise ValueError(f"Morse parameters must be finite positive values: {entry!r}")
        parameter = MorseBondParameter(
            r0_nm=float(values["r0_nm"]),
            de_kj_mol=float(values["de_kj_mol"]),
            alpha_per_nm=float(values["alpha_per_nm"]),
        )
        morse_parameters[pair] = parameter
    if set(morse_parameters) != set(EXPECTED_REACTIVE_PAIRS):
        raise ValueError("Morse record keys do not match the four audited MHETase reactive pairs.")

    softpair_record = record.get("soft_pair_parameters", {})
    if softpair_record.get("units") != {
        "C": "kcal mol-1 atom-1",
        "a": "angstrom-1 atom-1",
    }:
        raise ValueError("Soft-pair values must declare EVBOpenMM per-atom C/a units.")
    raw_softpair = softpair_record.get("by_element", {})
    if set(raw_softpair) != {"C", "O", "H"}:
        raise ValueError("Soft-pair record must contain C, O, and H entries.")
    softpair_parameters = {}
    for element, values in raw_softpair.items():
        pair = (float(values["C"]), float(values["a"]))
        if not all(math.isfinite(value) and value > 0.0 for value in pair):
            raise ValueError(f"Soft-pair values for {element} must be finite and positive.")
        softpair_parameters[element] = pair
    cutoff = record.get("nonbonded_cutoffs_nm", {})
    mm_cutoff = float(cutoff["mm"])
    qm_cutoff = float(cutoff["qm"])
    if not all(math.isfinite(value) and value > 0.0 for value in (mm_cutoff, qm_cutoff)):
        raise ValueError("Both nonbonded cutoffs must be finite positive distances in nm.")
    return {
        "reactive_morse_parameters": morse_parameters,
        "soft_pair_parameters_by_atom_type": softpair_parameters,
        "mm_cutoff_distance_nm": mm_cutoff,
        "qm_cutoff_distance_nm": qm_cutoff,
        "provenance": record.get("provenance", {}),
        "validation": validation,
        "hamiltonian_calibration": record.get("hamiltonian_calibration", {}),
    }


def _load_openmm_system(xml_path: str | Path):
    """Deserialize a previously audited OpenMM System XML; perform no parameterization."""
    import openmm

    path = Path(xml_path)
    if not path.is_file():
        raise FileNotFoundError(f"OpenMM System XML does not exist: {path}")
    return openmm.XmlSerializer.deserialize(path.read_text(encoding="utf-8"))


def _topology_reference_indices(pdb_path: str | Path, state_name: str) -> dict[AtomReference, int]:
    """Map full atom references to particle indices in one endpoint PDB."""
    from openmm import app

    pdb = app.PDBFile(str(pdb_path))
    result: dict[AtomReference, int] = {}
    for atom in pdb.topology.atoms():
        ref = (state_name, str(atom.residue.chain.id), int(atom.residue.id), str(atom.name).strip())
        if ref in result:
            raise ValueError(f"Duplicate atom reference in {state_name} PDB: {ref!r}")
        result[ref] = int(atom.index)
    return result


def build_mhetase_evb(
    *,
    r_pdb: str | Path,
    p_pdb: str | Path,
    r_system_xml: str | Path,
    p_system_xml: str | Path,
    reactive_morse_parameters: Mapping[ReactivePair, object],
    soft_pair_parameters_by_atom_type: Mapping[str, tuple[float, float]],
    mm_cutoff_distance_nm: float,
    qm_cutoff_distance_nm: float,
    output_system_xml: str | Path | None = None,
    mapping_path: str | Path = DEFAULT_MAPPING_PATH,
    qm_region_path: str | Path = DEFAULT_QM_REGION_PATH,
):
    """Build the two-state EVB force scaffold from audited R/P inputs.

    ``reactive_morse_parameters`` must contain one fitted EVBOpenMM
    ``MorseBondParameter`` for each of the four canonical R/P bond changes.
    ``soft_pair_parameters_by_atom_type`` must contain selected, validated C,
    O, and H parameters in EVBOpenMM's expected units. Neither is assigned a
    tutorial or paper-barrier-derived default here.

    The function constructs forces in memory and can serialize the resulting
    EVB System when ``output_system_xml`` is supplied. It deliberately does
    not create an OpenMM Context, minimize, evaluate an energy, or launch
    dynamics.
    """
    from evbopenmm.models import MorseBondParameter
    from evbopenmm.forces import promote_reactive_constraints_to_bonds

    for label, path in (
        ("R PDB", r_pdb),
        ("P PDB", p_pdb),
        ("R System XML", r_system_xml),
        ("P System XML", p_system_xml),
    ):
        if not Path(path).is_file():
            raise FileNotFoundError(f"{label} input does not exist: {path}")

    if not isinstance(reactive_morse_parameters, Mapping) or len(reactive_morse_parameters) != 4:
        raise ValueError("Supply exactly four fitted reactive Morse parameter entries.")
    if any(not isinstance(value, MorseBondParameter) for value in reactive_morse_parameters.values()):
        raise TypeError("Every reactive Morse value must be an evbopenmm.models.MorseBondParameter.")
    if set(soft_pair_parameters_by_atom_type) != {"C", "O", "H"}:
        raise ValueError("Supply explicit soft-pair parameters for exactly C, O, and H.")
    for element, pair in soft_pair_parameters_by_atom_type.items():
        if len(pair) != 2 or not all(math.isfinite(float(value)) and float(value) > 0.0 for value in pair):
            raise ValueError(f"Soft-pair parameters for {element} must be two positive values.")
    if not all(
        math.isfinite(float(value)) and float(value) > 0.0
        for value in (mm_cutoff_distance_nm, qm_cutoff_distance_nm)
    ):
        raise ValueError("Both OpenMM nonbonded cutoffs must be explicit positive distances in nm.")

    for pair, parameter in reactive_morse_parameters.items():
        if not isinstance(pair, tuple) or len(pair) != 2:
            raise TypeError("Each Morse mapping key must be a pair of full atom references.")
        morse_values = (parameter.r0_nm, parameter.de_kj_mol, parameter.alpha_per_nm)
        if not all(math.isfinite(float(value)) and float(value) > 0.0 for value in morse_values):
            raise ValueError(f"Morse values for {pair!r} must be finite and positive.")

    state_systems = {
        "R": _load_openmm_system(r_system_xml),
        "P": _load_openmm_system(p_system_xml),
    }
    mapping = load_full_atom_mapping(mapping_path)
    # EVBOpenMM detects changing bonds from harmonic bond-force terms. Promote
    # only mapped reaction pairs that may have been encoded as HBonds constraints
    # before constructing EVBSystem; constrained X-H pairs would otherwise vanish
    # from reactive-bond detection and the Morse replacement.
    state_pdbs = {"R": Path(r_pdb), "P": Path(p_pdb)}
    state_refs = {
        label: _topology_reference_indices(path, label)
        for label, path in state_pdbs.items()
    }
    reactive_index_pairs: dict[str, list[tuple[int, int]]] = {"R": [], "P": []}
    for r_pair in EXPECTED_REACTIVE_PAIRS:
        p_pair = tuple(mapping[ref] for ref in r_pair)
        for state_name, pair_refs in (("R", r_pair), ("P", p_pair)):
            try:
                reactive_index_pairs[state_name].append(
                    tuple(state_refs[state_name][ref] for ref in pair_refs)
                )
            except KeyError as exc:
                raise ValueError(
                    f"Reactive atom reference is absent from {state_name} PDB: {exc.args[0]!r}"
                ) from exc
    for state_name, system in state_systems.items():
        promote_reactive_constraints_to_bonds(system, reactive_index_pairs[state_name])

    evb = MHETaseEVBSystem(
        {"R": str(r_pdb), "P": str(p_pdb)},
        force_field="amber14",
        atom_mapping=mapping,
        prebuilt_state_systems=state_systems,
        evb_initial_state="R",
        reactive_residue_names={"SMT", "TPA", "SER"},
        auto_build_forces=False,
    )

    # EVBOpenMM trusts prebuilt Systems beyond particle/mass checks. Require
    # the explicit force-field topology/exclusion audit before force assembly.
    evb.validate_diabat_topology(raise_on_error=True)

    # EVBSystem seeds all mapped atoms into the QM partition. Replace that set
    # immediately with the explicitly reviewed 38-atom mask candidate.
    evb.set_qm_atoms(load_candidate_qm_region(qm_region_path))

    detected_pairs = evb.get_forming_breaking_bond_pairs()
    if len(detected_pairs) != 4:
        raise RuntimeError(f"Expected four chemical endpoint pairs; detected {len(detected_pairs)}.")
    normalized_parameters = {
        evb._normalize_reactive_pair(pair): value
        for pair, value in reactive_morse_parameters.items()
    }
    if set(normalized_parameters) != set(detected_pairs):
        raise ValueError(
            "Morse parameter keys must match exactly the four reactive pairs returned "
            "by get_forming_breaking_bond_pairs()."
        )

    evb.build_reactive_forces(
        reactive_morse_parameters=normalized_parameters,
        soft_pair_parameters_by_atom_type=soft_pair_parameters_by_atom_type,
        state_dependent_exclusion_patches=True,
        mm_cutoff_distance=float(mm_cutoff_distance_nm),
        qm_cutoff_distance=float(qm_cutoff_distance_nm),
    )
    if output_system_xml is not None:
        import openmm

        scaffold = evb.evb_scaffold
        if scaffold is None:
            raise RuntimeError("EVBOpenMM returned without an EVB System scaffold.")
        output_path = Path(output_system_xml)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(openmm.XmlSerializer.serialize(scaffold), encoding="utf-8")
    return evb


def build_mhetase_evb_from_parameter_record(
    *,
    parameter_record_path: str | Path,
    r_pdb: str | Path,
    p_pdb: str | Path,
    r_system_xml: str | Path,
    p_system_xml: str | Path,
    output_system_xml: str | Path | None = None,
    mapping_path: str | Path = DEFAULT_MAPPING_PATH,
    qm_region_path: str | Path = DEFAULT_QM_REGION_PATH,
):
    """Load the reviewed parameter record, then build the force scaffold."""
    parameters = load_fitted_parameter_record(parameter_record_path)
    return build_mhetase_evb(
        r_pdb=r_pdb,
        p_pdb=p_pdb,
        r_system_xml=r_system_xml,
        p_system_xml=p_system_xml,
        reactive_morse_parameters=parameters["reactive_morse_parameters"],
        soft_pair_parameters_by_atom_type=parameters["soft_pair_parameters_by_atom_type"],
        mm_cutoff_distance_nm=parameters["mm_cutoff_distance_nm"],
        qm_cutoff_distance_nm=parameters["qm_cutoff_distance_nm"],
        output_system_xml=output_system_xml,
        mapping_path=mapping_path,
        qm_region_path=qm_region_path,
    )


__all__ = [
    "build_mhetase_evb",
    "build_mhetase_evb_from_parameter_record",
    "load_fitted_parameter_record",
]
