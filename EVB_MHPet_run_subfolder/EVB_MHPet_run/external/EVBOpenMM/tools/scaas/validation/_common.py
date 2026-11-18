from __future__ import annotations

import csv
import json
import math
import os
from pathlib import Path
import sys
from typing import Dict, Mapping, Sequence

import openmm
from openmm import app, unit

REPO_ROOT = Path(__file__).resolve().parents[3]
SRC_ROOT = REPO_ROOT / "src"
USE_BUNDLED_SRC = os.environ.get("EVBOPENMM_VALIDATION_USE_BUNDLE_SRC", "").strip() == "1"
if USE_BUNDLED_SRC and SRC_ROOT.exists() and str(SRC_ROOT) not in sys.path:
    sys.path.insert(0, str(SRC_ROOT))

from evbopenmm import EVBSystem
from evbopenmm.sampling import (
    setup_coordinate_reporting,
    simulation_timestep_ps,
    steps_from_report_interval_ps,
)
from evbopenmm.scaas import DEFAULT_WATER_RESIDUE_NAMES, normalize_residue_names


DEFAULT_WATER_MODEL = "tip3p"
DEFAULT_RANDOM_SEED = 20260309
VALIDATION_SOLUTE_CENTER_RESTRAINT_TERM = "validation_solute_center"


def validation_root() -> Path:
    return Path(__file__).resolve().parent


def _validation_force_mapping(evb_system: EVBSystem) -> dict[str, openmm.Force]:
    registry = getattr(evb_system, "_validation_forces", None)
    if not isinstance(registry, dict):
        return {}
    return {
        str(name): force
        for name, force in registry.items()
        if isinstance(name, str) and isinstance(force, openmm.Force)
    }


def _tracked_validation_forces(evb_system: EVBSystem) -> dict[str, openmm.Force]:
    tracked: dict[str, openmm.Force] = {}
    tracked.update(
        {
            str(name): force
            for name, force in evb_system.get_evb_forces().items()
            if str(name).startswith("scaas_") or str(name).startswith("validation_")
        }
    )
    tracked.update(
        {
            str(name): force
            for name, force in _validation_force_mapping(evb_system).items()
            if str(name).startswith("validation_")
        }
    )
    return tracked


def default_pure_solvent_state_paths() -> tuple[Path, Path]:
    root = validation_root() / "assets"
    return (root / "pure_water_seed_a.pdb", root / "pure_water_seed_b.pdb")


def parse_atom_mapping(values: Sequence[str]) -> Mapping[tuple[str, str, int, str], tuple[str, str, int, str]] | None:
    if not values:
        return None
    parsed: Dict[tuple[str, str, int, str], tuple[str, str, int, str]] = {}
    for raw in values:
        token = str(raw).strip()
        if not token or "=" not in token:
            raise ValueError(f"Invalid --atom-mapping entry '{raw}'. Expected LEFT=RIGHT.")
        left_raw, right_raw = token.split("=", 1)

        def _parse_ref(text: str) -> tuple[str, str, int, str]:
            pieces = [part.strip() for part in text.split(":")]
            if len(pieces) != 4:
                raise ValueError(
                    f"Invalid atom reference '{text}'. Expected state:chain:resid:atom."
                )
            return (pieces[0], pieces[1], int(pieces[2]), pieces[3])

        parsed[_parse_ref(left_raw)] = _parse_ref(right_raw)
    return parsed


def parse_atom_mapping_file(path_value: str | os.PathLike[str] | None) -> Mapping[tuple[str, str, int, str], tuple[str, str, int, str]] | None:
    if path_value is None:
        return None
    path = Path(path_value).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Atom-mapping file does not exist: {path}")
    entries: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        entries.append(stripped)
    return parse_atom_mapping(entries)


def parse_ligand_charges(values: Sequence[str]) -> Mapping[str, float] | None:
    if not values:
        return None
    parsed: Dict[str, float] = {}
    for raw in values:
        token = str(raw).strip()
        if not token or "=" not in token:
            raise ValueError(f"Invalid --ligand-charge entry '{raw}'. Expected RES=CHARGE.")
        residue, charge = token.split("=", 1)
        parsed[residue.strip()] = float(charge)
    return parsed


def parse_ligand_sdf(values: Sequence[str]) -> Mapping[str, Path] | None:
    if not values:
        return None
    parsed: Dict[str, Path] = {}
    for raw in values:
        token = str(raw).strip()
        if not token or "=" not in token:
            raise ValueError(f"Invalid --ligand-sdf entry '{raw}'. Expected RES=PATH.")
        residue, path = token.split("=", 1)
        parsed[residue.strip()] = Path(path).expanduser().resolve()
    return parsed


def parse_prepared_state_system_xml(values: Sequence[str]) -> Mapping[str, Path] | None:
    if not values:
        return None
    parsed: Dict[str, Path] = {}
    for raw in values:
        token = str(raw).strip()
        if not token or "=" not in token:
            raise ValueError(
                f"Invalid --prepared-state-system-xml entry '{raw}'. Expected STATE=PATH."
            )
        state_name, path = token.split("=", 1)
        parsed[state_name.strip()] = Path(path).expanduser().resolve()
    return parsed


def resolve_platform(name: str | None, precision: str | None) -> tuple[openmm.Platform | None, Mapping[str, str] | None]:
    if name is None:
        return None, None
    platform = openmm.Platform.getPlatformByName(str(name))
    properties: Dict[str, str] = {}
    if precision is not None and str(name).upper() in {"CUDA", "OPENCL"}:
        properties["Precision"] = str(precision)
    return platform, properties or None


def select_state_indicator_lambdas(n_states: int) -> Sequence[float] | float:
    if n_states < 2:
        raise ValueError("Validation requires at least two EVB states.")
    values = [0.0 for _ in range(n_states - 1)]
    values[0] = 1.0
    if len(values) == 1:
        return values[0]
    return values


def resolve_state_inputs(args) -> dict[str, object]:
    system_kind = str(args.system_kind)
    if system_kind == "pure_solvent":
        default_a, default_b = default_pure_solvent_state_paths()
        state_a = Path(args.water_seed_a or default_a).expanduser().resolve()
        state_b = Path(args.water_seed_b or default_b).expanduser().resolve()
        state_a_name = str(getattr(args, "state_a_name", "state_a"))
        state_b_name = str(getattr(args, "state_b_name", "state_b"))
    elif system_kind == "state_pair":
        if args.state_a is None or args.state_b is None:
            raise ValueError("--state-a and --state-b are required when --system-kind=state_pair.")
        state_a = Path(args.state_a).expanduser().resolve()
        state_b = Path(args.state_b).expanduser().resolve()
        state_a_name = str(args.state_a_name)
        state_b_name = str(args.state_b_name)
    else:
        raise ValueError(f"Unsupported --system-kind '{args.system_kind}'.")

    for path in (state_a, state_b):
        if not path.exists():
            raise FileNotFoundError(f"Input state file does not exist: {path}")

    reference_state = str(args.reference_state or state_a_name)
    if reference_state not in {state_a_name, state_b_name}:
        raise ValueError(
            f"--reference-state '{reference_state}' is not one of {{{state_a_name!r}, {state_b_name!r}}}."
        )

    return {
        "system_kind": system_kind,
        "state_a": state_a,
        "state_b": state_b,
        "state_a_name": state_a_name,
        "state_b_name": state_b_name,
        "reference_state": reference_state,
    }


def build_evb_system(args, state_inputs: Mapping[str, object]) -> EVBSystem:
    cli_atom_mapping = parse_atom_mapping(getattr(args, "atom_mapping", ()))
    file_atom_mapping = parse_atom_mapping_file(getattr(args, "atom_mapping_file", None))
    if cli_atom_mapping and file_atom_mapping:
        atom_mapping = dict(file_atom_mapping)
        atom_mapping.update(cli_atom_mapping)
    else:
        atom_mapping = cli_atom_mapping or file_atom_mapping
    if atom_mapping is None and str(state_inputs["system_kind"]) == "pure_solvent":
        atom_mapping = _auto_identity_atom_mapping(state_inputs)
    prepared_state_system_xml = parse_prepared_state_system_xml(
        getattr(args, "prepared_state_system_xml", ())
    )
    if prepared_state_system_xml:
        return EVBSystem.from_prepared_state_systems(
            {
                str(state_inputs["state_a_name"]): str(state_inputs["state_a"]),
                str(state_inputs["state_b_name"]): str(state_inputs["state_b"]),
            },
            state_system_xmls=prepared_state_system_xml,
            atom_mapping=atom_mapping,
        )
    ligand_charges = parse_ligand_charges(getattr(args, "ligand_charge", ()))
    ligand_sdf_files = parse_ligand_sdf(getattr(args, "ligand_sdf", ()))
    parameterization_output = getattr(args, "parameterization_output", None)
    return EVBSystem(
        {
            str(state_inputs["state_a_name"]): str(state_inputs["state_a"]),
            str(state_inputs["state_b_name"]): str(state_inputs["state_b"]),
        },
        atom_mapping=atom_mapping,
        ligand_charges=ligand_charges,
        ligand_sdf_files=ligand_sdf_files,
        parameterization_output=None if parameterization_output is None else str(parameterization_output),
    )


def _auto_identity_atom_mapping(state_inputs: Mapping[str, object]) -> Mapping[tuple[str, str, int, str], tuple[str, str, int, str]]:
    pdb_a = app.PDBFile(str(state_inputs["state_a"]))
    pdb_b = app.PDBFile(str(state_inputs["state_b"]))
    atoms_a = tuple(pdb_a.topology.atoms())
    atoms_b = tuple(pdb_b.topology.atoms())
    if len(atoms_a) != len(atoms_b):
        raise ValueError("Pure-solvent identity mapping requires the two seed states to have the same atom count.")
    mapping: Dict[tuple[str, str, int, str], tuple[str, str, int, str]] = {}
    for atom_a, atom_b in zip(atoms_a, atoms_b):
        residue_a = atom_a.residue
        residue_b = atom_b.residue
        chain_a = residue_a.chain.id or ""
        chain_b = residue_b.chain.id or ""
        resid_a = int(residue_a.id)
        resid_b = int(residue_b.id)
        mapping[
            (str(state_inputs["state_a_name"]), chain_a, resid_a, atom_a.name)
        ] = (
            str(state_inputs["state_b_name"]),
            chain_b,
            resid_b,
            atom_b.name,
        )
    return mapping


def _mean_position_nm(positions: Sequence[openmm.Vec3], indices: Sequence[int]) -> tuple[float, float, float]:
    if not indices:
        raise ValueError("Cannot compute a mean position from an empty index set.")
    sx = 0.0
    sy = 0.0
    sz = 0.0
    for idx in indices:
        vec = positions[idx]
        sx += float(vec.x)
        sy += float(vec.y)
        sz += float(vec.z)
    inv_n = 1.0 / float(len(indices))
    return (sx * inv_n, sy * inv_n, sz * inv_n)


def _solute_indices(
    topology: app.Topology,
    *,
    solvent_residue_names: Sequence[str],
) -> tuple[int, ...]:
    solvent_names = set(normalize_residue_names(solvent_residue_names))
    indices = []
    for atom in topology.atoms():
        residue_name = (atom.residue.name or "").strip().upper()
        if residue_name in solvent_names:
            continue
        indices.append(atom.index)
    return tuple(indices)


def resolve_analysis_center_nm(
    evb_system: EVBSystem,
    *,
    reference_state: str,
    system_kind: str,
    center_mode: str,
    center: Sequence[float] | None,
    solvent_residue_names: Sequence[str] | None = None,
) -> tuple[float, float, float] | None:
    if center is not None:
        if len(center) != 3:
            raise ValueError("--center must contain exactly three values.")
        return (float(center[0]), float(center[1]), float(center[2]))

    if center_mode != "solute_com":
        raise ValueError(f"Unsupported --center-mode '{center_mode}'.")

    if evb_system._evb_system_source_state is None:
        raise RuntimeError("EVB source state is undefined.")

    state = evb_system._states[reference_state]
    topology = state.topology
    positions = tuple(state.positions)
    solute_indices = _solute_indices(topology, solvent_residue_names=solvent_residue_names or DEFAULT_WATER_RESIDUE_NAMES)
    if not solute_indices:
        if system_kind == "pure_solvent":
            return None
        solute_indices = tuple(atom.index for atom in topology.atoms())
    if not solute_indices:
        return None

    atom_by_index = {atom.index: atom for atom in topology.atoms()}
    total_mass = 0.0
    sx = 0.0
    sy = 0.0
    sz = 0.0
    for idx in solute_indices:
        atom = atom_by_index[idx]
        if atom.element is not None and atom.element.mass is not None:
            mass = float(atom.element.mass.value_in_unit(unit.dalton))
        else:
            mass = 1.0
        vec = positions[idx]
        sx += mass * float(vec.x)
        sy += mass * float(vec.y)
        sz += mass * float(vec.z)
        total_mass += mass
    if total_mass <= 0.0:
        return _mean_position_nm(positions, solute_indices)
    inv_mass = 1.0 / total_mass
    return (sx * inv_mass, sy * inv_mass, sz * inv_mass)


def validation_solute_atom_indices(
    state_inputs: Mapping[str, object],
    *,
    reference_state: str,
) -> tuple[int, ...]:
    if str(state_inputs["system_kind"]) != "state_pair":
        return tuple()
    state_name_to_path = {
        str(state_inputs["state_a_name"]): Path(str(state_inputs["state_a"])).expanduser().resolve(),
        str(state_inputs["state_b_name"]): Path(str(state_inputs["state_b"])).expanduser().resolve(),
    }
    reference_path = state_name_to_path[str(reference_state)]
    pdb = app.PDBFile(str(reference_path))
    solute_indices = _solute_indices(
        pdb.topology,
        solvent_residue_names=DEFAULT_WATER_RESIDUE_NAMES,
    )
    if solute_indices:
        return solute_indices
    return tuple(atom.index for atom in pdb.topology.atoms())


def geometric_center_nm(
    positions: Sequence[openmm.Vec3],
    atom_indices: Sequence[int],
) -> tuple[float, float, float]:
    if not atom_indices:
        raise ValueError("Cannot compute a geometric center from an empty atom selection.")
    sx = 0.0
    sy = 0.0
    sz = 0.0
    for atom_index in atom_indices:
        vec = positions[int(atom_index)]
        sx += float(vec.x)
        sy += float(vec.y)
        sz += float(vec.z)
    inv_n = 1.0 / float(len(atom_indices))
    return (sx * inv_n, sy * inv_n, sz * inv_n)


def apply_validation_solute_center_restraint(
    system: openmm.System,
    *,
    atom_indices: Sequence[int],
    reference_center_nm: Sequence[float] | None = None,
    anchor_atom_index: int | None = None,
    force_constant_kcal_mol_a2: float,
    uses_periodic_boundary_conditions: bool = False,
    evb_system: EVBSystem | None = None,
) -> openmm.CustomCentroidBondForce | None:
    if float(force_constant_kcal_mol_a2) <= 0.0 or not atom_indices:
        return None

    if anchor_atom_index is not None:
        # Periodic-safe version using an anchor atom and distance()
        # OpenMM automatically applies minimal image to distance(g1, g2)
        # when usesPeriodicBoundaryConditions is true.
        expression = "0.5*k*distance(g1, g2)^2"
        force = openmm.CustomCentroidBondForce(2, expression)
    elif uses_periodic_boundary_conditions:
        # Fixed target coordinate but minimum-image-aware for PBC systems.
        expression = "0.5*k*periodicdistance(x1, y1, z1, x0, y0, z0)^2"
        force = openmm.CustomCentroidBondForce(1, expression)
        force.addPerBondParameter("x0")
        force.addPerBondParameter("y0")
        force.addPerBondParameter("z0")
    else:
        # Standard non-periodic version using a fixed target coordinate (SCAAS default).
        expression = "0.5*k*((x1-x0)^2 + (y1-y0)^2 + (z1-z0)^2)"
        force = openmm.CustomCentroidBondForce(1, expression)
        force.addPerBondParameter("x0")
        force.addPerBondParameter("y0")
        force.addPerBondParameter("z0")

    force.setName("validation_solute_center_restraint")
    force.setUsesPeriodicBoundaryConditions(bool(uses_periodic_boundary_conditions))
    force.addPerBondParameter("k")
    
    solute_group = force.addGroup(
        [int(atom_index) for atom_index in atom_indices],
        [1.0] * len(atom_indices),
    )
    
    force_constant = (
        float(force_constant_kcal_mol_a2) * unit.kilocalories_per_mole / unit.angstrom**2
    ).value_in_unit(unit.kilojoules_per_mole / unit.nanometer**2)

    if anchor_atom_index is not None:
        anchor_group = force.addGroup([int(anchor_atom_index)], [1.0])
        force.addBond([solute_group, anchor_group], [float(force_constant)])
    else:
        if reference_center_nm is None:
            raise ValueError("reference_center_nm is required if anchor_atom_index is None")
        x0, y0, z0 = (
            float(reference_center_nm[0]),
            float(reference_center_nm[1]),
            float(reference_center_nm[2]),
        )
        force.addBond([solute_group], [x0, y0, z0, float(force_constant)])

    system.addForce(force)
    if evb_system is not None and hasattr(evb_system, "_register_force_to_group"):
        evb_system._register_force_to_group(
            force,
            term=VALIDATION_SOLUTE_CENTER_RESTRAINT_TERM,
            state=None,
        )
        registry = getattr(evb_system, "_validation_forces", None)
        if not isinstance(registry, dict):
            registry = {}
            setattr(evb_system, "_validation_forces", registry)
        registry[VALIDATION_SOLUTE_CENTER_RESTRAINT_TERM] = force
    return force


def create_simulation(
    evb_system: EVBSystem,
    *,
    temperature_k: float,
    friction_ps: float,
    timestep_fs: float,
    platform: openmm.Platform | None,
    platform_properties: Mapping[str, str] | None,
    seed: int | None,
    attach_scaas: bool,
    positions: Sequence[openmm.Vec3] | None = None,
    velocities: Sequence[openmm.Vec3] | None = None,
    box_vectors: Sequence[openmm.Vec3] | None = None,
) -> app.Simulation:
    if evb_system._evb_system_source_state is None or evb_system._evb_system_scaffold is None:
        raise RuntimeError("EVB scaffold is not initialized.")
    topology = evb_system._modellers[evb_system._evb_system_source_state].topology
    integrator = openmm.LangevinMiddleIntegrator(
        float(temperature_k) * unit.kelvin,
        float(friction_ps) / unit.picosecond,
        float(timestep_fs) * unit.femtoseconds,
    )
    if seed is not None and hasattr(integrator, "setRandomNumberSeed"):
        integrator.setRandomNumberSeed(int(seed))
    if platform is None:
        simulation = app.Simulation(topology, evb_system._evb_system_scaffold, integrator)
    else:
        simulation = app.Simulation(
            topology,
            evb_system._evb_system_scaffold,
            integrator,
            platform,
            dict(platform_properties or {}),
        )

    if box_vectors is not None:
        simulation.context.setPeriodicBoxVectors(*box_vectors)
    simulation.context.setPositions(positions or evb_system.evb_initial_positions)
    evb_system.set_state_lambdas(simulation, select_state_indicator_lambdas(len(evb_system.state_names)))
    if attach_scaas:
        evb_system.attach_scaas(simulation, initialize=True)
    if velocities is not None:
        simulation.context.setVelocities(velocities)
    else:
        if seed is None:
            simulation.context.setVelocitiesToTemperature(float(temperature_k) * unit.kelvin)
        else:
            simulation.context.setVelocitiesToTemperature(float(temperature_k) * unit.kelvin, int(seed))
    return simulation


def maybe_minimize(simulation: app.Simulation, *, max_iterations: int) -> None:
    if int(max_iterations) > 0:
        simulation.minimizeEnergy(maxIterations=int(max_iterations))


def interval_steps(simulation: app.Simulation, interval_ps: float | None) -> int | None:
    if interval_ps is None:
        return None
    timestep_ps = simulation_timestep_ps(simulation)
    return steps_from_report_interval_ps(float(interval_ps), timestep_ps)


def attach_coordinate_reporter(
    simulation: app.Simulation,
    *,
    interval_ps: float | None,
    dcd_path: Path,
    pdb_path: Path,
) -> int | None:
    _, report_interval_steps, _, _ = setup_coordinate_reporting(
        simulation=simulation,
        coordinate_report_interval_ps=interval_ps,
        coordinate_report_file=dcd_path,
        coordinate_report_append=False,
        coordinate_topology_file=pdb_path,
        simulation_timestep_ps=simulation_timestep_ps,
        steps_from_report_interval_ps=steps_from_report_interval_ps,
    )
    return report_interval_steps


def attach_state_reporter(
    simulation: app.Simulation,
    *,
    csv_path: Path,
    interval_ps: float,
    include_volume: bool,
) -> int:
    report_interval_steps = interval_steps(simulation, interval_ps)
    if report_interval_steps is None:
        raise ValueError("A state report interval is required when attaching the state reporter.")
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    simulation.reporters.append(
        app.StateDataReporter(
            str(csv_path),
            reportInterval=int(report_interval_steps),
            step=True,
            time=True,
            potentialEnergy=True,
            kineticEnergy=True,
            totalEnergy=True,
            temperature=True,
            volume=bool(include_volume),
            density=bool(include_volume),
            speed=True,
            separator=",",
        )
    )
    return int(report_interval_steps)


def attach_checkpoint_reporter(
    simulation: app.Simulation,
    *,
    checkpoint_path: Path,
    interval_ps: float,
) -> int:
    report_interval_steps = interval_steps(simulation, interval_ps)
    if report_interval_steps is None:
        raise ValueError("A checkpoint interval is required when attaching the checkpoint reporter.")
    checkpoint_path.parent.mkdir(parents=True, exist_ok=True)
    simulation.reporters.append(
        app.CheckpointReporter(str(checkpoint_path), reportInterval=int(report_interval_steps))
    )
    return int(report_interval_steps)


def save_checkpoint(simulation: app.Simulation, checkpoint_path: Path) -> None:
    checkpoint_path.parent.mkdir(parents=True, exist_ok=True)
    simulation.saveCheckpoint(str(checkpoint_path))


def _box_vectors_nm(state: openmm.State) -> list[list[float]] | None:
    try:
        vectors = state.getPeriodicBoxVectors()
    except Exception:
        return None
    if vectors is None:
        return None
    rows: list[list[float]] = []
    for vec in vectors:
        rows.append([float(vec.x), float(vec.y), float(vec.z)])
    if not any(abs(component) > 0.0 for row in rows for component in row):
        return None
    return rows


def final_state_summary(simulation: app.Simulation) -> dict[str, object]:
    state = simulation.context.getState(getEnergy=True, getPositions=True)
    payload: dict[str, object] = {
        "current_step": int(simulation.currentStep),
        "time_ps": float(simulation.currentStep) * simulation_timestep_ps(simulation),
        "potential_energy_kj_mol": float(state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)),
        "kinetic_energy_kj_mol": float(state.getKineticEnergy().value_in_unit(unit.kilojoules_per_mole)),
    }
    payload["total_energy_kj_mol"] = float(payload["potential_energy_kj_mol"]) + float(payload["kinetic_energy_kj_mol"])
    box_vectors_nm = _box_vectors_nm(state)
    if box_vectors_nm is not None:
        payload["box_vectors_nm"] = box_vectors_nm
    return payload


def sample_scaas_force_group_energies(evb_system: EVBSystem, context: openmm.Context) -> dict[str, float]:
    energies: dict[str, float] = {}
    for name, force in _tracked_validation_forces(evb_system).items():
        group = int(force.getForceGroup())
        state = context.getState(getEnergy=True, groups=1 << group)
        energies[str(name)] = float(state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))
    return energies


def scaas_force_group_names(evb_system: EVBSystem) -> tuple[str, ...]:
    return tuple(
        sorted(
            _tracked_validation_forces(evb_system)
        )
    )


class SCAASDiagnosticsReporter:
    def __init__(self, *, evb_system: EVBSystem, report_interval_steps: int, output_path: Path) -> None:
        if report_interval_steps <= 0:
            raise ValueError("'report_interval_steps' must be > 0.")
        self._evb_system = evb_system
        self._report_interval_steps = int(report_interval_steps)
        self._output_path = output_path
        self._output_path.parent.mkdir(parents=True, exist_ok=True)
        self._handle = self._output_path.open("w", encoding="utf-8", newline="")
        self._writer = csv.DictWriter(
            self._handle,
            fieldnames=(
                "step",
                "time_ps",
                "potential_energy_kj_mol",
                "kinetic_energy_kj_mol",
                "total_energy_kj_mol",
                "polarisation_updates",
                "polarisation_runtime_updates",
                "last_polarisation_update_step",
                "charge_correction_updates",
                "last_charge_correction_update_step",
                "theta_corr_json",
                "shell_count",
                "diagnostics_json",
            ),
        )
        self._writer.writeheader()

    def describeNextReport(self, simulation: app.Simulation):
        return self._report_interval_steps, False, False, False, True, None

    def report(self, simulation: app.Simulation, state: openmm.State) -> None:
        diagnostics = dict(self._evb_system.get_scaas_diagnostics(simulation))
        potential = float(state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))
        kinetic = float(state.getKineticEnergy().value_in_unit(unit.kilojoules_per_mole))
        theta_corr = diagnostics.get("theta_corr", ())
        row = {
            "step": int(simulation.currentStep),
            "time_ps": float(simulation.currentStep) * simulation_timestep_ps(simulation),
            "potential_energy_kj_mol": potential,
            "kinetic_energy_kj_mol": kinetic,
            "total_energy_kj_mol": potential + kinetic,
            "polarisation_updates": int(diagnostics.get("polarisation_updates", 0)),
            "polarisation_runtime_updates": int(diagnostics.get("polarisation_runtime_updates", diagnostics.get("polarisation_updates", 0))),
            "last_polarisation_update_step": diagnostics.get("last_polarisation_update_step"),
            "charge_correction_updates": int(diagnostics.get("charge_correction_updates", 0)),
            "last_charge_correction_update_step": diagnostics.get("last_charge_correction_update_step"),
            "theta_corr_json": json.dumps(list(theta_corr)),
            "shell_count": len(tuple(diagnostics.get("shells", ()))),
            "diagnostics_json": json.dumps(_json_ready(diagnostics), sort_keys=True),
        }
        self._writer.writerow(row)
        self._handle.flush()

    def close(self) -> None:
        self._handle.close()


class ForceGroupEnergyReporter:
    def __init__(self, *, evb_system: EVBSystem, report_interval_steps: int, output_path: Path) -> None:
        if report_interval_steps <= 0:
            raise ValueError("'report_interval_steps' must be > 0.")
        self._evb_system = evb_system
        self._report_interval_steps = int(report_interval_steps)
        self._output_path = output_path
        self._force_names = scaas_force_group_names(evb_system)
        self._output_path.parent.mkdir(parents=True, exist_ok=True)
        self._handle = self._output_path.open("w", encoding="utf-8", newline="")
        self._writer = csv.DictWriter(
            self._handle,
            fieldnames=("step", "time_ps", "total_potential_kj_mol") + self._force_names,
        )
        self._writer.writeheader()

    def describeNextReport(self, simulation: app.Simulation):
        return self._report_interval_steps, False, False, False, True, None

    def report(self, simulation: app.Simulation, state: openmm.State) -> None:
        row: dict[str, float | int] = {
            "step": int(simulation.currentStep),
            "time_ps": float(simulation.currentStep) * simulation_timestep_ps(simulation),
            "total_potential_kj_mol": float(state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)),
        }
        row.update(sample_scaas_force_group_energies(self._evb_system, simulation.context))
        self._writer.writerow(row)
        self._handle.flush()

    def close(self) -> None:
        self._handle.close()


def _json_ready(value):
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, Mapping):
        return {str(key): _json_ready(subvalue) for key, subvalue in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_ready(item) for item in value]
    if isinstance(value, float):
        if math.isnan(value) or math.isinf(value):
            return None
        return value
    return value


def write_json(path: Path, payload: Mapping[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(_json_ready(payload), handle, indent=2, sort_keys=True)
        handle.write("\n")


def output_paths(output_dir: Path, *, include_scaas: bool) -> dict[str, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    paths = {
        "manifest": output_dir / "manifest.json",
        "state_csv": output_dir / "state.csv",
        "trajectory_dcd": output_dir / "trajectory.dcd",
        "trajectory_pdb": output_dir / "trajectory.pdb",
        "checkpoint": output_dir / "resume.chk",
        "summary": output_dir / "summary.json",
    }
    if include_scaas:
        paths["scaas_diagnostics_csv"] = output_dir / "scaas_diagnostics.csv"
        paths["scaas_force_groups_csv"] = output_dir / "scaas_force_groups.csv"
    return paths


def add_shared_parser_arguments(parser) -> None:
    parser.add_argument("--system-kind", choices=("pure_solvent", "state_pair"), required=True)
    parser.add_argument("--output-dir", required=True, help="Directory where run outputs are written.")
    parser.add_argument("--job-label", default=None, help="Optional label recorded in the manifest.")
    parser.add_argument("--seed", type=int, default=DEFAULT_RANDOM_SEED)
    parser.add_argument("--platform", default=None, help="OpenMM platform (CPU/OpenCL/CUDA/Reference).")
    parser.add_argument("--precision", default=None, help="Precision property used for CUDA/OpenCL.")
    parser.add_argument("--temperature-k", type=float, default=300.0)
    parser.add_argument("--friction-ps", type=float, default=5.0)
    parser.add_argument("--timestep-fs", type=float, default=1.0)
    parser.add_argument("--equilibration-ps", type=float, default=250.0)
    parser.add_argument("--production-ps", type=float, default=2000.0)
    parser.add_argument("--trajectory-interval-ps", type=float, default=1.0)
    parser.add_argument("--state-report-interval-ps", type=float, default=1.0)
    parser.add_argument("--checkpoint-interval-ps", type=float, default=50.0)
    parser.add_argument("--minimize-max-iterations", type=int, default=200)
    parser.add_argument("--resume-from", default=None, help="Checkpoint file produced by a previous production run.")
    parser.add_argument("--dry-run", action="store_true", help="Prepare the system and write the manifest, then stop.")
    parser.add_argument(
        "--write-manifest-only",
        action="store_true",
        help="Prepare the system and write the manifest, then stop before MD.",
    )
    parser.add_argument("--state-a", default=None, help="Input PDB for the first state when --system-kind=state_pair.")
    parser.add_argument("--state-b", default=None, help="Input PDB for the second state when --system-kind=state_pair.")
    parser.add_argument("--state-a-name", default="state_a")
    parser.add_argument("--state-b-name", default="state_b")
    parser.add_argument(
        "--water-seed-a",
        default=None,
        help="Pure-solvent state A seed PDB. Defaults to validation assets when omitted.",
    )
    parser.add_argument(
        "--water-seed-b",
        default=None,
        help="Pure-solvent state B seed PDB. Defaults to validation assets when omitted.",
    )
    parser.add_argument("--water-model", default=DEFAULT_WATER_MODEL)
    parser.add_argument("--reference-state", default=None)
    parser.add_argument("--center", type=float, nargs=3, default=None, metavar=("X", "Y", "Z"))
    parser.add_argument("--center-mode", choices=("manual", "solute_com"), default="solute_com")
    parser.add_argument(
        "--atom-mapping",
        action="append",
        default=[],
        metavar="LEFT=RIGHT",
        help="Optional EVB atom mapping. Format: state:chain:resid:atom=state:chain:resid:atom.",
    )
    parser.add_argument(
        "--atom-mapping-file",
        default=None,
        help="Optional text file containing one LEFT=RIGHT atom-mapping entry per line.",
    )
    parser.add_argument(
        "--ligand-charge",
        action="append",
        default=[],
        metavar="RES=CHARGE",
        help="Optional residue total charge entry for OpenFF parameterization.",
    )
    parser.add_argument(
        "--ligand-sdf",
        action="append",
        default=[],
        metavar="RES=PATH",
        help="Optional residue SDF path for OpenFF parameterization.",
    )
    parser.add_argument(
        "--prepared-state-system-xml",
        action="append",
        default=[],
        metavar="STATE=PATH",
        help="Optional serialized pure-state OpenMM system XML staged for that state.",
    )
    parser.add_argument("--parameterization-output", default=None)
    parser.add_argument(
        "--solute-center-restraint-kcal-mol-a2",
        type=float,
        default=None,
        help="Optional validation-only harmonic restraint on the solute geometric center.",
    )


def job_label_from_args(args, output_dir: Path) -> str:
    if args.job_label is not None:
        return str(args.job_label)
    return output_dir.name


__all__ = [
    "DEFAULT_RANDOM_SEED",
    "DEFAULT_WATER_MODEL",
    "DEFAULT_WATER_RESIDUE_NAMES",
    "ForceGroupEnergyReporter",
    "SCAASDiagnosticsReporter",
    "add_shared_parser_arguments",
    "attach_checkpoint_reporter",
    "attach_coordinate_reporter",
    "attach_state_reporter",
    "build_evb_system",
    "create_simulation",
    "default_pure_solvent_state_paths",
    "final_state_summary",
    "geometric_center_nm",
    "interval_steps",
    "job_label_from_args",
    "maybe_minimize",
    "output_paths",
    "apply_validation_solute_center_restraint",
    "resolve_analysis_center_nm",
    "resolve_platform",
    "resolve_state_inputs",
    "sample_scaas_force_group_energies",
    "scaas_force_group_names",
    "save_checkpoint",
    "select_state_indicator_lambdas",
    "validation_solute_atom_indices",
    "validation_root",
    "write_json",
]
