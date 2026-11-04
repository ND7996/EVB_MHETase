"""Write mapped MHETase reactive distances alongside OpenMM EVB sampling."""
from __future__ import annotations

import csv
from pathlib import Path
from typing import Mapping, Sequence

import numpy as np
from openmm import unit


class P3ReactionGeometryReporter:
    """Compact OpenMM reporter for the P3 reaction coordinates and His relay.

    One CSV row is written per configured MD-step interval. Lambda values label
    the mapping window, and phase/window-step columns separate equilibration
    from production. Distances use the orthorhombic periodic minimum image.
    """

    def __init__(
        self,
        output_file: str | Path,
        *,
        interval_steps: int,
        timestep_fs: float,
        atom_pairs: Mapping[str, tuple[int, int]],
        lambda_parameter_names: Mapping[str, str],
        lambda_schedule: Sequence[Mapping[str, float]],
        equilibration_steps: int,
        production_steps: int,
    ) -> None:
        if type(interval_steps) is not int or interval_steps <= 0:
            raise ValueError("interval_steps must be a positive integer")
        if type(equilibration_steps) is not int or equilibration_steps < 0:
            raise ValueError("equilibration_steps must be a nonnegative integer")
        if type(production_steps) is not int or production_steps <= 0:
            raise ValueError("production_steps must be a positive integer")
        if equilibration_steps % interval_steps or production_steps % interval_steps:
            raise ValueError(
                "For row-to-energy alignment, equilibration and production steps "
                "must be multiples of the geometry-report interval."
            )
        if set(atom_pairs) != {
            "C1_waterO", "C1_SerO1", "waterO_H2", "HisNE2_H2", "SerO1_H2", "C1_O2"
        }:
            raise ValueError("P3 reaction geometry requires the six audited atom-pair distances")
        if set(lambda_parameter_names) != {"R", "P"}:
            raise ValueError("EVB lambda parameter names must map exactly R and P")

        self.interval_steps = interval_steps
        self.timestep_fs = float(timestep_fs)
        self.atom_pairs = dict(atom_pairs)
        self.lambda_parameter_names = dict(lambda_parameter_names)
        self.equilibration_steps = equilibration_steps
        self.production_steps = production_steps
        self.window_steps = equilibration_steps + production_steps
        self.window_lookup: dict[tuple[float, float], int] = {}
        for index, values in enumerate(lambda_schedule):
            key = (round(float(values["R"]), 8), round(float(values["P"]), 8))
            if key in self.window_lookup:
                raise ValueError(f"Duplicate lambda window: {key}")
            self.window_lookup[key] = index

        path = Path(output_file)
        path.parent.mkdir(parents=True, exist_ok=True)
        self._handle = path.open("w", newline="", encoding="utf-8")
        self._writer = csv.writer(self._handle)
        self._writer.writerow([
            "simulation_step", "time_ps", "window_index", "lambda_R", "lambda_P",
            "window_step", "phase", "production_sample_index",
            "d_C1_waterO_A", "d_C1_SerO1_A", "d_waterO_H2_A",
            "d_HisNE2_H2_A", "d_SerO1_H2_A", "d_C1_O2_A",
        ])
        self._handle.flush()

    def describeNextReport(self, simulation):
        steps = self.interval_steps - simulation.currentStep % self.interval_steps
        return {"steps": steps, "periodic": False, "include": ["positions"]}

    def report(self, simulation, state) -> None:
        step = int(simulation.currentStep)
        positions = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        box_state = simulation.context.getState(getPeriodicBoxVectors=True)
        box = np.asarray(
            [vector.value_in_unit(unit.nanometer) for vector in box_state.getPeriodicBoxVectors()],
            dtype=float,
        )
        lengths = np.diag(box)
        if np.any(lengths <= 0.0) or np.max(np.abs(box - np.diag(lengths))) > 1.0e-8:
            raise ValueError("P3 geometry reporter currently requires the audited orthorhombic box")

        lambda_r = float(simulation.context.getParameter(self.lambda_parameter_names["R"]))
        lambda_p = float(simulation.context.getParameter(self.lambda_parameter_names["P"]))
        key = (round(lambda_r, 8), round(lambda_p, 8))
        if key not in self.window_lookup:
            raise ValueError(f"Unexpected EVB lambda state in geometry reporter: {key}")
        window_index = self.window_lookup[key]
        window_step = step - window_index * self.window_steps
        if window_step < 0 or window_step > self.window_steps:
            raise ValueError(f"Cannot assign simulation step {step} to lambda window {window_index}")
        phase = "equilibration" if window_step <= self.equilibration_steps else "production"
        sample_index = ""
        if phase == "production":
            sample_index = (window_step - self.equilibration_steps) // self.interval_steps

        distances_angstrom = []
        for atom_i, atom_j in self.atom_pairs.values():
            delta = np.asarray(positions[atom_i] - positions[atom_j], dtype=float)
            delta -= lengths * np.round(delta / lengths)
            distances_angstrom.append(float(np.linalg.norm(delta) * 10.0))

        self._writer.writerow([
            step,
            step * self.timestep_fs / 1000.0,
            window_index,
            lambda_r,
            lambda_p,
            window_step,
            phase,
            sample_index,
            *distances_angstrom,
        ])
        self._handle.flush()

    def close(self) -> None:
        if not self._handle.closed:
            self._handle.flush()
            self._handle.close()

