"""Profile per-step cost of the solvated SCAAS EVB simulation.

Builds the small CH3Cl + Cl- tutorial system, then measures wall-clock
under several configurations to attribute cost to:
  - bare MD step (all EVB + SCAAS forces, no extra Python work)
  - mapping-FEP energy sampling cadence
  - individual force groups
"""

from __future__ import annotations

import sys
import time
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import openmm
from openmm import app, unit

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from evbopenmm import EVBSystem  # noqa: E402
from evbopenmm.models import MorseBondParameter  # noqa: E402

TUTORIAL = REPO / "tutorials/scaas_mapping_fep/ch3cl_cl_evb_scaas_mapping_fep_walkthrough"
INP = TUTORIAL / "inputs"


@contextmanager
def timed(label):
    t0 = time.perf_counter()
    yield
    elapsed = time.perf_counter() - t0
    print(f"  [{label}] {elapsed*1e3:.1f} ms")


def make_simulation(topology, system, integrator, platform_name):
    platform = openmm.Platform.getPlatformByName(platform_name)
    return app.Simulation(topology, system, integrator, platform), platform


def build_system(platform_name="CUDA"):
    mapping = {
        ("reactant", "A", 1, "C1"): ("product", "B", 2, "C1"),
        ("reactant", "A", 1, "H1"): ("product", "B", 2, "H1"),
        ("reactant", "A", 1, "H2"): ("product", "B", 2, "H2"),
        ("reactant", "A", 1, "H3"): ("product", "B", 2, "H3"),
        ("reactant", "A", 1, "CL1"): ("product", "A", 1, "CL1"),
        ("reactant", "B", 2, "CL1"): ("product", "B", 2, "CL1"),
    }
    cache = TUTORIAL / "outputs/walkthrough_run/openff_cache"
    evb = EVBSystem(
        reactant=INP / "pdb/CH3Cl_Cl-.pdb",
        product=INP / "pdb/Cl-_CH3Cl.pdb",
        atom_mapping=mapping,
        ligand_sdf_files={"CCL": INP / "mol/CH3Cl.sdf", "CL": INP / "mol/Cl-.sdf"},
        ligand_charges={"CCL": 0.0, "CL": -1.0},
        parameterization_output=cache,
        reactive_morse_parameters=MorseBondParameter(
            r0_nm=0.178, de_kj_mol=330.0, alpha_per_nm=20.0
        ),
        verbose=False,
    )
    solvation = evb.solvate_scaas_sphere_states(
        solvent_radius_angstrom=18.0,
        reference_state="reactant",
        sphere_buffer_angstrom=2.0,
        neutralize=False,
        ionic_strength=None,
    )
    center = openmm.Vec3(*[float(x) for x in solvation["sphere_center_nm"]]) * unit.nanometer
    scaas = evb.enable_scaas(
        solvent_radius_angstrom=18.0,
        center=center,
        polarisation=True,
        charge_correction=True,
        pol_update_steps=100,
        backend="cpp",
    )
    topology = evb._modellers[evb._evb_system_source_state].topology
    system = evb._evb_system_scaffold
    positions = evb.evb_initial_positions

    integrator = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin,
        5.0 / unit.picosecond,
        0.5 * unit.femtosecond,
    )
    sim, platform = make_simulation(topology, system, integrator, platform_name)
    sim.context.setPositions(positions)
    evb.set_state_lambdas(sim, 0.5)
    sim.minimizeEnergy(maxIterations=200)
    evb.attach_scaas(sim, initialize=True)
    return evb, sim, system, scaas, platform


def list_forces(system):
    rows = []
    for i, f in enumerate(system.getForces()):
        cls = type(f).__name__
        group = f.getForceGroup()
        n = None
        for attr in ("getNumParticles", "getNumBonds", "getNumExclusions"):
            if hasattr(f, attr):
                try:
                    n = getattr(f, attr)()
                    break
                except Exception:
                    pass
        rows.append((i, group, cls, n))
    return rows


def bench_steps(sim, n_steps, warmup=200):
    sim.step(warmup)
    sim.context.getState(getEnergy=False)  # sync
    t0 = time.perf_counter()
    sim.step(n_steps)
    sim.context.getState(getEnergy=False)  # force GPU sync
    return (time.perf_counter() - t0) / n_steps


def bench_steps_with_fep_sampling(sim, evb, state_names, n_steps, sample_every, warmup=200):
    """Mimic the production FEP loop: step+sample using EVBSystem's actual
    diabatic-energy sampler, so Stage 4-style optimisations show up here."""
    sim.step(warmup)
    sim.context.getState(getEnergy=False)
    n_samples = 0
    t0 = time.perf_counter()
    done = 0
    while done < n_steps:
        chunk = min(sample_every, n_steps - done)
        sim.step(chunk)
        done += chunk
        energies = evb._sample_diabatic_state_energies_kj_mol(sim)
        n_samples += len(energies)
    sim.context.getState(getEnergy=False)
    elapsed = time.perf_counter() - t0
    return elapsed / n_steps, n_samples


def bench_force_group_energies(sim, system, n_repeats=200):
    rows = []
    sim.step(50)
    sim.context.getState(getEnergy=False)
    for i, f in enumerate(system.getForces()):
        g = f.getForceGroup()
        t0 = time.perf_counter()
        for _ in range(n_repeats):
            sim.context.getState(getEnergy=True, groups={g})
        elapsed = time.perf_counter() - t0
        rows.append((i, g, type(f).__name__, elapsed / n_repeats * 1e6))  # us per call
    return rows


def main():
    print("Building solvated EVB system (CH3Cl + Cl-, 18A sphere)…")
    evb, sim, system, scaas, platform = build_system("CUDA")
    print(f"  Platform: {platform.getName()}")
    print(f"  Atoms:    {system.getNumParticles()}")
    print(f"  Waters:   {scaas['solvent_molecule_count']}")
    print(f"  Backend:  {scaas['backend']}")
    print()

    print("Forces in System:")
    print(f"  {'idx':>3} {'grp':>3}  {'class':<32}  {'n':>6}")
    for idx, grp, cls, n in list_forces(system):
        print(f"  {idx:>3} {grp:>3}  {cls:<32}  {n if n is not None else '-':>6}")
    print()

    state_names = list(evb.state_names)

    print("Phase A — bare step rate (no FEP sampling, SCAAS C++ updater active):")
    ns_step_bare = bench_steps(sim, n_steps=2000, warmup=300)
    print(f"  {ns_step_bare*1e6:.1f} us/step  ({1e-6 / ns_step_bare * 86400:.2f} ns/day @ 0.5 fs)")
    print()

    print("Phase B — same + mapping-FEP sampling (N_states getEnergy every K steps):")
    for sample_every in (50, 10, 1):
        ns_step, ns = bench_steps_with_fep_sampling(
            sim, evb, state_names, n_steps=1000, sample_every=sample_every, warmup=200
        )
        overhead = (ns_step - ns_step_bare) / ns_step_bare * 100
        print(
            f"  sample_every={sample_every:>3d}  {ns_step*1e6:7.1f} us/step  "
            f"(+{overhead:5.1f}%)  samples={ns}"
        )
    print()

    print("Phase C — per-force-group energy evaluation cost (us/call, getEnergy on one group):")
    rows = bench_force_group_energies(sim, system, n_repeats=200)
    rows.sort(key=lambda r: -r[3])
    print(f"  {'idx':>3} {'grp':>3}  {'class':<32}  {'us/call':>10}")
    for idx, grp, cls, us in rows:
        print(f"  {idx:>3} {grp:>3}  {cls:<32}  {us:>10.1f}")


if __name__ == "__main__":
    main()
