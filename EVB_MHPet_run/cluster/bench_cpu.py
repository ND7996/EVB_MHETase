#!/usr/bin/env python3
"""Measure how many MD steps/s a platform (CPU by default; --platform OpenCL for the Kepler GPUs) gives on the R system (classical, 0.25 fs). Run it on a compute node, never on the login node.
Usage:  OPENMM_CPU_THREADS=$SLURM_CPUS_PER_TASK python cluster/bench_cpu.py [--threads N] [--steps 2000]
Prints steps/s and the hours needed for the step 1 plan (equilibration 2.4 M steps, sampling 2.14 M steps).
The EVB scaffold used for sampling has more forces than this classical system, so expect the sampling to be slower than this number."""
import argparse, gzip, os, sys, time
from pathlib import Path
ap = argparse.ArgumentParser(); ap.add_argument('--threads', type=int, default=int(os.environ.get('OPENMM_CPU_THREADS', os.environ.get('SLURM_CPUS_PER_TASK', 1))))
ap.add_argument('--steps', type=int, default=2000); ap.add_argument('--run-dir', type=Path, default=Path(__file__).resolve().parents[1] / 'runs/classical')
ap.add_argument('--platform', default='CPU', help='CPU, OpenCL or CUDA'); ap.add_argument('--system', type=Path); ap.add_argument('--pdb', type=Path); ap.add_argument('--timestep-fs', type=float, default=0.25)
a = ap.parse_args()
import openmm as mm, openmm.app as app, openmm.unit as u
sysf = a.system or a.run_dir / 'solvated/R/system.xml.gz'; pdbf = a.pdb or a.run_dir / 'solvated/R/short_run/final.pdb'
sy = mm.XmlSerializer.deserialize((gzip.decompress(sysf.read_bytes()) if sysf.suffix == '.gz' else sysf.read_bytes()).decode()); pf = app.PDBFile(str(pdbf))
integ = mm.LangevinMiddleIntegrator(303.15 * u.kelvin, 1 / u.picosecond, a.timestep_fs * u.femtoseconds)
plat = mm.Platform.getPlatformByName(a.platform)
props = {'Threads': str(a.threads)} if a.platform == 'CPU' else {'Precision': 'mixed'}
sim = app.Simulation(pf.topology, sy, integ, plat, props); sim.context.setPositions(pf.positions)
print(f'platform {a.platform}, {a.threads if a.platform == "CPU" else "GPU"}, {sy.getNumParticles()} particles', flush=True)
sim.step(max(a.steps // 10, 20))                         # warm-up
t0 = time.time(); sim.step(a.steps); dt = time.time() - t0; sps = a.steps / dt
print(f'{sps:.2f} steps/s ({1000*dt/a.steps:.0f} ms/step)')
for name, steps in (('equilibration (2.4 M steps)', 2.4e6), ('step 1 sampling (2.14 M steps, classical-system speed)', 2.14e6)):
    print(f'  {name}: {steps / sps / 3600:.0f} h = {steps / sps / 86400:.1f} days')
