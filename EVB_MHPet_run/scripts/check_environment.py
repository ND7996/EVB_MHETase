#!/usr/bin/env python3
"""Pre-flight check for the GPU machine. Verifies imports, the EVBOpenMM checkout, the requested OpenMM platform, and that the platform reproduces the Reference platform on representative
force types the EVB scaffolds use (periodic PME NonbondedForce + cutoff CustomNonbondedForce + CustomBondForce with global parameters). A failure here means stop before sampling.
Usage: python scripts/check_environment.py --platform CUDA   (EVBOpenMM is found automatically: $EVBOPENMM_SRC, external/EVBOpenMM, ../EVBOpenMM)"""
import argparse, importlib, os, subprocess, sys
from pathlib import Path
import numpy as np
ap = argparse.ArgumentParser(); ap.add_argument('--platform', default='CUDA'); a = ap.parse_args(); ok = True
def say(label, good, detail=''):
    global ok; ok &= bool(good); print(f"[{'ok' if good else 'FAIL'}] {label} {detail}")
say('python', sys.version_info >= (3, 10), sys.version.split()[0])
for m in ('openmm', 'numpy', 'scipy', 'parmed', 'networkx', 'Bio'):
    try: mod = importlib.import_module(m); say(m, True, getattr(mod, '__version__', ''))
    except Exception as e: say(m, False, str(e))
import openmm as mm, openmm.unit as u
sys.path.insert(0, str(Path(__file__).resolve().parent))
import evbopenmm_locator as loc
src = loc.locate(required=False); say('EVBOpenMM source found', bool(src), str(src or ''))
if src:
    try:
        import evbopenmm; say('import evbopenmm', True, evbopenmm.__file__)
        if Path(src).resolve() == (loc.VENDORED / 'src').resolve():
            good, msg = loc.verify_vendored(); say('vendored EVBOpenMM matches checksum manifest', good, msg + f' (pinned revision {loc.revision()})')
            say('vendored revision is the pinned one', loc.revision() == loc.PINNED, str(loc.revision()))
        else:
            git = Path(src).resolve().parents[0] / '.git'
            if git.exists(): rev = subprocess.run(['git', '-C', str(git.parent), 'rev-parse', 'HEAD'], capture_output=True, text=True).stdout.strip(); say('EVBOpenMM revision', rev.startswith('dedf301'), f'{rev[:12]} (pinned: {loc.PINNED})')
            else: print(f'[note] no .git next to the source; confirm the checkout is revision {loc.PINNED}')
    except Exception as e: say('import evbopenmm', False, str(e))
names = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]; say(f'platform {a.platform} available', a.platform in names, f'(available: {names})')
def build():
    rng = np.random.default_rng(5); n = 60; L = 3.0; s = mm.System(); s.setDefaultPeriodicBoxVectors(mm.Vec3(L, 0, 0), mm.Vec3(0, L, 0), mm.Vec3(0, 0, L))
    nb = mm.NonbondedForce(); nb.setNonbondedMethod(mm.NonbondedForce.PME); nb.setCutoffDistance(1.0); nb.setEwaldErrorTolerance(5e-4)
    cn = mm.CustomNonbondedForce('lam*4*sqrt(e1*e2)*((0.5*(s1+s2)/r)^12-(0.5*(s1+s2)/r)^6)'); cn.addGlobalParameter('lam', 0.7); cn.addPerParticleParameter('s'); cn.addPerParticleParameter('e')
    cn.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic); cn.setCutoffDistance(1.0)
    cb = mm.CustomBondForce('lam*De*(1-exp(-a*(r-r0)))^2'); cb.addGlobalParameter('lam', 0.7); [cb.addPerBondParameter(x) for x in ('De', 'a', 'r0')]
    pos = []
    for i in range(n):
        s.addParticle(12.0); q = 0.4 if i % 2 == 0 else -0.4; nb.addParticle(q, 0.3, 0.5); cn.addParticle([0.3, 0.5]); pos.append(np.array([0.3+0.6*((i//2)%5), 0.3+0.8*((i//10)%3), 0.5+1.5*(i//30)]))
    for i in range(0, n, 2): cb.addBond(i, i + 1, [300.0, 20.0, 0.15]); nb.addException(i, i + 1, 0.0, 1.0, 0.0); cn.addExclusion(i, i + 1)
    for i in range(0, n, 2): pos[i + 1] = pos[i] + np.array([0.15, 0, 0])
    for f in (nb, cn, cb): s.addForce(f)
    return s, [mm.Vec3(*p) for p in pos] * u.nanometer
s, pos = build(); res = {}
for name in ('Reference', a.platform):
    if name not in names: continue
    try:
        props = {'Precision': 'mixed'} if name in ('CUDA', 'OpenCL') else {}
        ctx = mm.Context(s, mm.VerletIntegrator(1e-3), mm.Platform.getPlatformByName(name), props); ctx.setPositions(pos); st = ctx.getState(getEnergy=True, getForces=True)
        res[name] = (st.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole), st.getForces(asNumpy=True).value_in_unit(u.kilojoule_per_mole / u.nanometer))
        say(f'{name} finite energies/forces', np.isfinite(res[name][0]) and np.isfinite(res[name][1]).all())
        del ctx
    except Exception as e: say(f'{name} context with EVB force types', False, str(e)[:200])
if 'Reference' in res and a.platform in res and a.platform != 'Reference':
    dE = abs(res[a.platform][0] - res['Reference'][0]); dF = np.abs(res[a.platform][1] - res['Reference'][1]).max()
    say(f'{a.platform} reproduces Reference on the EVB force types', dE < 0.5 and dF < 5.0, f'(dE={dE:.4f} kJ/mol, max dF={dF:.3f} kJ/mol/nm)')
print('\nALL CHECKS PASSED' if ok else '\nPROBLEMS FOUND: do not start sampling until fixed'); sys.exit(0 if ok else 1)
