#!/usr/bin/env python3
"""Long-range dispersion correction of each state's classical System (E with correction minus E without, same positions and box). The EVB scaffolds omit this term (a custom LJ force has none);
for a constant-volume mapping run only DIFFERENCES between states matter, so this reports whether the correction differs between R, I and P. Usage: dispersion_correction_by_state.py"""
import gzip, json
from pathlib import Path
import numpy as np, openmm as mm, openmm.app as app, openmm.unit as u
P = Path(__file__).resolve().parents[1]; S = P / 'runs/classical/solvated'; out = {}
for st in 'RIP':
    pf = app.PDBFile(str(S / st / 'short_run/final.pdb')); sy = mm.XmlSerializer.deserialize(gzip.decompress((S / st / 'system.xml.gz').read_bytes()).decode())
    nb = [f for f in sy.getForces() if isinstance(f, mm.NonbondedForce)][0]; vals = []
    for flag in (True, False):
        nb.setUseDispersionCorrection(flag); ctx = mm.Context(sy, mm.VerletIntegrator(1e-3), mm.Platform.getPlatformByName('CPU')); ctx.setPositions(pf.positions)
        vals.append(ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)); del ctx
    out[st] = {'dispersion_correction_kJ_mol': vals[0] - vals[1]}; print(st, out[st], flush=True)
out['R-I_kcal_mol'] = (out['R']['dispersion_correction_kJ_mol'] - out['I']['dispersion_correction_kJ_mol']) / 4.184; out['I-P_kcal_mol'] = (out['I']['dispersion_correction_kJ_mol'] - out['P']['dispersion_correction_kJ_mol']) / 4.184
(S.parent / 'dispersion_correction_by_state.json').write_text(json.dumps(out, indent=1)); print({k: round(v, 4) for k, v in out.items() if k.endswith('kcal_mol')})
