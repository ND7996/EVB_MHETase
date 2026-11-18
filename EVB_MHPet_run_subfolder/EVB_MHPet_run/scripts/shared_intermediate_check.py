#!/usr/bin/env python3
"""Shared-intermediate energy convention. The intermediate I is a diabat in BOTH legs, but each leg treats different bonds as reactive (leg 1: C1-Ow Morse, C1-O1 plain; leg 2: the reverse),
so the two scaffolds assign slightly different energies to the SAME structure. This evaluates V_I(leg 1) - V_I(leg 2) at given I geometries (each scaffold at its pure-I setting; the leg-1 scaffold uses R atom order,
so I positions are permuted through the R->I map). Both scaffolds omit the long-range dispersion correction, so that constant cancels in this difference. The result diagnoses whether the intermediate Hamiltonians match. A constant energy-zero difference cancels within a leg; a geometry-dependent difference requires validated ensemble reweighting, not adding this endpoint difference to a reaction free energy. Usage: shared_intermediate_check.py geom1.pdb [geom2.pdb ...]"""
import gzip, json, sys
from pathlib import Path
import numpy as np, openmm as mm, openmm.app as app, openmm.unit as u
P = Path(__file__).resolve().parents[1]; run = P / 'runs/classical'; KCAL = 4.184
R2I = {int(i): int(j) for i, j in json.load(gzip.open(run / 'solvated/R_to_I_indices.json.gz'))['pairs']}; N = len(R2I); perm = np.array([R2I[i] for i in range(N)])
sc1 = mm.XmlSerializer.deserialize((run / 'leg1_R_I_scaffold.xml').read_text()); sc2 = mm.XmlSerializer.deserialize((run / 'leg2_I_P_scaffold.xml').read_text()); plat = mm.Platform.getPlatformByName('CPU')
def energy(sc, pos, state, other):
    ctx = mm.Context(sc, mm.VerletIntegrator(1e-3), plat)
    for k, v in {f'lambda_{state}': 1.0, f'lambda_{other}': 0.0, f'evb_pme_g_{state}': 1.0, f'evb_pme_g_{other}': 0.0}.items(): ctx.setParameter(k, v)
    ctx.setPositions(pos * u.nanometer); return ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
rows = []
for g in sys.argv[1:]:
    x = np.array(app.PDBFile(g).positions.value_in_unit(u.nanometer)); e1 = energy(sc1, x[perm], 'I', 'R'); e2 = energy(sc2, x, 'I', 'P')
    rows.append({'geometry': g, 'V_I_leg1_kJ': e1, 'V_I_leg2_kJ': e2, 'V_I_leg1_minus_leg2_kcal_mol': round((e1 - e2) / KCAL, 3)}); print(json.dumps(rows[-1]), flush=True)
(run / 'shared_intermediate_check.json').write_text(json.dumps({'interpretation': 'Endpoint energy comparison only; not an ensemble free-energy correction. No post-hoc offset should be added to a local barrier or reaction free energy.', 'note': 'both scaffolds lack the long-range dispersion correction, so it cancels; differences come from the different reactive-pair treatment of the same diabat', 'rows': rows}, indent=1))
