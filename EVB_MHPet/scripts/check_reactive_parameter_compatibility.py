#!/usr/bin/env python3
"""Compare, FROM THE BUILT SCAFFOLD, the transferred literature Morse terms with the Amber/lab force-field harmonic terms for the same reactive bonds (the scaffold keeps the native
term as a shadow force gated by g_regular_ff), and check the unit conversions of the soft-pair terms against the literature record. Reports per pair and state: r0 and stiffness (kcal/mol/A^2, 0.5*k convention)
of Morse (2*De*alpha^2) vs force field, and the Morse energy at the force-field equilibrium length. Usage: check_reactive_parameter_compatibility.py leg_scaffold.xml S1 [--cif-dir runs/classical/evb_inputs]"""
import json, sys
from pathlib import Path
import numpy as np, openmm as mm, openmm.app as app, openmm.unit as unit
P = Path(__file__).resolve().parents[1]
sc_path, S1 = Path(sys.argv[1]), sys.argv[2]; cifdir = P / 'runs/classical/evb_inputs'
leg = '1' if S1 == 'R' else '2'
rec = json.loads((P / 'configs/reactive_parameters_literature_v1.json').read_text())
names = {a.index: f'{a.residue.name}{a.residue.id}:{a.name}' for a in app.PDBxFile(str(cifdir / f'{S1}.cif')).topology.atoms()}
sc = mm.XmlSerializer.deserialize(sc_path.read_text()); KJ = 4.184
forces = {i: f for i, f in enumerate(sc.getForces()) if isinstance(f, mm.CustomBondForce)}
def bonds(f): return [(f.getBondParameters(k)[0], f.getBondParameters(k)[1], list(f.getBondParameters(k)[2])) for k in range(f.getNumBonds())]
def by_expr(sub, state, maxn=40):
    return [(i, f) for i, f in forces.items() if sub in f.getEnergyFunction() and f'lambda_{state}' in f.getEnergyFunction() and f.getNumBonds() <= maxn][0][1]
S2 = 'I' if S1 == 'R' else 'P'; states = {S1: S1, S2: S2}
import gzip
def pairs_(name): return {int(a): int(b) for a, b in json.load(gzip.open(P / 'runs/classical/solvated' / name))['pairs']}
f12 = pairs_('R_to_I_indices.json.gz' if S1 == 'R' else 'I_to_P_indices.json.gz')
def native(state):
    sy = mm.XmlSerializer.deserialize(gzip.decompress((P / 'runs/classical/solvated' / state / 'system.xml.gz').read_bytes()).decode()); out = {}
    for f in sy.getForces():
        if isinstance(f, mm.HarmonicBondForce):
            for k in range(f.getNumBonds()):
                i, j, r0, kk = f.getBondParameters(k); out.setdefault((min(i, j), max(i, j)), []).append((float(r0.value_in_unit(unit.nanometer)), float(kk.value_in_unit(unit.kilojoule_per_mole / unit.nanometer ** 2))))
    return out
rows = []; print(f'scaffold: {sc_path.name}  (names from {S1} topology; native values from the state Systems, k in kcal/mol/A^2 with the 0.5*k convention)\n')
print(f"{'state':5} {'bond':38} {'r0 FF':>6} {'r0 Morse':>8} {'dr0':>6} {'k FF':>7} {'k Morse':>8} {'ratio':>6} {'E_Morse(r0_FF)':>14}")
for st in states:
    mor = by_expr('exp(-alpha', st); nat = native(st)
    for i, j, p in bonds(mor):
        r0, de, al = p; a, b = (i, j) if st == S1 else (f12[i], f12[j]); ent = [e for e in nat.get((min(a, b), max(a, b)), []) if abs(e[1]) > 0]
        de_k, al_A, r0_A = de / KJ, al / 10, r0 * 10; kM = 2 * de_k * al_A ** 2
        if not ent: print(f"{st:5} {names[i] + ' - ' + names[j]:38} no nonzero native harmonic term found"); continue
        r0ff, kff = ent[0]; kff_k = kff / (KJ * 100); r0ff_A = r0ff * 10; dE = de_k * (1 - np.exp(-al_A * (r0ff_A - r0_A))) ** 2
        print(f"{st:5} {names[i] + ' - ' + names[j]:38} {r0ff_A:6.3f} {r0_A:8.3f} {r0_A - r0ff_A:+6.3f} {kff_k:7.0f} {kM:8.0f} {kM / kff_k:6.2f} {dE:14.2f}" + (f'   [{len(ent)} native terms summed? using first]' if len(ent) > 1 else ''))
        rows.append({'state': st, 'bond': f'{names[i]} - {names[j]}', 'r0_FF_A': round(r0ff_A, 4), 'r0_Morse_A': round(r0_A, 4), 'k_FF': round(kff_k, 1), 'k_Morse': round(kM, 1), 'E_Morse_at_FF_r0_kcal': round(float(dE), 3)})
print('\nSoft-pair units: stored (A kJ/mol, B 1/nm) -> (kcal/mol, 1/A) vs literature record')
exp = [(p['softpair']['A_kcal_mol'], p['softpair']['B_per_A']) for p in rec['legs'][leg]['pairs'].values()]; bad = 0
for st in states:
    sp = by_expr('A * exp(-B * r)', st)
    for i, j, p in bonds(sp):
        A, B = p[0] / KJ, p[1] / 10; hit = any(abs(A - a) / a < 1e-4 and abs(B - b) / b < 1e-4 for a, b in exp); bad += (not hit)
        print(f"  {st:2} {names[i]} - {names[j]:22} A={A:9.1f} kcal/mol  B={B:5.2f} /A  matches a literature pair: {hit}  (soft-pair energy at 1.5 A: {A * np.exp(-B * 1.5):.2f}, at 2.5 A: {A * np.exp(-B * 2.5):.3f} kcal/mol)")
print('\nUNIT CONVERSION OF SOFT-PAIR TERMS: ' + ('OK' if bad == 0 else f'{bad} MISMATCHES'))
json.dump({'scaffold': sc_path.name, 'rows': rows, 'softpair_unit_check_ok': bad == 0}, open(sc_path.with_suffix('.compat.json'), 'w'), indent=1)
