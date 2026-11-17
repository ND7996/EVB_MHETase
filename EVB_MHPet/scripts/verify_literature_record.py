#!/usr/bin/env python3
"""Compare two supplied numeric transcriptions and check local-curvature arithmetic.
This does not read the original ESI and is NOT independent source verification.
Agreement of local harmonic/Morse curvature does not validate dissociation,
proton transfer, soft-pair repulsion or OPLS-to-Amber transferability.
Source claimed by the handoff: DOI 10.1039/C6OB00060F, Tables S5/S8.
"""
import json, sys
from pathlib import Path
P = Path(__file__).resolve().parents[1]; rec = json.loads((P / 'configs/reactive_parameters_literature_v1.json').read_text())
S8 = {25: (80.00, 2.0, 1.4100), 26: (80.00, 2.0, 1.3800), 27: (284.7, 1.2, 1.0100), 28: (245.8, 1.5, 0.9572)}          # ESI Table S8: ED (kcal/mol), alpha, r0 (A)
S8_HARM = {6: (640, 1.4100), 8: (428, 1.3270), 9: (1140, 1.2290), 13: (868, 1.0100), 18: (1106, 0.9570), 20: (1106, 0.9450), 24: (640, 1.3800)}  # kb (kcal/mol/A^2, V=0.5 k dr^2), b (A)
S5 = {'CO4': (250, 1.7), 'H': (30, 2.8), 'NA': (180, 2.5), 'OS': (90, 2.0), 'OCRB': (90, 1.8), 'OH': (90, 2.0), 'OT3': (100, 2.8), 'OH2': (100, 2.8), 'O': (90, 2.2)}   # ESI Table S5: Ci, alpha_i
ok = True
def chk(label, a, b, tol=1e-6):
    global ok; good = abs(a - b) <= tol; ok &= good; print(('OK   ' if good else 'DIFF ') + f'{label}: record {a} vs ESI {b}')
for name, num in (('type26_C(ester)-O(water)_forming', 26), ('type25_generic_C-O', 25), ('type28_water_O-H', 28), ('type27_N(imidazole)-H', 27)):
    m = rec['morse_literature'][name]; de, al, r0 = S8[num]
    chk(f'{name} De', m['De_kcal_mol'], de); chk(f'{name} alpha', m['alpha_per_A'], al); chk(f'{name} r0', m['r0_A'], r0)
for name, key in (('CO4_ester_carbon', 'CO4'), ('H_transferred_proton', 'H'), ('NA_imidazole_N', 'NA'), ('OS_ester_alkoxy_O', 'OS'), ('OCRB_carboxylate_O', 'OCRB'), ('OT3_OH2_water_O', 'OT3'), ('O_carbonyl_O', 'O')):
    s = rec['softpair_literature_by_type'][name]; chk(f'{name} C', s['C'], S5[key][0]); chk(f'{name} a', s['a'], S5[key][1])
print('\nInternal consistency of the source (Morse stiffness 2*De*alpha^2 vs the same paper\'s OPLS harmonic k, kcal/mol/A^2):')
for num, harm in ((26, 24), (25, 6), (28, 18), (27, 13)):
    de, al, r0 = S8[num]; k = 2 * de * al ** 2; kh, rh = S8_HARM[harm]
    print(f'  Morse type {num}: 2*De*alpha^2 = {k:7.1f} ; harmonic type {harm}: k = {kh} (r0 {rh} vs Morse r0 {r0}) ; ratio {k / kh:.3f}')
print('\nALL TRANSCRIPTIONS AGREE' if ok else '\nDIFFERENCES FOUND'); sys.exit(0 if ok else 1)
