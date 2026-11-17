#!/usr/bin/env python3
"""Check the candidate parameter transcription, optionally against an actual ESI PDF.
Without --esi this compares typed numbers only; it is not source verification.
With --esi the parser checks selected table entries, not scientific transferability.
Near-equilibrium curvature agreement does not validate the reactive potential.
"""
import argparse, json, re, sys
from pathlib import Path
ap = argparse.ArgumentParser(); ap.add_argument('--esi', type=Path, default=None, help='the ESI PDF (c6ob00060f1.pdf): parse Tables S5/S8 from it and verify against it'); A = ap.parse_args()
P = Path(__file__).resolve().parents[1]; rec = json.loads((P / 'configs/reactive_parameters_literature_v1.json').read_text())
S8 = {25: (80.00, 2.0, 1.4100), 26: (80.00, 2.0, 1.3800), 27: (284.7, 1.2, 1.0100), 28: (245.8, 1.5, 0.9572)}          # ESI Table S8: ED (kcal/mol), alpha, r0 (A)
S8_HARM = {6: (640, 1.4100), 8: (428, 1.3270), 9: (1140, 1.2290), 13: (868, 1.0100), 18: (1106, 0.9570), 20: (1106, 0.9450), 24: (640, 1.3800)}  # kb (kcal/mol/A^2, V=0.5 k dr^2), b (A)
S5 = {'CO4': (250, 1.7), 'H': (30, 2.8), 'NA': (180, 2.5), 'OS': (90, 2.0), 'OCRB': (90, 1.8), 'OH': (90, 2.0), 'OT3': (100, 2.8), 'OH2': (100, 2.8), 'O': (90, 2.2)}   # ESI Table S5: Ci, alpha_i
ok = True
def esi_lines(path):
    import pymupdf
    out = []
    for page in pymupdf.open(path):
        words = sorted(page.get_text('words'), key=lambda w: (round(w[3] / 3), w[0])); cur, y = [], None
        for w in words:
            if y is None or abs(w[3] - y) > 3: (out.append(' '.join(cur)) if cur else None); cur, y = [], w[3]
            cur.append(w[4])
        if cur: out.append(' '.join(cur))
    return out
def parse_esi(path):
    L = esi_lines(path); txt = '\n'.join(L)
    i8 = max(i for i, l in enumerate(L) if l.startswith('Table S8')); i9 = next(i for i, l in enumerate(L) if i > i8 and l.startswith('Table S9'))
    s8 = {}; harm = {}
    for l in L[i8:i9]:
        m = re.match(r'^(2[5-8]) ([\d.]+) ([\d.]+) ([\d.]+)$', l.strip())
        if m: s8[int(m[1])] = (float(m[2]), float(m[3]), float(m[4]))
        m = re.match(r'^(\d+) (\d+) (\d\.\d+)$', l.strip())
        if m: harm[int(m[1])] = (float(m[2]), float(m[3]))
    i5 = max(i for i, l in enumerate(L) if l.startswith('Table S5')); i6 = next(i for i, l in enumerate(L) if i > i5 and l.startswith('Table S6')); s5 = {}
    for l in L[i5:i6]:
        m = re.match(r'^(CA|CO4|CT|CHMI|H|HA|HC|HC1|HC2|NA|O|OCRB|OH|OH1|OH2|OS|OS1|OT3) ([\d.]+) ([\d.]+) (\d+) ([\d.]+) ([\d.]+) ([\d.]+) ([\d.]+)$', l.strip())
        if m: s5[m[1]] = (float(m[4]), float(m[5]))
    return s8, harm, s5
def chk(label, a, b, tol=1e-6):
    global ok; good = abs(a - b) <= tol; ok &= good; print(('OK   ' if good else 'DIFF ') + f'{label}: record {a} vs ESI {b}')
if A.esi:
    p8, ph, p5 = parse_esi(A.esi); print(f'PARSED FROM {A.esi.name}: {len(p8)} Morse rows, {len(ph)} harmonic rows, {len(p5)} soft-pair rows')
    for k, v in S8.items(): chk(f'PDF vs typed transcription, Table S8 type {k}', max(abs(a - b) for a, b in zip(p8.get(k, (9e9,) * 3), v)), 0.0)
    for k, v in S5.items(): chk(f'PDF vs typed transcription, Table S5 {k}', max(abs(a - b) for a, b in zip(p5.get(k, (9e9, 9e9)), v)), 0.0)
    for k, v in S8_HARM.items(): chk(f'PDF vs typed transcription, Table S8 harmonic type {k}', max(abs(a - b) for a, b in zip(ph.get(k, (9e9, 9e9)), v)), 0.0)
    S8 = {k: p8[k] for k in S8}; S5 = {k: p5[k] for k in S5}; S8_HARM = {k: ph[k] for k in S8_HARM}      # from here on the record is compared with the PDF itself
else: print('NOTE: comparing supplied typed transcriptions only; NOT independently verified against a PDF. Run with --esi <c6ob00060f1.pdf>.')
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
