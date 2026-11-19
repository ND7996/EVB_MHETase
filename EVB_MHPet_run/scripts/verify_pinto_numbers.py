#!/usr/bin/env python3
"""Check every number transcribed in reference/pinto2021_targets.json against the TEXT of the article and SI PDFs (not against my reading of them).
For each claim it searches the extracted text for the expected pattern, reports the page and a short context, and fails loudly if a claim is absent.
Figure-derived values cannot be verified this way and are reported separately. Usage: verify_pinto_numbers.py main.pdf si.pdf [out.json]"""
import json, re, sys, hashlib
from pathlib import Path
import pymupdf
main, si = sys.argv[1], sys.argv[2]; out = sys.argv[3] if len(sys.argv) > 3 else 'pinto2021_verification.json'
def pages(path):
    d = pymupdf.open(path); return [re.sub(r'\s+', ' ', p.get_text()).replace('\u2212', '-').replace('\u2013', '-') for p in d]
M, S = pages(main), pages(si)
claims = [  # (label, doc, regex on whitespace-normalised text; minus signs normalised to '-')
 ('leg1/overall rate-limiting barrier 19.35 +/- 0.15', M, r'19\.35 ± 0\.15'),
 ('TI2 depth relative to TS4 1.86 +/- 0.08', M, r'1\.86 ± 0\.08 kcal'),
 ('deacylation reaction free energy -10.46 +/- 0.04', M, r'ΔGdeacylation = -10\.46 ± 0\.04'),
 ('experimental TST estimate 15.71', M, r'15\.71 kcal'),
 ('Knott deacylation reaction free energy 2.6 +/- 0.07', M, r'2\.6 ± 0\.07'),
 ('acylation barrier 9.42 +/- 0.13', M, r'9\.42 ± 0\.13'),
 ('acylation reaction free energy -17.14 +/- 0.02', M, r'ΔGacylation = -17\.14 ± 0\.02'),
 ('TI1 depth 1.97 +/- 0.17', M, r'1\.97 ± 0\.17'),
 ('TI2 new C-O 1.47 +/- 0.04', M, r'1\.47 ± 0\.04 Å for the new O-C bond'),
 ('TI2 C-O(Ser225) 1.54 +/- 0.07', M, r'1\.54 ± 0\.07 Å for the O-C bond between the carbonyl group and Ser225'),
 ('TI2 C=O 1.31 +/- 0.03', M, r'1\.31 ± 0\.03 Å for the C'),
 ('temperature 303.15 K', M, r'303\.15 K'),
 ('QM region 147 atoms', M, r'enclosed 147 atoms'),
 ('half-life ~3 ps', M, r'half-life of about 3 ps'),
 ('umbrella windows 10 ps, first 4 ps equilibration', M, r'sampled for 10 ps'),
 ('SI: Asp492 protonated near TI2 (deprotonates His N-delta)', S, r'deprotonated by the negatively charged Asp492'),
 ('SI: His528 tautomer shift Ne-H to Nd-H', S, r'His528 shifts between tautomers'),
 ('SI: TI2 C-O 1.47 A (ONIOM)', S, r'd\(CTI2 - O1TI2\) = 1\.47 Å'),
 ('SI Table S3: Asp492 Hirshfeld -0.80 / -0.78 / -0.23', S, r'ASP 492 -0\.80 -0\.78 -0\.23'),
 ('SI Table S3: His528 Hirshfeld 0.13 / 0.50 / 0.23', S, r'HIS 528 0\.13 0\.50 0\.23'),
 ('SI Table S6: Arg229 +3.6', S, r'ARG 229 3\.6'), ('SI Table S6: Glu230 -2.3', S, r'GLU 230 -2\.3'), ('SI Table S5: His488 -2.4', S, r'HIS 488 -2\.4'),
 ('SI Table S4: Ala493 -3.3', S, r'ALA 493 -3\.3'), ('SI Table S5: Ser491 +2.2', S, r'SER 491 2\.2')]
res = []
for label, doc, rx in claims:
    hit = next(((i + 1, re.search(rx, t)) for i, t in enumerate(doc) if re.search(rx, t)), None)
    res.append({'claim': label, 'found': bool(hit), 'page': hit[0] if hit else None, 'context': (doc[hit[0] - 1][max(0, hit[1].start() - 40): hit[1].end() + 40] if hit else None)})
    print(('OK   ' if hit else 'MISSING ') + label + (f'  (p.{hit[0]})' if hit else ''))
json.dump({'main_pdf': main, 'si_pdf': si, 'main_sha256': hashlib.sha256(Path(main).read_bytes()).hexdigest(), 'si_sha256':hashlib.sha256(Path(si).read_bytes()).hexdigest(), 'verification_scope':'Pattern matches, not full semantic verification of composite claims. For example matching 10 ps alone does not verify the first-4-ps discard.', 'n_claims': len(res), 'n_found': sum(r['found'] for r in res), 'claims': res,
           'not_verifiable_by_text': ['AEI->TI2 reaction free energy ~ +11.4 (figure-read)', 'TI2->P reaction free energy ~ -21.8 (derived from it)']}, open(out, 'w'), indent=1)
sys.exit(0 if all(r['found'] for r in res) else 1)
