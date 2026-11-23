#!/usr/bin/env python3
"""Restore runs/classical/solvated/{R,I,P}, the index maps and I_input from the committed structures/ folder, so a fresh checkout can build scaffolds and sample
without re-running preparation. Verifies SHA-256 of every file before writing; refuses to overwrite an existing runs/classical/solvated.
Usage: python scripts/restore_prepared_structures.py [--structures structures] [--run-dir runs/classical]"""
import argparse, gzip, hashlib, json
from pathlib import Path
P = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser(); ap.add_argument('--structures', type=Path, default=P / 'structures'); ap.add_argument('--run-dir', type=Path, default=P / 'runs/classical'); a = ap.parse_args()
man = json.loads((a.structures / 'MANIFEST.json').read_text())
if (a.run_dir / 'solvated').exists(): raise SystemExit(f"Preserving existing {a.run_dir / 'solvated'}; move it away to restore.")
jobs = []
for rel, m in man['files'].items():
    f = a.structures / rel; raw = f.read_bytes()
    if hashlib.sha256(raw).hexdigest() != m['sha256_file']: raise SystemExit(f'Checksum mismatch (file): {rel}')
    content = gzip.decompress(raw) if (rel.endswith('.gz') and not m['restore_to'].endswith('.gz')) else raw
    if hashlib.sha256(content).hexdigest() != m['sha256_content']: raise SystemExit(f'Checksum mismatch (content): {rel}')
    jobs.append((a.run_dir / m['restore_to'], content))
for dst, content in jobs: dst.parent.mkdir(parents=True, exist_ok=True); dst.write_bytes(content)
print(f'restored {len(jobs)} files under {a.run_dir}; next: python scripts/build_two_leg_scaffolds.py --leg 1 ; --leg 2')
