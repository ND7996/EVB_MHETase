#!/usr/bin/env python3
"""Export the prepared R / I / P states from runs/classical/solvated into the committed structures/ folder (gzip text, original gz files copied byte-for-byte),
and write structures/MANIFEST.json with SHA-256 of every file and of the decompressed content. Usage: python scripts/export_prepared_structures.py [--out structures]"""
import argparse, gzip, hashlib, json, shutil
from pathlib import Path
P = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser(); ap.add_argument('--run-dir', type=Path, default=P / 'runs/classical'); ap.add_argument('--out', type=Path, default=P / 'structures'); a = ap.parse_args()
sol = a.run_dir / 'solvated'
if a.out.exists(): raise SystemExit(f'Preserving existing {a.out}')
sha = lambda b: hashlib.sha256(b).hexdigest()
man = {'schema': 'mhetase_prepared_structures_v1', 'states': {}, 'files': {}}
def put(src, rel, gz):
    dst = a.out / rel; dst.parent.mkdir(parents=True, exist_ok=True)
    raw = src.read_bytes()
    if gz:
        dst = dst.with_name(dst.name + '.gz')
        with gzip.GzipFile(filename='', mode='wb', fileobj=open(dst, 'wb'), mtime=0, compresslevel=9) as f: f.write(raw)
    else: shutil.copyfile(src, dst)
    man['files'][str(dst.relative_to(a.out))] = {'sha256_file': sha(dst.read_bytes()), 'sha256_content': sha(raw), 'content_name': src.name, 'restore_to': str(src.relative_to(a.run_dir))}
for s in 'RIP':
    put(sol / s / 'start.cif', f'{s}/start.cif', True); put(sol / s / 'start.pdb', f'{s}/start.pdb', True)
    put(sol / s / 'short_run/final.pdb', f'{s}/relaxed_bounded.pdb', True); put(sol / s / 'system.xml.gz', f'{s}/system.xml.gz', False)
for m in ('R_to_I', 'I_to_P', 'R_to_P'): put(sol / f'{m}_indices.json.gz', f'maps/{m}_indices.json.gz', False)
for f in ('solvation_audit.json', 'I_provisional_audit.json'): put(sol / f, f'audits/{f}', False)
for f in sorted((a.run_dir / 'I_input').glob('*')): put(f, f'I_input/{f.name}', f.suffix in ('.pdb',))
(a.out / 'MANIFEST.json').write_text(json.dumps(man, indent=1)); print(f"exported {len(man['files'])} files to {a.out}")
