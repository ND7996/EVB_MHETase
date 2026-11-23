"""Provenance of a source PDF: SHA-256, size, page count, and whether it matches the file recorded in reference/source_pdf_hashes.json."""
import hashlib, json
from pathlib import Path
import pymupdf
REC = Path(__file__).resolve().parents[1] / 'reference/source_pdf_hashes.json'
def provenance(path, key=None):
    b = Path(path).read_bytes(); out = {'file': Path(path).name, 'sha256': hashlib.sha256(b).hexdigest(), 'bytes': len(b), 'pages': len(pymupdf.open(path))}
    if key and REC.exists():
        exp = json.loads(REC.read_text()).get(key, {}).get('sha256'); out['recorded_sha256'] = exp; out['matches_recorded_file'] = (exp == out['sha256']) if exp else None
    return out
