"""Locate the EVBOpenMM source tree and put it on sys.path.

Search order (first hit wins):
  1. $EVBOPENMM_SRC (must be the ``src`` directory that contains ``evbopenmm/``)
  2. <project>/external/EVBOpenMM/src   (vendored snapshot, pinned revision recorded in
     external/EVBOpenMM_REVISION and checked against external/EVBOpenMM_src.SHA256SUMS)
  3. <project>/../EVBOpenMM/src          (sibling checkout)

``locate()`` returns the resolved path, sets $EVBOPENMM_SRC for child processes, and inserts the path at
the front of sys.path. ``verify_vendored()`` re-hashes the vendored sources against the manifest.
"""
import hashlib
import os
import sys
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
PINNED = 'dedf301eb9b0021a4be200327cea53f5b7f034c6'
VENDORED = PROJECT / 'external' / 'EVBOpenMM'


def _candidates():
    env = os.environ.get('EVBOPENMM_SRC')
    if env:
        yield 'EVBOPENMM_SRC', Path(env)
    yield 'vendored external/EVBOpenMM', VENDORED / 'src'
    yield 'sibling ../EVBOpenMM', PROJECT.parent / 'EVBOpenMM' / 'src'


def locate(required=True):
    for label, path in _candidates():
        path = path.expanduser().resolve()
        if (path / 'evbopenmm' / '__init__.py').is_file():
            os.environ['EVBOPENMM_SRC'] = str(path)
            if str(path) not in sys.path:
                sys.path.insert(0, str(path))
            return path
        if label == 'EVBOPENMM_SRC':
            raise SystemExit(f'EVBOPENMM_SRC={path} does not contain evbopenmm/__init__.py (it must be the src directory).')
    if required:
        raise SystemExit('EVBOpenMM source not found. Expected external/EVBOpenMM/src, ../EVBOpenMM/src or $EVBOPENMM_SRC. See RUN_ON_GPU.md.')
    return None


def verify_vendored():
    """Return (ok, message) for the vendored snapshot against its checksum manifest."""
    manifest = PROJECT / 'external' / 'EVBOpenMM_src.SHA256SUMS'
    if not manifest.is_file() or not VENDORED.is_dir():
        return False, 'no vendored snapshot/manifest'
    bad = []
    n = 0
    for line in manifest.read_text().splitlines():
        digest, rel = line.split(None, 1)
        f = VENDORED / rel.strip()
        n += 1
        if not f.is_file() or hashlib.sha256(f.read_bytes()).hexdigest() != digest:
            bad.append(rel.strip())
    return (not bad), (f'{n} files match the manifest' if not bad else f'{len(bad)} of {n} files differ: {bad[:5]}')


def revision():
    f = PROJECT / 'external' / 'EVBOpenMM_REVISION'
    return f.read_text().strip() if f.is_file() else None
