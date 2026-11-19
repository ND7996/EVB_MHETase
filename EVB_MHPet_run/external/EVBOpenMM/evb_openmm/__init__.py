"""Compatibility layer exposing the evbopenmm package under the legacy name."""

from __future__ import annotations

from pathlib import Path
import sys

_SRC_DIR = Path(__file__).resolve().parent.parent / "src"
if _SRC_DIR.exists():
    _src_str = str(_SRC_DIR)
    if _src_str not in sys.path:
        sys.path.insert(0, _src_str)

from evbopenmm import EVBSystem  # type: ignore  # noqa: E402

__all__ = ["EVBSystem"]
