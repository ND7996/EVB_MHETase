"""Shared helper: pull SN2_MORSE_PARAMETERS from tools/sn2/build_sn2_system.

Since PR #52 (mandatory reactive Morse) the SN2 fixture cannot be loaded
without ``reactive_morse_parameters``. The canonical placeholder values
live in ``tools/sn2/build_sn2_system.py``; this helper re-exports them
so tests don't need to duplicate the sys.path dance.
"""

from __future__ import annotations

import sys
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parent.parent
_TOOLS_SN2 = _REPO_ROOT / "tools" / "sn2"
if str(_TOOLS_SN2) not in sys.path:
    sys.path.insert(0, str(_TOOLS_SN2))

from build_sn2_system import SN2_MORSE_PARAMETERS  # noqa: E402

__all__ = ["SN2_MORSE_PARAMETERS"]
