"""Shared pytest skip markers for backend-dependent tests."""

from __future__ import annotations

import pytest

from evbopenmm.scaas import is_scaas_cpp_backend_available

_SCAAS_CPP_AVAILABLE, _SCAAS_CPP_UNAVAILABLE_REASON = is_scaas_cpp_backend_available()

requires_scaas_cpp_backend = pytest.mark.skipif(
    not _SCAAS_CPP_AVAILABLE,
    reason=(
        "SCAAS cpp backend unavailable: "
        f"{_SCAAS_CPP_UNAVAILABLE_REASON or 'backend probe returned False'}"
    ),
)
"""Skip tests that require the native SCAAS C++ plugin to load at runtime.

The native plugin depends on a matching OpenMM ABI; on dev environments where
libOpenMMSCAAS.so fails to link against the active libOpenMM* libraries the
backend probe returns False and decorated tests are skipped rather than
reported as failures. This keeps CI signal focused on genuine regressions.

TODO: revisit the plugin ABI/build story so the backend is consistently
available in dev environments and these skips can be retired.
"""

__all__ = ["requires_scaas_cpp_backend"]
