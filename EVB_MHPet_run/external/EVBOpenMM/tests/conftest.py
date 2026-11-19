"""Top-level pytest configuration for evbopenmm tests.

Responsibility: enforce the SCAAS-native-plugin skip convention.

Tests that invoke the native SCAAS cpp backend on a real
:class:`EVBSystem` — via ``evb.enable_scaas(...)`` or
``evb.attach_scaas(...)`` — must skip when the plugin is unavailable.
Forgetting to decorate such a test with ``@requires_scaas_cpp_backend``
would surface as a hard base-env failure instead of a graceful skip.
This conftest auto-stamps the marker based on test source inspection so
the convention is enforced, not merely documented.

Read-only queries like ``.get_scaas_diagnostics(...)`` and
``.disable_scaas(...)`` are intentionally not matched — they return
deterministic metadata for systems that never had SCAAS enabled and do
not require the cpp backend.

The heuristic is deliberately conservative:

- Match dotted method-call patterns only (``.enable_scaas(``). Bare name
  references, string literals, and stub class method ``def`` lines are
  ignored, which avoids false positives in monkeypatch-based tests
  (e.g. ``monkeypatch.setattr("evbopenmm.scaas.is_scaas_cpp_backend_available", ...)``)
  and test-double stubs that define ``def enable_scaas(...)``.
- Marker stamping is idempotent: if the decorator is already present,
  the second marker simply adds a redundant skipif with identical
  semantics. No harm; no need to detect.
"""

from __future__ import annotations

import inspect

from _backend_markers import requires_scaas_cpp_backend


_SCAAS_METHOD_CALL_PATTERNS = (
    ".enable_scaas(",
    ".attach_scaas(",
)


def pytest_collection_modifyitems(config, items):
    for item in items:
        test_function = getattr(item, "function", None)
        if test_function is None:
            continue
        try:
            source = inspect.getsource(test_function)
        except (OSError, TypeError):
            continue
        if any(pattern in source for pattern in _SCAAS_METHOD_CALL_PATTERNS):
            item.add_marker(requires_scaas_cpp_backend)
