# SCAAS OpenMM Plugin

This directory contains the native plugin/runtime used by the supported
SCAAS `backend="cpp"` path.

Current status:
- Buildable OpenMM plugin library (`OpenMMSCAAS`).
- Placeholder `SCAASPolarizationForce` class.
- Phase 3 reference updater symbol (`scaas_reference_update`) for parity logic.
- Phase 4 bulk bond-parameter updater symbol (`scaas_bulk_set_polarization_bonds`).
- Full native force kernels are still pending later phases.
- The supported public runtime path is `backend="cpp"`; legacy backend aliases
  are no longer part of the public API.

## Build (Developer)

From repository root:

```bash
conda run -n openmm cmake -S plugins/scaas -B build/scaas-plugin
conda run -n openmm cmake --build build/scaas-plugin -j
```

On Linux, the resulting library is typically:
- `build/scaas-plugin/libOpenMMSCAAS.so`

Important:
- Rebuild the plugin whenever the target OpenMM environment changes major/minor
  version. Reusing a plugin built against an older OpenMM ABI will fail at load
  time even if the Python package imports correctly.

## Runtime Probe (Python helper)

Phase 2/3 helper module:
- `evbopenmm._scaas_cpp`

It can probe/load the plugin library path and call the reference updater
symbol used by the supported `backend=\"cpp\"` runtime path.

## Smoke Test (Developer / CI)

After building the plugin, the focused SCAAS plugin/runtime smoke suite is:

```bash
conda run -n openmm env \
  PYTHONPATH=src \
  EVBOPENMM_SCAAS_PLUGIN_DIR=$PWD/build/scaas-plugin \
  python -m pytest -q \
    tests/test_scaas_backend_phase1.py \
    tests/test_scaas_cpp_helper_phase2.py \
    tests/test_scaas_cpp_reference_parity.py \
    tests/test_scaas_tolerance_contract.py \
    tests/test_scaas_scale_gate_env.py \
    tests/test_scaas_shared_trajectory_compare.py \
    tests/test_scaas_validate_q6_parity.py \
    tests/test_scaas_lockstep_divergence.py
```

This is the same focused smoke coverage used by the GitHub Actions workflow.
It includes the `cpp`-only backend-surface checks that guard the current public contract.
