from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
from typing import Iterable


def _print_section(title: str) -> None:
    print()
    print(f"## {title}")


def _run_command(command: list[str]) -> dict[str, object]:
    try:
        completed = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
        )
    except FileNotFoundError as exc:
        return {
            "command": command,
            "returncode": None,
            "stdout": "",
            "stderr": str(exc),
        }
    return {
        "command": command,
        "returncode": completed.returncode,
        "stdout": completed.stdout,
        "stderr": completed.stderr,
    }


def _path_strings(paths: Iterable[Path]) -> list[str]:
    return [str(path) for path in paths]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Print SCAAS/OpenMM environment diagnostics for cluster debugging."
    )
    parser.add_argument(
        "--json",
        type=Path,
        default=None,
        help="Optional path to also write the diagnostics payload as JSON.",
    )
    args = parser.parse_args(argv)

    payload: dict[str, object] = {
        "python": {
            "executable": sys.executable,
            "prefix": sys.prefix,
            "path_head": sys.path[:10],
        },
        "environment": {
            "CONDA_PREFIX": os.environ.get("CONDA_PREFIX"),
            "LD_LIBRARY_PATH": os.environ.get("LD_LIBRARY_PATH"),
            "OPENMM_PLUGIN_DIR": os.environ.get("OPENMM_PLUGIN_DIR"),
            "EVBOPENMM_SCAAS_PLUGIN_DIR": os.environ.get("EVBOPENMM_SCAAS_PLUGIN_DIR"),
            "EVBOPENMM_SCAAS_PLUGIN_LIBRARY": os.environ.get("EVBOPENMM_SCAAS_PLUGIN_LIBRARY"),
        },
    }

    import openmm

    payload["openmm"] = {
        "module_file": str(Path(openmm.__file__).resolve()),
        "version": getattr(getattr(openmm, "version", None), "version", None),
        "default_plugins_dir": openmm.Platform.getDefaultPluginsDirectory(),
    }

    import evbopenmm
    from evbopenmm import _scaas_cpp

    payload["evbopenmm"] = {
        "module_file": str(Path(evbopenmm.__file__).resolve()),
        "scaas_cpp_file": str(Path(_scaas_cpp.__file__).resolve()),
        "repo_root_guess": str(_scaas_cpp._repo_root()),
        "environment_plugin_directories": _path_strings(_scaas_cpp._environment_plugin_directories()),
        "environment_library_directories": _path_strings(_scaas_cpp._environment_library_directories()),
        "candidate_plugin_libraries": _path_strings(_scaas_cpp.candidate_plugin_libraries()[:40]),
        "found_plugin_library": None,
        "probe_scaas_plugin": None,
        "probe_reference_updater": None,
        "probe_bulk_parameter_updater": None,
        "probe_cuda_native_runtime": None,
    }

    found = _scaas_cpp.find_plugin_library()
    payload["evbopenmm"]["found_plugin_library"] = None if found is None else str(found)
    payload["evbopenmm"]["probe_scaas_plugin"] = _scaas_cpp.probe_scaas_plugin()
    payload["evbopenmm"]["probe_reference_updater"] = _scaas_cpp.probe_reference_updater()
    payload["evbopenmm"]["probe_bulk_parameter_updater"] = _scaas_cpp.probe_bulk_parameter_updater()
    payload["evbopenmm"]["probe_cuda_native_runtime"] = _scaas_cpp.probe_cuda_native_runtime()

    library_checks: dict[str, object] = {}
    for directory in _scaas_cpp._environment_library_directories():
        if not directory.exists():
            continue
        matches = sorted(directory.glob("libOpenMM.so*"))
        if matches:
            library_checks[str(directory)] = _path_strings(matches)
    payload["openmm_library_candidates"] = library_checks

    if found is not None:
        payload["plugin_ldd"] = _run_command(["ldd", str(found)])
        payload["plugin_readelf_dynamic"] = _run_command(["readelf", "-d", str(found)])

    _print_section("Python")
    print(json.dumps(payload["python"], indent=2))

    _print_section("Environment")
    print(json.dumps(payload["environment"], indent=2))

    _print_section("OpenMM")
    print(json.dumps(payload["openmm"], indent=2))

    _print_section("EVBOpenMM")
    print(json.dumps(payload["evbopenmm"], indent=2))

    _print_section("OpenMM Libraries")
    print(json.dumps(payload["openmm_library_candidates"], indent=2))

    if "plugin_ldd" in payload:
        _print_section("Plugin LDD")
        print(json.dumps(payload["plugin_ldd"], indent=2))

    if "plugin_readelf_dynamic" in payload:
        _print_section("Plugin Readelf")
        print(json.dumps(payload["plugin_readelf_dynamic"], indent=2))

    if args.json is not None:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(payload, indent=2) + "\n", encoding="ascii")
        print()
        print(f"Wrote JSON diagnostics to {args.json}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
