from __future__ import annotations

import importlib.util
import json
from pathlib import Path


def _load_checker():
    module_path = Path(__file__).resolve().parents[1] / "tools" / "scaas" / "validation" / "check_regression_report.py"
    spec = importlib.util.spec_from_file_location("scaas_validation_report_checker_test", module_path)
    module = importlib.util.module_from_spec(spec)
    assert spec is not None and spec.loader is not None
    spec.loader.exec_module(module)
    return module


def test_report_checker_accepts_soft_fail_by_default(tmp_path: Path) -> None:
    checker = _load_checker()
    report_path = tmp_path / "regression_report.json"
    report_path.write_text(
        json.dumps(
            {
                "status": "soft_failed",
                "accepted": True,
                "passed": False,
                "cases": {
                    "charged_single_ion": {
                        "status": "soft_failed",
                        "accepted": True,
                        "hard_failed_checks": [],
                        "soft_failed_checks": ["temperature_delta_k_abs_max"],
                    }
                },
            }
        ),
        encoding="utf-8",
    )

    assert checker.main([str(report_path)]) == 0
    assert checker.main([str(report_path), "--strict"]) == 1


def test_report_checker_fails_hard_fail(tmp_path: Path) -> None:
    checker = _load_checker()
    report_path = tmp_path / "regression_report.json"
    report_path.write_text(
        json.dumps(
            {
                "status": "failed",
                "accepted": False,
                "passed": False,
                "cases": {
                    "neutral_solute": {
                        "status": "failed",
                        "accepted": False,
                        "hard_failed_checks": ["temperature_delta_k_abs_max"],
                        "soft_failed_checks": [],
                    }
                },
            }
        ),
        encoding="utf-8",
    )

    assert checker.main([str(report_path)]) == 1
