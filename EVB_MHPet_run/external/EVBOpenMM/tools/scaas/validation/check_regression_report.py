from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any


def load_report(path: str | Path) -> dict[str, Any]:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def build_summary(report: dict[str, Any]) -> str:
    lines = [
        f"status: {report.get('status')}",
        f"accepted: {report.get('accepted')}",
        f"passed: {report.get('passed')}",
        "cases:",
    ]
    cases = report.get("cases", {})
    for case_name, case in cases.items():
        status = case.get("status", "unknown")
        accepted = case.get("accepted")
        hard_failed = ", ".join(case.get("hard_failed_checks", [])) or "-"
        soft_failed = ", ".join(case.get("soft_failed_checks", [])) or "-"
        lines.append(
            f"  - {case_name}: status={status} accepted={accepted} hard_failed={hard_failed} soft_failed={soft_failed}"
        )
    return "\n".join(lines)


def exit_code_for_report(report: dict[str, Any], *, strict: bool) -> int:
    if strict:
        return 0 if bool(report.get("passed", False)) else 1
    return 0 if bool(report.get("accepted", False)) else 1


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Check a saved SCAAS regression report and return a CI-friendly exit code."
    )
    parser.add_argument("report", help="Path to analysis/regression_report.json.")
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Require status=passed. By default, accepted soft-fail reports return success.",
    )
    args = parser.parse_args(argv)

    report = load_report(args.report)
    print(build_summary(report))
    return exit_code_for_report(report, strict=bool(args.strict))


if __name__ == "__main__":
    raise SystemExit(main())
