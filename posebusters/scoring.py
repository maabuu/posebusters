"""Turn raw PoseBusters module results into check outcomes, severities, and category and overall summaries.

Each selected check gets:

- an outcome: ``pass``, ``fail``, ``not_evaluated`` (a required check did not pass, an input is missing, or the
  module could not compute the output) or ``not_applicable`` (nothing to check, see ``not_applicable_when``);
- a severity: one of the configured ``severity_levels`` or ``none``;
- the value of its ``metric`` and the reason it was not evaluated, if any.

Categories and the pose get the worst severity of their checks (``none`` if there is none).
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from typing import Any

import pandas as pd

PASS = "pass"
FAIL = "fail"
NOT_EVALUATED = "not_evaluated"
NOT_APPLICABLE = "not_applicable"
NO_SEVERITY = "none"

STATUS_MODULE = "__status__"
"""Module of the result entries recording why a module was skipped: ``(STATUS_MODULE, module_id, reason)``."""

_META_MODULES = (STATUS_MODULE,)


@dataclass(frozen=True)
class CheckResult:
    """Outcome and severity of one check for one pose."""

    outcome: str
    severity: str
    value: float | None = None
    reason: str = ""


def is_missing(value: Any) -> bool:
    """Whether a module output is missing (None, NaN or NA)."""
    if value is None or value is pd.NA:
        return True
    try:
        return bool(isinstance(value, float) and math.isnan(value)) or bool(pd.isna(value) is True)
    except (TypeError, ValueError):
        return False


def worst(levels: Iterable[str], order: list[str]) -> str:
    """Return the most severe of ``levels`` according to ``order`` (least to most severe), or ``none``."""
    ranked = [level for level in levels if level in order]
    return max(ranked, key=order.index) if ranked else NO_SEVERITY


def module_statuses(results: Iterable[tuple[str, str, Any]]) -> dict[str, str]:
    """Reasons modules were skipped, by module identifier."""
    return {key: str(value) for module, key, value in results if module == STATUS_MODULE}


class CheckEvaluator:
    """Evaluate the checks of a compiled configuration on the raw results of one pose."""

    def __init__(self, config: Mapping[str, Any], results: Iterable[tuple[str, str, Any]]) -> None:
        """Index the raw results.

        Args:
            config: Compiled configuration (see `posebusters.config_loader.load_config`).
            results: Raw results of one pose as ``(module id, output, value)`` tuples.
        """
        self.checks: Mapping[str, Mapping[str, Any]] = config.get("checks") or {}
        self.levels: list[str] = list(config.get("severity_levels") or [])
        aggregation = config.get("aggregation") or {}
        self.not_evaluated_level: str = aggregation.get("not_evaluated", "ignore")
        self.exclude: set[str] = set(aggregation.get("exclude_from_overall") or [])
        results = list(results)
        self.values: dict[tuple[str, str], Any] = {(m, k): v for m, k, v in results if m not in _META_MODULES}
        self.statuses = module_statuses(results)
        self._cache: dict[str, CheckResult] = {}

    def evaluate(self, check_id: str) -> CheckResult:
        """Outcome, severity, metric value and reason of one check."""
        if check_id not in self._cache:
            self._cache[check_id] = self._evaluate(self.checks[check_id])
        return self._cache[check_id]

    def blocking_requirements(self, check_id: str) -> list[str]:
        """Selected checks required by ``check_id`` that did not pass (or were not applicable)."""
        check = self.checks[check_id]
        return [
            required
            for required in check["requires"]
            if required in self.checks and self.evaluate(required).outcome not in (PASS, NOT_APPLICABLE)
        ]

    def evaluate_all(self) -> dict[str, CheckResult]:
        """Evaluate every selected check, in selection order."""
        return {check_id: self.evaluate(check_id) for check_id in self.checks}

    def _output(self, check: Mapping[str, Any], output: str) -> Any:
        return self.values.get((check["module"], output))

    def _not_evaluated(self, reason: str) -> CheckResult:
        level = self.not_evaluated_level if self.not_evaluated_level != "ignore" else NO_SEVERITY
        return CheckResult(outcome=NOT_EVALUATED, severity=level, reason=reason)

    def _evaluate(self, check: Mapping[str, Any]) -> CheckResult:
        status = self.statuses.get(check["module"])
        if status:
            return self._not_evaluated(status)

        blocking = self.blocking_requirements(check["id"])
        if blocking:
            return self._not_evaluated("requires:" + ",".join(blocking))

        value = self._metric(check)
        raw = self._output(check, check["output"])
        if is_missing(raw):
            return self._not_evaluated("not_computable")

        if check["not_applicable_when"] and all(
            self._matches(self._output(check, key), expected) for key, expected in check["not_applicable_when"].items()
        ):
            return CheckResult(outcome=NOT_APPLICABLE, severity=NO_SEVERITY, value=value)

        passed = bool(raw)
        band = self._band_level(check, value)
        if passed:
            grading = check["grading"]
            severity = band if grading and grading["grade_passes"] and band else NO_SEVERITY
            return CheckResult(outcome=PASS, severity=severity, value=value)

        base = next(
            (
                rule["level"]
                for rule in check["severity"]
                if all(self._matches(self._output(check, k), v) for k, v in rule["when"].items())
            ),
            check["severity"][-1]["level"],
        )
        return CheckResult(outcome=FAIL, severity=worst([base, band or base], self.levels), value=value)

    def _metric(self, check: Mapping[str, Any]) -> float | None:
        if check["metric"] is None:
            return None
        value = self._output(check, check["metric"])
        if is_missing(value):
            return None
        try:
            return float(value)
        except (TypeError, ValueError):
            return None

    def _band_level(self, check: Mapping[str, Any], value: float | None) -> str | None:
        grading = check["grading"]
        if not grading or value is None:
            return None
        if grading["direction"] == "max":
            matched = [band["level"] for band in grading["bands"] if value > band["above"]]
        else:
            matched = [band["level"] for band in grading["bands"] if value < band["below"]]
        return worst(matched, self.levels) if matched else None

    @staticmethod
    def _matches(actual: Any, expected: Any) -> bool:
        if is_missing(actual):
            return expected is None
        if isinstance(expected, bool):
            return bool(actual) is expected
        if isinstance(expected, (int, float)) and not isinstance(actual, str):
            try:
                return float(actual) == float(expected)
            except (TypeError, ValueError):
                return False
        return bool(actual == expected)


@dataclass(frozen=True)
class PoseSummary:
    """Verdict of one pose: pass/fail counts over the summary checks, and category and overall severities."""

    passed: bool
    overall_severity: str
    accuracy_grade: str | None
    number_checks: int
    number_passed: int
    number_failed: int
    number_not_evaluated: int
    number_not_applicable: int
    categories: dict[str, str]


def categories(config: Mapping[str, Any]) -> list[str]:
    """Categories of the selected checks, in selection order."""
    return list(dict.fromkeys(check["category"] for check in (config.get("checks") or {}).values()))


def evaluate_pose(config: Mapping[str, Any], results: Iterable[tuple[str, str, Any]]) -> dict[str, CheckResult]:
    """Evaluate every selected check of a pose, in selection order.

    Args:
        config: Compiled configuration (see `posebusters.config_loader.load_config`).
        results: Raw results of one pose as ``(module id, output, value)`` tuples.
    """
    return CheckEvaluator(config, results).evaluate_all()


def summarize_pose(config: Mapping[str, Any], checks: Mapping[str, CheckResult]) -> PoseSummary:
    """Summarize the evaluated checks of a pose.

    The pose passes if none of its summary checks (the pass/fail columns) failed. A category gets the worst severity
    of its checks, and the pose the worst severity of its categories, except the categories excluded from the overall
    severity, which are summarized in ``accuracy_grade`` (``None`` if no such check is selected).
    """
    definitions = config.get("checks") or {}
    levels = list(config.get("severity_levels") or [])
    exclude = set((config.get("aggregation") or {}).get("exclude_from_overall") or [])

    by_category: dict[str, list[str]] = {name: [] for name in categories(config)}
    for check_id, result in checks.items():
        by_category[definitions[check_id]["category"]].append(result.severity)
    category_levels = {name: worst(severities, levels) for name, severities in by_category.items()}

    summary = [result for check_id, result in checks.items() if definitions[check_id]["summary"]]
    excluded = [level for name, level in category_levels.items() if name in exclude]
    return PoseSummary(
        passed=not any(result.outcome == FAIL for result in summary),
        overall_severity=worst([level for name, level in category_levels.items() if name not in exclude], levels),
        accuracy_grade=worst(excluded, levels) if excluded else None,
        number_checks=len(summary),
        number_passed=sum(result.outcome == PASS for result in summary),
        number_failed=sum(result.outcome == FAIL for result in summary),
        number_not_evaluated=sum(result.outcome == NOT_EVALUATED for result in summary),
        number_not_applicable=sum(result.outcome == NOT_APPLICABLE for result in summary),
        categories=category_levels,
    )
