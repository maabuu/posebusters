"""Tests for check outcomes, severities and aggregation."""

from __future__ import annotations

from typing import Any

import pytest

from posebusters.config_loader import load_config
from posebusters.scoring import (
    FAIL,
    NO_SEVERITY,
    NOT_APPLICABLE,
    NOT_EVALUATED,
    PASS,
    STATUS_MODULE,
    CheckEvaluator,
    evaluate_pose,
    summarize_pose,
    worst,
)

LEVELS = ["info", "warning", "error", "critical"]


def _config(checks: dict[str, Any], **extra: Any) -> dict[str, Any]:
    """Compile a self-contained configuration with one module ``m`` (no function validation)."""
    return load_config(
        {
            "version": 2,
            "base": None,
            "severity_levels": LEVELS,
            "modules": {"m": {"function": "f"}},
            "checks": {name: {"module": "m", "category": "cat", **check} for name, check in checks.items()},
            **extra,
        }
    )


def _results(**outputs: Any) -> list[tuple[str, str, Any]]:
    return [("m", key, value) for key, value in outputs.items()]


def test_worst() -> None:
    assert worst(["info", "error", "warning"], LEVELS) == "error"
    assert worst([], LEVELS) == NO_SEVERITY
    assert worst(["none", "unknown"], LEVELS) == NO_SEVERITY


def test_pass_and_fail() -> None:
    config = _config({"a": {"output": "ok", "severity": "warning"}})
    assert CheckEvaluator(config, _results(ok=True)).evaluate("a").outcome == PASS
    assert CheckEvaluator(config, _results(ok=True)).evaluate("a").severity == NO_SEVERITY
    result = CheckEvaluator(config, _results(ok=False)).evaluate("a")
    assert (result.outcome, result.severity) == (FAIL, "warning")


def test_max_bands() -> None:
    config = _config(
        {
            "a": {
                "output": "ok",
                "metric": "x",
                "severity": "warning",
                "grading": {
                    "direction": "max",
                    "bands": [{"above": 1, "level": "error"}, {"above": 2, "level": "critical"}],
                },
            }
        }
    )
    assert CheckEvaluator(config, _results(ok=False, x=0.5)).evaluate("a").severity == "warning"
    assert CheckEvaluator(config, _results(ok=False, x=1.5)).evaluate("a").severity == "error"
    assert CheckEvaluator(config, _results(ok=False, x=3.0)).evaluate("a").severity == "critical"
    assert CheckEvaluator(config, _results(ok=False, x=3.0)).evaluate("a").value == 3.0
    assert CheckEvaluator(config, _results(ok=True, x=3.0)).evaluate("a").severity == NO_SEVERITY


def test_min_bands_and_graded_passes() -> None:
    config = _config(
        {
            "a": {
                "output": "ok",
                "metric": "x",
                "severity": "error",
                "grading": {"direction": "min", "grade_passes": True, "bands": [{"below": 0.5, "level": "info"}]},
            }
        }
    )
    assert CheckEvaluator(config, _results(ok=True, x=0.9)).evaluate("a").severity == NO_SEVERITY
    assert CheckEvaluator(config, _results(ok=True, x=0.1)).evaluate("a").severity == "info"
    assert CheckEvaluator(config, _results(ok=False, x=0.1)).evaluate("a").severity == "error"


def test_conditional_severity() -> None:
    config = _config(
        {
            "a": {
                "output": "ok",
                "severity": [
                    {"when": {"cause": "minor"}, "level": "info"},
                    {"when": {"repairable": True}, "level": "warning"},
                    {"level": "critical"},
                ],
            }
        }
    )
    assert CheckEvaluator(config, _results(ok=False, cause="minor")).evaluate("a").severity == "info"
    assert CheckEvaluator(config, _results(ok=False, repairable=True)).evaluate("a").severity == "warning"
    assert CheckEvaluator(config, _results(ok=False, repairable=False)).evaluate("a").severity == "critical"


def test_requires_blocks_dependent_checks() -> None:
    config = _config(
        {
            "parent": {"output": "p", "severity": "warning"},
            "child": {"output": "c", "requires": ["parent"], "severity": "error"},
        }
    )
    evaluator = CheckEvaluator(config, _results(p=False, c=False))
    assert evaluator.blocking_requirements("child") == ["parent"]
    child = evaluator.evaluate("child")
    assert (child.outcome, child.severity, child.reason) == (NOT_EVALUATED, NO_SEVERITY, "requires:parent")
    assert CheckEvaluator(config, _results(p=True, c=False)).evaluate("child").outcome == FAIL


def test_missing_output_and_skipped_module() -> None:
    config = _config({"a": {"output": "ok"}})
    assert CheckEvaluator(config, _results(ok=None)).evaluate("a").reason == "not_computable"
    assert CheckEvaluator(config, _results(ok=float("nan"))).evaluate("a").reason == "not_computable"
    skipped = [(STATUS_MODULE, "m", "missing_input:mol_true")]
    result = CheckEvaluator(config, skipped).evaluate("a")
    assert (result.outcome, result.reason) == (NOT_EVALUATED, "missing_input:mol_true")


def test_not_applicable() -> None:
    config = _config({"a": {"output": "ok", "not_applicable_when": {"n": 0}}})
    assert CheckEvaluator(config, _results(ok=True, n=0)).evaluate("a").outcome == NOT_APPLICABLE
    assert CheckEvaluator(config, _results(ok=False, n=2)).evaluate("a").outcome == FAIL


@pytest.mark.parametrize(("policy", "expected"), [("ignore", "none"), ("warning", "warning")])
def test_not_evaluated_policy(policy: str, expected: str) -> None:
    config = _config({"a": {"output": "ok"}}, aggregation={"not_evaluated": policy})
    checks = evaluate_pose(config, _results(ok=None))
    summary = summarize_pose(config, checks)
    assert checks["a"].severity == expected
    assert summary.overall_severity == expected
    assert summary.number_not_evaluated == 1


def test_summarize_pose_aggregation() -> None:
    config = load_config(
        {
            "version": 2,
            "base": None,
            "severity_levels": LEVELS,
            "aggregation": {"exclude_from_overall": ["accuracy"]},
            "modules": {"m": {"function": "f"}},
            "checks": {
                "a": {"module": "m", "output": "a", "category": "geometry", "severity": "warning"},
                "b": {"module": "m", "output": "b", "category": "geometry", "severity": "error"},
                "c": {"module": "m", "output": "c", "category": "composition", "severity": "info"},
                "r": {"module": "m", "output": "r", "category": "accuracy", "severity": "critical"},
            },
        }
    )
    checks = evaluate_pose(config, _results(a=False, b=False, c=True, r=False))
    summary = summarize_pose(config, checks)
    assert checks["a"].outcome == FAIL
    assert checks["c"].outcome == PASS
    assert summary.categories["geometry"] == "error"
    assert summary.categories["composition"] == NO_SEVERITY
    assert summary.overall_severity == "error"
    assert summary.accuracy_grade == "critical"
    assert summary.number_not_evaluated == 0
    assert not summary.passed
