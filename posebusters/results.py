"""Structured PoseBusters results: run metadata, pose results and their tabular and dictionary views.

Every terminal renderer and output writer uses these views, so all formats show the same information:

- `pose_record`: the standard row of a pose (see `record_columns` for the column contract);
- `check_rows`: one row per pose and check;
- `diagnostic_rows`: one row per atom-level diagnostic;
- `raw_outputs`: the raw module outputs;
- `pose_dict`: the nested dictionary of a pose, for JSON.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd
from rdkit.Chem.rdchem import Mol

from .diagnostics import AtomRef, Diagnostic
from .scoring import (
    FAIL,
    PASS,
    STATUS_MODULE,
    CheckResult,
    PoseSummary,
    categories,
    evaluate_pose,
    is_missing,
    summarize_pose,
)

INPUT_NAMES = ("mol_pred", "mol_true", "mol_cond")
IN_MEMORY = "<rdkit.Mol>"
CHECK_FIELDS = ("passed", "outcome", "severity", "value", "reason")
OUTPUT_VERSION = 1

RawResult = tuple[str, str, Any]


@dataclass(frozen=True)
class RunMetadata:
    """Description of one PoseBusters run: version, configuration and inputs."""

    posebusters_version: str
    mode: str
    mode_requested: str | None
    config_file: str | None
    base_chain: tuple[str, ...]
    config_hash: str
    created_at: str
    inputs: tuple[dict[str, str | None], ...]
    top_n: int | None
    severity_levels: tuple[str, ...]

    @classmethod
    def from_config(
        cls,
        config: Mapping[str, Any],
        inputs: Iterable[Mapping[str, Any]] = (),
        mode_requested: str | None = None,
    ) -> RunMetadata:
        """Build the metadata of a run from its compiled configuration and inputs."""
        metadata = config.get("metadata") or {}
        return cls(
            posebusters_version=str(metadata.get("posebusters_version", "")),
            mode=str(metadata.get("mode", "")),
            mode_requested=mode_requested,
            config_file=metadata.get("config_file"),
            base_chain=tuple(metadata.get("base_chain") or ()),
            config_hash=str(metadata.get("config_hash", "")),
            created_at=datetime.now(timezone.utc).isoformat(timespec="seconds"),
            inputs=tuple({name: input_reference(row.get(name)) for name in INPUT_NAMES} for row in inputs),
            top_n=config.get("top_n"),
            severity_levels=tuple(config.get("severity_levels") or ()),
        )

    def as_dict(self) -> dict[str, Any]:
        """Metadata as a JSON-compatible dictionary."""
        data = asdict(self)
        data["base_chain"] = list(self.base_chain)
        data["inputs"] = [dict(row) for row in self.inputs]
        data["severity_levels"] = list(self.severity_levels)
        return data


@dataclass(frozen=True)
class PoseResult:
    """Results of all selected checks for one pose."""

    input_index: int
    inputs: dict[str, str | None]
    molecule: str
    position: int
    results: tuple[RawResult, ...]
    checks: dict[str, CheckResult]
    summary: PoseSummary
    record: dict[str, Any]
    diagnostics: tuple[Diagnostic, ...] = ()
    mol_pred: Mol | None = field(default=None, repr=False, compare=False)
    mol_cond: Mol | None = field(default=None, repr=False, compare=False)

    @property
    def key(self) -> tuple[str, str, int]:
        """Legacy identifier of the pose: (prediction file, molecule name, position)."""
        return (str(self.inputs.get("mol_pred") or ""), self.molecule, self.position)


def input_reference(value: Any) -> str | None:
    """How an input is reported: its path, ``<rdkit.Mol>`` for an in-memory molecule, or None."""
    if isinstance(value, Mol):
        return IN_MEMORY
    if value is None or is_missing(value):
        return None
    return str(Path(value)) if isinstance(value, Path) else str(value)


def build_pose_result(  # noqa: PLR0913
    config: Mapping[str, Any],
    input_index: int,
    inputs: Mapping[str, Any],
    molecule: str,
    position: int,
    results: Iterable[RawResult],
    diagnostics: Iterable[Diagnostic] = (),
    mol_pred: Mol | None = None,
    mol_cond: Mol | None = None,
) -> PoseResult:
    """Evaluate the checks of one pose and build its result."""
    results = tuple(results)
    references = {name: input_reference(inputs.get(name)) for name in INPUT_NAMES}
    checks = evaluate_pose(config, results)
    summary = summarize_pose(config, checks)
    record = _record(config, references, molecule, position, checks, summary)
    return PoseResult(
        input_index=input_index,
        inputs=references,
        molecule=molecule,
        position=position,
        results=results,
        checks=checks,
        summary=summary,
        record=record,
        diagnostics=tuple(diagnostics),
        mol_pred=mol_pred,
        mol_cond=mol_cond,
    )


def record_columns(config: Mapping[str, Any]) -> list[str]:
    """Columns of the standard row of a pose, which depend only on the configuration."""
    columns = [
        "run.posebusters_version",
        "run.mode",
        "run.config_hash",
        *(f"input.{name}" for name in INPUT_NAMES),
        "pose.molecule",
        "pose.position",
        "pose.passed",
        "pose.overall_severity",
        "pose.accuracy_grade",
        "pose.number_checks",
        "pose.number_passed",
        "pose.number_failed",
        "pose.number_not_evaluated",
        "pose.number_not_applicable",
        *(f"category.{name}" for name in categories(config)),
    ]
    for check_id in config.get("checks") or {}:
        columns.extend(f"{check_id}.{name}" for name in CHECK_FIELDS)
    return columns


def passed_columns(config: Mapping[str, Any]) -> list[str]:
    """Boolean columns of the standard row (``pose.passed`` and ``<check>.passed``)."""
    return ["pose.passed", *(f"{check_id}.passed" for check_id in config.get("checks") or {})]


def check_passed(result: CheckResult) -> bool | None:
    """True for a pass, False for a failure, None when there is no verdict (not evaluated or not applicable)."""
    if result.outcome == PASS:
        return True
    if result.outcome == FAIL:
        return False
    return None


def check_dict(result: CheckResult) -> dict[str, Any]:
    """Fields of one check result, with None for missing values."""
    return {
        "passed": check_passed(result),
        "outcome": result.outcome,
        "severity": result.severity,
        "value": _number(result.value),
        "reason": result.reason or None,
    }


def pose_record(pose: PoseResult) -> dict[str, Any]:
    """Standard row of a pose, with the columns of `record_columns`."""
    return dict(pose.record)


def check_rows(pose: PoseResult, config: Mapping[str, Any]) -> list[dict[str, Any]]:
    """One row per selected check of a pose."""
    definitions = config.get("checks") or {}
    return [
        {
            **_pose_keys(pose),
            "check": check_id,
            "label": definitions[check_id]["label"] or definitions[check_id]["output"],
            "category": definitions[check_id]["category"],
            "summary": definitions[check_id]["summary"],
            **check_dict(result),
        }
        for check_id, result in pose.checks.items()
    ]


def diagnostic_rows(pose: PoseResult) -> list[dict[str, Any]]:
    """One row per atom-level diagnostic of a pose, with one ``metric.<name>`` column per metric."""
    rows = []
    for diagnostic in pose.diagnostics:
        row = {
            **_pose_keys(pose),
            "check": diagnostic.check_id or None,
            "label": diagnostic.check,
            "kind": diagnostic.kind,
            "severity": diagnostic.severity or None,
            "ligand_atoms": ";".join(format_atom(atom) for atom in diagnostic.ligand_atoms) or None,
            "condition_atoms": ";".join(format_atom(atom) for atom in diagnostic.condition_atoms) or None,
        }
        row.update({f"metric.{name}": _scalar(value) for name, value in diagnostic.metrics.items()})
        rows.append(row)
    return rows


def raw_outputs(pose: PoseResult) -> dict[str, Any]:
    """Raw module outputs of a pose as ``raw.<module id>.<output>`` (and ``raw.<module id>.skipped`` reasons)."""
    raw: dict[str, Any] = {}
    for module, output, value in pose.results:
        if module == STATUS_MODULE:
            raw[f"raw.{output}.skipped"] = str(value)
        else:
            raw[f"raw.{module}.{output}"] = _scalar(value)
    return raw


def pose_dict(pose: PoseResult, extended: bool = False) -> dict[str, Any]:
    """Nested dictionary of a pose: inputs, verdict, categories and checks (plus diagnostics and raw outputs)."""
    summary = pose.summary
    data: dict[str, Any] = {
        "input": dict(pose.inputs),
        "pose": {
            "molecule": pose.molecule,
            "position": pose.position,
            "passed": summary.passed,
            "overall_severity": summary.overall_severity,
            "accuracy_grade": summary.accuracy_grade,
            "number_checks": summary.number_checks,
            "number_passed": summary.number_passed,
            "number_failed": summary.number_failed,
            "number_not_evaluated": summary.number_not_evaluated,
            "number_not_applicable": summary.number_not_applicable,
        },
        "categories": dict(summary.categories),
        "checks": {check_id: check_dict(result) for check_id, result in pose.checks.items()},
    }
    if extended:
        data["diagnostics"] = [diagnostic_dict(diagnostic) for diagnostic in pose.diagnostics]
        data["raw"] = {key.removeprefix("raw."): value for key, value in raw_outputs(pose).items()}
    return data


def diagnostic_dict(diagnostic: Diagnostic) -> dict[str, Any]:
    """Structured dictionary of an atom-level diagnostic."""
    return {
        "check": diagnostic.check_id or None,
        "label": diagnostic.check,
        "kind": diagnostic.kind,
        "severity": diagnostic.severity or None,
        "ligand_atoms": [_atom_dict(atom) for atom in diagnostic.ligand_atoms],
        "condition_atoms": [_atom_dict(atom) for atom in diagnostic.condition_atoms],
        "metrics": {name: _scalar(value) for name, value in diagnostic.metrics.items()},
    }


def run_summary(poses: Iterable[PoseResult]) -> dict[str, Any]:
    """Number of poses, poses passed and failed, and number of poses per overall severity."""
    poses = list(poses)
    severities: dict[str, int] = {}
    for pose in poses:
        severities[pose.summary.overall_severity] = severities.get(pose.summary.overall_severity, 0) + 1
    number_passed = sum(pose.summary.passed for pose in poses)
    return {
        "number_poses": len(poses),
        "number_passed": number_passed,
        "number_failed": len(poses) - number_passed,
        "overall_severity": severities,
    }


def check_catalog(config: Mapping[str, Any]) -> list[dict[str, Any]]:
    """Description of the selected checks: id, label, category, summary, requires, metric and module."""
    return [
        {
            "check": check_id,
            "label": check["label"] or check["output"],
            "category": check["category"],
            "summary": check["summary"],
            "requires": list(check["requires"]),
            "metric": check["metric"],
            "module": check["module"],
            "output": check["output"],
        }
        for check_id, check in (config.get("checks") or {}).items()
    ]


def results_table(poses: Iterable[PoseResult], config: Mapping[str, Any], raw: bool = False) -> pd.DataFrame:
    """Table of standard rows (and raw module outputs), indexed by (file, molecule, position).

    The ``passed`` columns use the nullable ``boolean`` dtype: True, False, or NA when there is no verdict.
    """
    poses = list(poses)
    records = [{**pose.record, **(raw_outputs(pose) if raw else {})} for pose in poses]
    columns = record_columns(config)
    if raw:
        columns += [c for c in dict.fromkeys(k for record in records for k in record) if c not in columns]
    df = pd.DataFrame.from_records(records, columns=columns)
    df = df.astype({column: "boolean" for column in passed_columns(config)})
    df.index = pd.MultiIndex.from_arrays(
        [df["input.mol_pred"], df["pose.molecule"], df["pose.position"]], names=["file", "molecule", "position"]
    )
    return df


def format_atom(atom: AtomRef) -> str:
    """Compact atom reference: ``index:element``, followed by the residue fields of protein atoms."""
    parts = [str(atom.index), atom.element]
    if atom.residue_name is not None:
        residue_number = "" if atom.residue_number is None else str(atom.residue_number)
        parts += [
            atom.residue_name,
            atom.chain_id or "",
            residue_number + (atom.insertion_code or ""),
            atom.atom_name or "",
        ]
    return ":".join(parts)


def _record(  # noqa: PLR0913
    config: Mapping[str, Any],
    inputs: Mapping[str, str | None],
    molecule: str,
    position: int,
    checks: Mapping[str, CheckResult],
    summary: PoseSummary,
) -> dict[str, Any]:
    metadata = config.get("metadata") or {}
    record: dict[str, Any] = {
        "run.posebusters_version": metadata.get("posebusters_version"),
        "run.mode": metadata.get("mode"),
        "run.config_hash": metadata.get("config_hash"),
        **{f"input.{name}": inputs.get(name) for name in INPUT_NAMES},
        "pose.molecule": molecule,
        "pose.position": position,
        "pose.passed": summary.passed,
        "pose.overall_severity": summary.overall_severity,
        "pose.accuracy_grade": summary.accuracy_grade,
        "pose.number_checks": summary.number_checks,
        "pose.number_passed": summary.number_passed,
        "pose.number_failed": summary.number_failed,
        "pose.number_not_evaluated": summary.number_not_evaluated,
        "pose.number_not_applicable": summary.number_not_applicable,
        **{f"category.{name}": level for name, level in summary.categories.items()},
    }
    for check_id, result in checks.items():
        record.update({f"{check_id}.{name}": value for name, value in check_dict(result).items()})
    return record


def _pose_keys(pose: PoseResult) -> dict[str, Any]:
    return {"input.mol_pred": pose.inputs.get("mol_pred"), "pose.molecule": pose.molecule, "pose.position": pose.position}


def _atom_dict(atom: AtomRef) -> dict[str, Any]:
    return {key: value for key, value in asdict(atom).items() if value is not None}


def _number(value: float | None) -> float | None:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return None
    return float(value)


def _scalar(value: Any) -> Any:
    """A JSON- and table-friendly version of a module output (None for missing values, str for other objects)."""
    if isinstance(value, bool) or value is None:
        return value
    if hasattr(value, "item") and not isinstance(value, (list, tuple, dict)):
        try:
            value = value.item()
        except (TypeError, ValueError):
            return str(value)
    if isinstance(value, (int, str)):
        return value
    if isinstance(value, float):
        return None if math.isnan(value) or math.isinf(value) else value
    if is_missing(value):
        return None
    return str(value)
