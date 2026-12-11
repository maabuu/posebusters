"""Result files: output format registry, validation before a run, and writers.

The type of a result file is deduced from its extension (case-insensitive):

- tables: ``.csv`` (written pose by pose), ``.feather`` and ``.xlsx``;
- dictionary: ``.json``;
- interactive report: ``.html``.

The content level is ``standard`` (one row or record per pose) or ``extended`` (also one row per check, the atom-level
diagnostics and the raw module outputs). ``auto`` means ``standard`` for tables and ``extended`` for json and html.
Only xlsx, json and html can hold the extended content.
"""

from __future__ import annotations

import csv
import importlib.util
import json
import logging
import math
from abc import ABC, abstractmethod
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from types import TracebackType
from typing import IO, Any

import pandas as pd

from .html_report import create_html_report
from .results import (
    OUTPUT_VERSION,
    PoseResult,
    RunMetadata,
    check_catalog,
    check_rows,
    diagnostic_rows,
    pose_dict,
    raw_outputs,
    record_columns,
    results_table,
    run_summary,
)

logger = logging.getLogger(__name__)

AUTO = "auto"
STANDARD = "standard"
EXTENDED = "extended"
OUTFMTS = (AUTO, STANDARD, EXTENDED)

XLSX_MAX_ROWS = 1_048_575
"""Data rows per Excel sheet (the header takes one of the 1,048,576 rows)."""
HTML_EXTENDED_WARNING = 500
JSON_EXTENDED_WARNING = 20_000
BUFFERED_WARNING = 200_000
"""Poses per file above which a warning recommends --split-size."""


class OutputError(ValueError):
    """Raised when a result file cannot be written as requested."""


@dataclass(frozen=True)
class OutputFormat:
    """A result file format."""

    extension: str
    kind: str
    levels: tuple[str, ...]
    streamed: bool
    dependency: str | None = None
    extra: str | None = None

    @property
    def auto(self) -> str:
        """Content level used for ``auto``."""
        return STANDARD if self.kind == "table" else EXTENDED


FORMATS: dict[str, OutputFormat] = {
    ".csv": OutputFormat(".csv", "table", (STANDARD,), streamed=True),
    ".feather": OutputFormat(".feather", "table", (STANDARD,), streamed=False, dependency="pyarrow", extra="feather"),
    ".xlsx": OutputFormat(".xlsx", "table", (STANDARD, EXTENDED), streamed=False, dependency="openpyxl", extra="xlsx"),
    ".json": OutputFormat(".json", "dict", (STANDARD, EXTENDED), streamed=False),
    ".html": OutputFormat(".html", "interactive", (STANDARD, EXTENDED), streamed=False),
}


@dataclass(frozen=True)
class OutputSpec:
    """A validated result file request."""

    path: Path
    format: OutputFormat
    outfmt: str
    split_size: int | None = None
    number_parts: int | None = None

    @property
    def extended(self) -> bool:
        """Whether the file holds the extended content."""
        return self.outfmt == EXTENDED

    def part_path(self, part: int) -> Path:
        """Path of one part of a split output: ``results.part0001.xlsx``."""
        return self.path.with_name(f"{self.path.stem}.part{part:04d}{self.path.suffix}")


def output_format(path: str | Path) -> OutputFormat:
    """Format of a result file, from its extension.

    Raises:
        OutputError: If the extension is not supported.
    """
    suffix = Path(path).suffix.lower()
    if suffix not in FORMATS:
        accepted = ", ".join(FORMATS)
        raise OutputError(f"Unknown output file type '{Path(path).suffix}' for {path}. Use one of: {accepted}.")
    return FORMATS[suffix]


def resolve_output(  # noqa: PLR0913
    path: str | Path,
    outfmt: str = AUTO,
    overwrite: bool = False,
    split_size: int | None = None,
    estimated_poses: int | None = None,
    number_checks: int = 0,
) -> OutputSpec:
    """Validate a result file request before running.

    Args:
        path: Result file path; its extension sets the format.
        outfmt: ``auto``, ``standard`` or ``extended``.
        overwrite: Whether existing files may be replaced.
        split_size: Maximum number of poses per file, or None for a single file.
        estimated_poses: Number of poses the run will check, used for the size checks.
        number_checks: Number of selected checks, used to estimate the rows of the extended tables.

    Returns:
        The validated output specification.

    Raises:
        OutputError: If the format, content level, dependency, destination or size is not valid.
    """
    path = Path(path)
    fmt = output_format(path)
    if outfmt not in OUTFMTS:
        raise OutputError(f"Unknown output content '{outfmt}'. Use one of: {', '.join(OUTFMTS)}.")
    level = fmt.auto if outfmt == AUTO else outfmt
    if level not in fmt.levels:
        compatible = ", ".join(ext for ext, f in FORMATS.items() if level in f.levels)
        raise OutputError(f"Output content '{level}' cannot be written to {fmt.extension} files. Use one of: {compatible}.")
    if fmt.dependency is not None and importlib.util.find_spec(fmt.dependency) is None:
        raise OutputError(
            f"Writing {fmt.extension} files needs the '{fmt.dependency}' package: pip install posebusters[{fmt.extra}]"
        )
    if split_size is not None and split_size < 1:
        raise OutputError("--split-size must be a positive number of poses.")
    if not path.parent.is_dir():
        raise OutputError(f"Output directory {path.parent} does not exist.")

    number_parts = None
    if split_size is not None and estimated_poses is not None:
        number_parts = max(1, math.ceil(estimated_poses / split_size))
    spec = OutputSpec(path=path, format=fmt, outfmt=level, split_size=split_size, number_parts=number_parts)

    if not overwrite:
        existing = _existing_outputs(spec)
        if existing:
            names = ", ".join(str(p) for p in existing[:3]) + (", ..." if len(existing) > 3 else "")  # noqa: PLR2004
            raise OutputError(f"Output file(s) already exist: {names}. Use --overwrite to replace them.")

    if estimated_poses is not None:
        _check_size(spec, estimated_poses, number_checks)
    return spec


def open_writer(spec: OutputSpec, config: Mapping[str, Any], metadata: RunMetadata) -> ResultWriter:
    """Writer for a validated output specification (splitting the output in parts if requested)."""
    if spec.split_size is not None:
        return SplittingWriter(spec, config, metadata)
    return _WRITERS[spec.format.extension](spec.path, spec, config, metadata)


class ResultWriter(ABC):
    """Writes pose results to one result file (or several parts).

    Use it as a context manager: if the run fails, the poses checked so far are still written and a warning says the
    file is incomplete.
    """

    def __init__(
        self, path: Path, spec: OutputSpec, config: Mapping[str, Any], metadata: RunMetadata, part: int | None = None
    ) -> None:
        """Prepare the writer of one file.

        Args:
            path: File to write.
            spec: Validated output specification.
            config: Compiled configuration.
            metadata: Metadata of the run.
            part: Part number of a split output, or None.
        """
        self.path = path
        self.spec = spec
        self.config = config
        self.metadata = metadata
        self.part = part
        self.number_poses = 0

    @abstractmethod
    def write(self, pose: PoseResult) -> None:
        """Add the result of one pose."""

    @abstractmethod
    def close(self) -> list[Path]:
        """Finish writing and return the files written."""

    def __enter__(self) -> ResultWriter:
        """Return the writer."""
        return self

    def __exit__(
        self, exc_type: type[BaseException] | None, exc: BaseException | None, traceback: TracebackType | None
    ) -> None:
        """Close the writer. If the run failed, warn that the files only contain the poses checked so far."""
        paths = self.close()
        if exc_type is not None and paths:
            logger.warning(
                "The run stopped with an error: %s contain(s) only the poses checked before it.",
                ", ".join(str(p) for p in paths),
            )

    def run_info(self) -> dict[str, Any]:
        """Run metadata with the part number of a split output."""
        info = self.metadata.as_dict()
        info["aggregation"] = dict(self.config.get("aggregation") or {})
        if self.part is not None:
            info["part"] = self.part
            info["number_parts"] = self.spec.number_parts
        return info


class CsvWriter(ResultWriter):
    """Standard rows, written as the poses are checked. No verdict and missing values are empty cells."""

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        """Open the file and write the header, which depends only on the configuration."""
        super().__init__(*args, **kwargs)
        self.columns = record_columns(self.config)
        self._file: IO[str] | None = open(self.path, "w", encoding="utf-8", newline="")
        self._csv = csv.writer(self._file)
        self._csv.writerow(self.columns)

    def write(self, pose: PoseResult) -> None:
        """Write the standard row of a pose."""
        self._csv.writerow([_csv_value(pose.record.get(column)) for column in self.columns])
        self.number_poses += 1

    def close(self) -> list[Path]:
        """Close the file."""
        if self._file is not None:
            self._file.close()
            self._file = None
        return [self.path]


class _BufferedWriter(ResultWriter):
    """Keeps the poses in memory and writes the file when closed."""

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        super().__init__(*args, **kwargs)
        self.poses: list[PoseResult] = []
        self._closed = False

    def write(self, pose: PoseResult) -> None:
        """Add the result of one pose."""
        self.poses.append(pose)
        self.number_poses += 1

    def close(self) -> list[Path]:
        """Write the file."""
        if not self._closed:
            self._closed = True
            self._dump()
        return [self.path]

    @abstractmethod
    def _dump(self) -> None: ...


class FeatherWriter(_BufferedWriter):
    """Standard rows with typed columns; the run metadata is stored as JSON in the schema metadata."""

    def _dump(self) -> None:
        import pyarrow as pa
        from pyarrow import feather

        df = results_table(self.poses, self.config).reset_index(drop=True)
        table = pa.Table.from_pandas(df, preserve_index=False)
        metadata = dict(table.schema.metadata or {})
        metadata[b"posebusters"] = json.dumps(self.run_info(), default=_json_default).encode("utf-8")
        feather.write_feather(table.replace_schema_metadata(metadata), str(self.path))


class XlsxWriter(_BufferedWriter):
    """Workbook with the sheets run, checks and poses, plus check_results, diagnostics and raw when extended."""

    def _dump(self) -> None:
        sheets: dict[str, pd.DataFrame] = {
            "run": pd.DataFrame(
                [{"key": key, "value": _cell(value)} for key, value in self.run_info().items()], columns=["key", "value"]
            ),
            "checks": pd.DataFrame(
                [{**check, "requires": ",".join(check["requires"])} for check in check_catalog(self.config)]
            ),
            "poses": results_table(self.poses, self.config).reset_index(drop=True),
        }
        if self.spec.extended:
            sheets["check_results"] = pd.DataFrame([row for pose in self.poses for row in check_rows(pose, self.config)])
            sheets["diagnostics"] = pd.DataFrame([row for pose in self.poses for row in diagnostic_rows(pose)])
            sheets["raw"] = pd.DataFrame(
                [
                    {"input.mol_pred": p.inputs.get("mol_pred"), "pose.molecule": p.molecule, "pose.position": p.position}
                    | raw_outputs(p)
                    for p in self.poses
                ]
            )
        for name, sheet in sheets.items():
            if len(sheet) > XLSX_MAX_ROWS:
                raise OutputError(
                    f"Sheet '{name}' of {self.path} would have {len(sheet)} rows, more than Excel allows "
                    f"({XLSX_MAX_ROWS}). Use --split-size to write fewer poses per file."
                )

        with pd.ExcelWriter(self.path, engine="openpyxl") as excel:
            for name, sheet in sheets.items():
                sheet.astype(object).where(sheet.notna(), None).to_excel(
                    excel, sheet_name=name, index=False, freeze_panes=(1, 0)
                )
                worksheet = excel.sheets[name]
                if worksheet.max_row > 1:
                    worksheet.auto_filter.ref = worksheet.dimensions


class JsonWriter(_BufferedWriter):
    """One document: output version, run metadata, check catalog, poses and summary."""

    def _dump(self) -> None:
        document = {
            "output_version": OUTPUT_VERSION,
            "run": self.run_info(),
            "checks": check_catalog(self.config),
            "poses": [pose_dict(pose, extended=self.spec.extended) for pose in self.poses],
            "summary": run_summary(self.poses),
        }
        with open(self.path, "w", encoding="utf-8") as file:
            json.dump(document, file, indent=2, ensure_ascii=False, allow_nan=False, default=_json_default)
            file.write("\n")


class HtmlWriter(_BufferedWriter):
    """Self-contained interactive report."""

    def _dump(self) -> None:
        html = create_html_report(
            self.poses, self.config, run_info=self.run_info(), extended=self.spec.extended, summary=run_summary(self.poses)
        )
        self.path.write_text(html, encoding="utf-8")


class SplittingWriter(ResultWriter):
    """Writes at most ``split_size`` poses per file, in numbered parts."""

    def __init__(self, spec: OutputSpec, config: Mapping[str, Any], metadata: RunMetadata) -> None:
        """Prepare the first part."""
        super().__init__(spec.path, spec, config, metadata)
        self._current: ResultWriter | None = None
        self._paths: list[Path] = []

    def write(self, pose: PoseResult) -> None:
        """Add a pose to the current part, starting a new part when it is full."""
        assert self.spec.split_size is not None
        if self._current is not None and self._current.number_poses >= self.spec.split_size:
            self._paths.extend(self._current.close())
            self._current = None
        if self._current is None:
            part = len(self._paths) + 1
            writer_class = _WRITERS[self.spec.format.extension]
            self._current = writer_class(self.spec.part_path(part), self.spec, self.config, self.metadata, part=part)
        self._current.write(pose)
        self.number_poses += 1

    def close(self) -> list[Path]:
        """Close the last part and return all parts."""
        if self._current is not None:
            self._paths.extend(self._current.close())
            self._current = None
        return list(self._paths)


_WRITERS: dict[str, type[ResultWriter]] = {
    ".csv": CsvWriter,
    ".feather": FeatherWriter,
    ".xlsx": XlsxWriter,
    ".json": JsonWriter,
    ".html": HtmlWriter,
}


def _existing_outputs(spec: OutputSpec) -> list[Path]:
    if spec.split_size is None:
        return [spec.path] if spec.path.exists() else []
    pattern = f"{spec.path.stem}.part[0-9][0-9][0-9][0-9]{spec.path.suffix}"
    return sorted(spec.path.parent.glob(pattern))


def _check_size(spec: OutputSpec, estimated_poses: int, number_checks: int) -> None:
    per_file = min(estimated_poses, spec.split_size or estimated_poses)
    extension = spec.format.extension
    if extension == ".xlsx":
        rows_per_pose = max(1, number_checks) if spec.extended else 1
        if per_file * rows_per_pose > XLSX_MAX_ROWS:
            raise OutputError(
                f"About {per_file * rows_per_pose} rows per Excel sheet are expected, more than Excel allows "
                f"({XLSX_MAX_ROWS}). Use --split-size {XLSX_MAX_ROWS // rows_per_pose} or less."
            )

    limit = None
    if spec.extended and extension == ".html":
        limit = HTML_EXTENDED_WARNING
    elif spec.extended and extension == ".json":
        limit = JSON_EXTENDED_WARNING
    elif not spec.format.streamed:
        limit = BUFFERED_WARNING
    if limit is not None and per_file > limit:
        logger.warning(
            "About %d poses will be written to each %s file, which may be slow or too large to open "
            "(recommended at most %d). Consider --split-size %d.",
            per_file,
            extension,
            limit,
            limit,
        )


def _csv_value(value: Any) -> str:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return ""
    if isinstance(value, float):
        return repr(value)
    return str(value)


def _cell(value: Any) -> Any:
    if isinstance(value, (list, tuple, dict)):
        return json.dumps(value, default=_json_default)
    return value


def _json_default(value: Any) -> Any:
    if hasattr(value, "item"):
        return value.item()
    if isinstance(value, Path):
        return str(value)
    return str(value)
