"""Terminal print and log file of a PoseBusters run.

The ``bust`` command has two channels for people: the terminal (``--terminal``) and an optional log file
(``--log``). The log always gets the run header, the warnings (PoseBusters and RDKit) and the final summary, plus
the terminal print at the selected level.
"""

from __future__ import annotations

import logging
import sys
from collections.abc import Mapping
from pathlib import Path
from typing import Any, TextIO

from .diagnostics import create_diagnostic_output
from .output import OutputError
from .results import PoseResult, RunMetadata
from .scoring import FAIL, NO_SEVERITY, NOT_EVALUATED, PASS

logger = logging.getLogger(__name__)

SHORT = "short"
VERBOSE = "verbose"
DIAGNOSTIC = "diagnostic"
NONE = "none"
TERMINAL_LEVELS = (SHORT, VERBOSE, DIAGNOSTIC, NONE)


class TerminalPrinter:
    """Writes the human-readable run output to the terminal and, optionally, to a log file.

    The log file always receives the header, the warnings and the summary. The terminal print at the selected level is
    also written to the log, even when the terminal level is ``none``.
    """

    def __init__(
        self,
        level: str = SHORT,
        log_path: Path | None = None,
        overwrite: bool = False,
        stream: TextIO | None = None,
    ) -> None:
        """Prepare the printer.

        Args:
            level: ``short``, ``verbose``, ``diagnostic`` or ``none``.
            log_path: Optional text file that mirrors the print and receives the warnings.
            overwrite: Whether an existing log file may be replaced.
            stream: Terminal stream (``sys.stdout`` by default; resolved at call time so pytest can capture it).

        Raises:
            OutputError: If the log file exists and ``overwrite`` is false, or its directory is missing.
        """
        if level not in TERMINAL_LEVELS:
            raise OutputError(f"Unknown terminal level '{level}'. Use one of: {', '.join(TERMINAL_LEVELS)}.")
        self.level = level
        self.stream = sys.stdout if stream is None else stream
        self.log_path = Path(log_path) if log_path is not None else None
        self._log_file: TextIO | None = None
        self._log_handler: logging.Handler | None = None
        self._log_loggers: tuple[logging.Logger, ...] = ()
        self.number_poses = 0
        self.number_passed = 0
        self._severities: dict[str, int] = {}
        self._files: list[Path] = []

        if self.log_path is not None:
            if not self.log_path.parent.is_dir():
                raise OutputError(f"Log directory {self.log_path.parent} does not exist.")
            if self.log_path.exists() and not overwrite:
                raise OutputError(f"Log file already exists: {self.log_path}. Use --overwrite to replace it.")
            self._log_file = open(self.log_path, "w", encoding="utf-8")

    def __enter__(self) -> TerminalPrinter:
        """Start capturing PoseBusters and RDKit warnings into the log file.

        RDKit is already routed to the Python logger at import time (see `posebusters.tools.logging`); this only
        attaches a file handler.
        """
        if self._log_file is not None:
            self._log_handler = logging.StreamHandler(self._log_file)
            self._log_handler.setLevel(logging.WARNING)
            self._log_handler.setFormatter(logging.Formatter("%(levelname)s %(name)s: %(message)s"))
            self._log_loggers = (logging.getLogger("posebusters"), logging.getLogger("rdkit"))
            for log in self._log_loggers:
                log.addHandler(self._log_handler)
        return self

    def __exit__(self, *exc: object) -> None:
        """Stop capturing warnings and close the log file."""
        if self._log_handler is not None:
            for log in self._log_loggers:
                log.removeHandler(self._log_handler)
            self._log_handler.close()
            self._log_handler = None
            self._log_loggers = ()
        if self._log_file is not None:
            self._log_file.close()
            self._log_file = None

    def write_header(self, metadata: RunMetadata, config: Mapping[str, Any] | None = None) -> None:
        """Write the run header (version, mode, config hash, inputs)."""
        del config  # reserved for future use (e.g. listing selected checks)
        lines = [
            f"# posebusters {metadata.posebusters_version}",
            f"# mode: {metadata.mode}"
            + (f" (requested: {metadata.mode_requested})" if metadata.mode_requested else ""),
            f"# config: {metadata.config_file or '(built-in)'}",
            f"# config_hash: {metadata.config_hash}",
            f"# created_at: {metadata.created_at}",
        ]
        if metadata.top_n is not None:
            lines.append(f"# top_n: {metadata.top_n}")
        for index, inputs in enumerate(metadata.inputs):
            parts = [f"{name}={value}" for name, value in inputs.items() if value]
            lines.append(f"# input[{index}]: " + (", ".join(parts) if parts else "(empty)"))
        self._emit("\n".join(lines) + "\n", to_terminal=self.level != NONE)

    def write_pose(self, pose: PoseResult, config: Mapping[str, Any]) -> None:
        """Write one pose at the selected terminal level."""
        self.number_poses += 1
        self.number_passed += int(pose.summary.passed)
        severity = pose.summary.overall_severity
        self._severities[severity] = self._severities.get(severity, 0) + 1

        if self.level == NONE:
            # still mirror a short line into the log
            self._emit(_short_line(pose), to_terminal=False)
            return

        text = _short_line(pose)
        if self.level in {VERBOSE, DIAGNOSTIC}:
            text += _verbose_block(pose, config)
        if self.level == DIAGNOSTIC and pose.diagnostics:
            text += create_diagnostic_output(pose.key, list(pose.diagnostics))
        self._emit(text, to_terminal=True)

    def write_summary(self, files: list[Path] | None = None) -> None:
        """Write the final summary (counts and files written)."""
        self._files = list(files or [])
        lines = [
            "# summary",
            f"# poses: {self.number_poses}  passed: {self.number_passed}  "
            f"failed: {self.number_poses - self.number_passed}",
        ]
        if self._severities:
            counts = ", ".join(f"{level}={count}" for level, count in sorted(self._severities.items()))
            lines.append(f"# overall_severity: {counts}")
        if self._files:
            lines.append("# files: " + ", ".join(str(path) for path in self._files))
        self._emit("\n".join(lines) + "\n", to_terminal=self.level != NONE)

    def _emit(self, text: str, to_terminal: bool) -> None:
        if to_terminal:
            self.stream.write(text)
            self.stream.flush()
        if self._log_file is not None:
            self._log_file.write(text)
            self._log_file.flush()


def _short_line(pose: PoseResult) -> str:
    summary = pose.summary
    status = "PASS" if summary.passed else "FAIL"
    counts = f"{summary.number_passed}/{summary.number_checks} passed"
    if summary.number_not_evaluated:
        counts += f", {summary.number_not_evaluated} not evaluated"
    if summary.number_not_applicable:
        counts += f", {summary.number_not_applicable} not applicable"
    molecule = pose.molecule or "-"
    file_name = pose.inputs.get("mol_pred") or ""
    return (
        f"{file_name}\t{molecule}\t{pose.position}\t{status}\t"
        f"severity: {summary.overall_severity}\t({counts})\n"
    )


def _verbose_block(pose: PoseResult, config: Mapping[str, Any]) -> str:
    lines = []
    if pose.summary.categories:
        categories = ", ".join(f"{name}={level}" for name, level in pose.summary.categories.items())
        lines.append(f"  categories: {categories}")
    definitions = config.get("checks") or {}
    for check_id, result in pose.checks.items():
        if result.outcome == PASS and result.severity == NO_SEVERITY:
            continue
        label = definitions.get(check_id, {}).get("label") or definitions.get(check_id, {}).get("output") or check_id
        parts = [f"  {label}: {result.outcome}"]
        if result.severity and result.severity != NO_SEVERITY:
            parts.append(f"severity={result.severity}")
        if result.value is not None:
            parts.append(f"value={result.value}")
        if result.reason:
            parts.append(f"reason={result.reason}")
        if result.outcome == FAIL:
            parts[0] = f"  {label}: fail"
        elif result.outcome == NOT_EVALUATED:
            parts[0] = f"  {label}: not_evaluated"
        lines.append("  ".join(parts))
    return ("\n".join(lines) + "\n") if lines else ""


def needs_diagnostics(terminal: str, outfmt_extended: bool) -> bool:
    """Whether the run must compute atom-level diagnostics."""
    return terminal == DIAGNOSTIC or outfmt_extended
