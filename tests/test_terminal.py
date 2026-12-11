"""Tests for the terminal print and log file."""

from __future__ import annotations

from io import StringIO
from pathlib import Path

from posebusters import PoseBusters
from posebusters.terminal import TerminalPrinter


def test_short_verbose_diagnostic(capsys) -> None:
    poses = list(PoseBusters("mol_fast").iter_results("tests/conftest/mol_PIP_wrong.sdf", extended=True))
    pose = poses[0]
    config = PoseBusters("mol_fast").config
    metadata = PoseBusters("mol_fast").metadata

    for level in ("short", "verbose", "diagnostic"):
        stream = StringIO()
        with TerminalPrinter(level=level, stream=stream) as printer:
            printer.write_header(metadata, config)
            printer.write_pose(pose, config)
            printer.write_summary()
        text = stream.getvalue()
        assert "config_hash:" in text
        assert "FAIL" in text
        if level != "short":
            assert "categories:" in text or "non-flatness" in text.lower() or "Non-aromatic" in text


def test_none_writes_only_to_log(tmp_path: Path) -> None:
    poses = list(PoseBusters("mol_fast").iter_results("tests/conftest/1IA1_TQ3/1IA1_TQ3_ligand.sdf"))
    config = PoseBusters("mol_fast").config
    metadata = PoseBusters("mol_fast").metadata
    log = tmp_path / "run.log"
    stream = StringIO()
    with TerminalPrinter(level="none", log_path=log, overwrite=True, stream=stream) as printer:
        printer.write_header(metadata, config)
        printer.write_pose(poses[0], config)
        printer.write_summary()
    assert stream.getvalue() == ""
    text = log.read_text(encoding="utf-8")
    assert "config_hash:" in text
    assert "PASS" in text
    assert "# summary" in text
