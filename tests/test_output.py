"""Tests for result file validation and writers."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from posebusters import PoseBusters
from posebusters.output import (
    EXTENDED,
    STANDARD,
    OutputError,
    open_writer,
    resolve_output,
)
from posebusters.results import RunMetadata, record_columns


@pytest.fixture
def poses():
    return list(PoseBusters("mol_fast").iter_results("tests/conftest/1IA1_TQ3/1IA1_TQ3_ligand.sdf"))


@pytest.fixture
def buster():
    return PoseBusters("mol_fast")


def test_unknown_extension(tmp_path: Path) -> None:
    with pytest.raises(OutputError, match="Unknown output file type"):
        resolve_output(tmp_path / "out.tsv")


def test_case_insensitive_extension(tmp_path: Path) -> None:
    spec = resolve_output(tmp_path / "OUT.CSV")
    assert spec.format.extension == ".csv"
    assert spec.outfmt == STANDARD


def test_auto_levels(tmp_path: Path) -> None:
    assert resolve_output(tmp_path / "a.csv").outfmt == STANDARD
    assert resolve_output(tmp_path / "a.feather").outfmt == STANDARD
    assert resolve_output(tmp_path / "a.xlsx").outfmt == STANDARD
    assert resolve_output(tmp_path / "a.json").outfmt == EXTENDED
    assert resolve_output(tmp_path / "a.html").outfmt == EXTENDED


def test_incompatible_extended(tmp_path: Path) -> None:
    with pytest.raises(OutputError, match="cannot be written"):
        resolve_output(tmp_path / "a.csv", outfmt=EXTENDED)
    with pytest.raises(OutputError, match="cannot be written"):
        resolve_output(tmp_path / "a.feather", outfmt=EXTENDED)


def test_overwrite_and_missing_directory(tmp_path: Path) -> None:
    path = tmp_path / "out.csv"
    path.write_text("x", encoding="utf-8")
    with pytest.raises(OutputError, match="already exist"):
        resolve_output(path)
    resolve_output(path, overwrite=True)
    with pytest.raises(OutputError, match="does not exist"):
        resolve_output(tmp_path / "missing" / "out.csv")


def test_missing_dependency(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr("importlib.util.find_spec", lambda name: None if name == "openpyxl" else object())
    with pytest.raises(OutputError, match="openpyxl"):
        resolve_output(tmp_path / "out.xlsx")


def test_xlsx_row_limit(tmp_path: Path) -> None:
    with pytest.raises(OutputError, match="Excel"):
        resolve_output(tmp_path / "out.xlsx", outfmt=EXTENDED, estimated_poses=200_000, number_checks=20)


def test_size_warning(tmp_path: Path, caplog) -> None:
    with caplog.at_level("WARNING"):
        resolve_output(tmp_path / "out.html", outfmt=EXTENDED, estimated_poses=1000)
    assert any("split-size" in message.lower() for message in caplog.messages)


def test_split_naming(tmp_path: Path, buster, poses) -> None:
    path = tmp_path / "results.csv"
    spec = resolve_output(path, split_size=1, estimated_poses=len(poses), overwrite=True)
    metadata = RunMetadata.from_config(buster.config)
    with open_writer(spec, buster.config, metadata) as writer:
        for pose in poses:
            writer.write(pose)
        files = writer.close()
    assert files == [tmp_path / "results.part0001.csv"]
    assert files[0].exists()


def test_csv_roundtrip(tmp_path: Path, buster, poses) -> None:
    path = tmp_path / "out.csv"
    spec = resolve_output(path, overwrite=True)
    metadata = RunMetadata.from_config(buster.config)
    with open_writer(spec, buster.config, metadata) as writer:
        for pose in poses:
            writer.write(pose)
        writer.close()
    df = pd.read_csv(path)
    assert list(df.columns) == record_columns(buster.config)
    assert df.loc[0, "pose.passed"] == True  # noqa: E712
    assert df.loc[0, "run.config_hash"].startswith("sha256:")


def test_json_roundtrip(tmp_path: Path, buster, poses) -> None:
    import json

    path = tmp_path / "out.json"
    spec = resolve_output(path, outfmt=STANDARD, overwrite=True)
    metadata = RunMetadata.from_config(buster.config)
    with open_writer(spec, buster.config, metadata) as writer:
        for pose in poses:
            writer.write(pose)
        writer.close()
    document = json.loads(path.read_text(encoding="utf-8"))
    assert document["output_version"] == 1
    assert document["run"]["config_hash"].startswith("sha256:")
    assert document["poses"][0]["pose"]["passed"] == True  # noqa: E712
    assert "diagnostics" not in document["poses"][0]


def test_xlsx_extended_sheets(tmp_path: Path, buster) -> None:
    poses = list(
        PoseBusters("mol_fast").iter_results("tests/conftest/mol_PIP_wrong.sdf", extended=True)
    )
    path = tmp_path / "out.xlsx"
    spec = resolve_output(path, outfmt=EXTENDED, overwrite=True)
    metadata = RunMetadata.from_config(buster.config)
    with open_writer(spec, buster.config, metadata) as writer:
        for pose in poses:
            writer.write(pose)
        writer.close()
    sheets = pd.read_excel(path, sheet_name=None)
    assert {"run", "checks", "poses", "check_results", "diagnostics", "raw"} <= set(sheets)
    assert not sheets["poses"].empty


def test_feather_roundtrip(tmp_path: Path, buster, poses) -> None:
    path = tmp_path / "out.feather"
    spec = resolve_output(path, overwrite=True)
    metadata = RunMetadata.from_config(buster.config)
    with open_writer(spec, buster.config, metadata) as writer:
        for pose in poses:
            writer.write(pose)
        writer.close()
    df = pd.read_feather(path)
    assert "pose.passed" in df.columns
    assert df.loc[0, "pose.passed"] == True  # noqa: E712
