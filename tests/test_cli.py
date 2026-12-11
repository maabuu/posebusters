from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from posebusters.cli import _parse_args, _select_mode, bust, main
from posebusters.config_loader import ConfigError
from posebusters.output import OutputError

mols_table = "tests/conftest/sample_bust_docks_table.csv"
mol_pred_1ia1 = "tests/conftest/1IA1_TQ3/1IA1_TQ3_ligand.sdf"
mol_true_1ia1 = "tests/conftest/1IA1_TQ3/1IA1_TQ3_ligands.sdf"
mol_cond_1ia1 = "tests/conftest/1IA1_TQ3/1IA1_TQ3_no_ligand_no_solvent.pdb"


def test_parse_args() -> None:
    args = _parse_args([mol_pred_1ia1, "-l", mol_true_1ia1, "-p", mol_cond_1ia1, "--terminal", "verbose"])
    assert args.mol_pred[0] == Path(mol_pred_1ia1)
    assert args.mol_true == Path(mol_true_1ia1)
    assert args.mol_cond == Path(mol_cond_1ia1)
    assert args.terminal == "verbose"
    assert args.outfmt is None


def test_parse_output_options(tmp_path: Path) -> None:
    args = _parse_args([mol_pred_1ia1, "--output", str(tmp_path / "out.csv"), "--outfmt", "standard", "--overwrite"])
    assert args.output == tmp_path / "out.csv"
    assert args.outfmt == "standard"
    assert args.overwrite

    with pytest.raises(SystemExit):
        _parse_args([mol_pred_1ia1, "--outfmt", "extended"])
    with pytest.raises(SystemExit):
        _parse_args([mol_pred_1ia1, "--split-size", "10"])
    with pytest.raises(SystemExit):
        _parse_args([mol_pred_1ia1, "--mode", "custom"])
    with pytest.raises(SystemExit):
        _parse_args([mol_pred_1ia1, "--mode", "dock", "--config", mol_pred_1ia1])


def test_select_mode(tmp_path: Path) -> None:
    config = tmp_path / "custom.yml"
    assert _select_mode(None, ["mol_pred"]) == ("mol", None)
    assert _select_mode(None, ["mol_pred", "mol_cond"]) == ("dock", None)
    assert _select_mode(None, ["mol_pred", "mol_true", "mol_cond"]) == ("redock", None)
    assert _select_mode(None, ["mol_pred"], "regen_fast") == ("regen_fast", None)
    assert _select_mode(config, ["mol_pred"]) == ("custom", config)
    with pytest.raises(ValueError, match="requires a configuration file"):
        _select_mode(None, ["mol_pred"], "custom")


def test_bust_mols() -> None:
    bust([Path(mol_pred_1ia1)], Path(mol_true_1ia1), Path(mol_cond_1ia1), terminal="none")


def test_bust_table() -> None:
    bust(table=Path(mols_table), terminal="none")


def test_bust_csv_output(tmp_path: Path) -> None:
    output = tmp_path / "out.csv"
    bust([Path(mol_pred_1ia1)], mode="mol_fast", output=output, terminal="none")
    df = pd.read_csv(output)
    assert "pose.passed" in df.columns
    assert "sanitization.passed" in df.columns
    assert df.loc[0, "pose.passed"]


def test_bust_json_extended(tmp_path: Path) -> None:
    output = tmp_path / "out.json"
    bust([Path(mol_pred_1ia1)], mode="mol_fast", output=output, outfmt="extended", terminal="none")
    text = output.read_text(encoding="utf-8")
    assert '"output_version": 1' in text
    assert '"config_hash"' in text
    assert '"checks"' in text


def test_overwrite_required(tmp_path: Path) -> None:
    output = tmp_path / "out.csv"
    output.write_text("x", encoding="utf-8")
    with pytest.raises(OutputError, match="already exist"):
        bust([Path(mol_pred_1ia1)], mode="mol_fast", output=output, terminal="none")
    bust([Path(mol_pred_1ia1)], mode="mol_fast", output=output, overwrite=True, terminal="none")


def test_custom_config(tmp_path: Path) -> None:
    config = tmp_path / "custom.yml"
    config.write_text("base: mol\nselect: [mol_pred_loaded, sanitization]\n", encoding="utf-8")
    output = tmp_path / "out.csv"
    bust([Path(mol_pred_1ia1)], config=config, output=output, terminal="none")
    columns = list(pd.read_csv(output).columns)
    assert "mol_pred_loaded.passed" in columns
    assert "sanitization.passed" in columns
    assert "internal_energy.passed" not in columns


def test_terminal_and_log(tmp_path: Path, capsys) -> None:
    log = tmp_path / "run.log"
    bust([Path(mol_pred_1ia1)], mode="mol_fast", terminal="short", log=log, overwrite=True)
    captured = capsys.readouterr().out
    assert "config_hash:" in captured
    assert "PASS" in captured
    assert "config_hash:" in log.read_text(encoding="utf-8")


def test_main_exit_codes(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.setattr("sys.argv", ["bust"])
    with pytest.raises(SystemExit) as exit_info:
        main()
    assert exit_info.value.code == 2

    monkeypatch.setattr(
        "sys.argv",
        ["bust", mol_pred_1ia1, "--output", str(tmp_path / "missing" / "out.csv")],
    )
    with pytest.raises(SystemExit) as exit_info:
        main()
    assert exit_info.value.code == 2


def test_bust_none() -> None:
    with pytest.raises((ValueError, ConfigError)):
        bust()
