"""Regression tests: the ``<check>.passed`` columns of every built-in mode must not change.

The expected tables in ``tests/conftest/expected_modes/`` were generated from public structures in
``tests/conftest/``. Regenerate them with ``uv run python tests/test_mode_regression.py`` only when a change of
results is intended.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import pytest

from posebusters import PoseBusters
from posebusters.results import passed_columns, record_columns

EXPECTED_DIR = Path("tests/conftest/expected_modes")

_ligands = [
    "tests/conftest/1IA1_TQ3/1IA1_TQ3_ligand.sdf",
    "tests/conftest/mol_1a30_clash_2.sdf",
    "tests/conftest/mol_disconnected_atoms.sdf",
    "tests/conftest/sanity_error/pred.sdf",
]
_dock = [
    ("tests/conftest/1IA1_TQ3/1IA1_TQ3_ligand.sdf", None, "tests/conftest/1IA1_TQ3/1IA1_TQ3_no_ligand_no_solvent.pdb"),
    ("tests/conftest/sanity_error/pred.sdf", None, "tests/conftest/sanity_error/protein.pdb"),
]
_gen = [
    (
        "tests/conftest/2HA2_SCK_2HA3_CHT/2HA2_SCK_2HA3_CHT_larger_ligand.sdf",
        "tests/conftest/2HA2_SCK_2HA3_CHT/2HA2_SCK_2HA3_CHT_smaller_ligand.sdf",
        "tests/conftest/2HA2_SCK_2HA3_CHT/2HA2_SCK_2HA3_CHT_smaller_receptor.pdb",
    ),
]
_redock = [
    (
        "tests/conftest/1IA1_TQ3/1IA1_TQ3_ligand.sdf",
        "tests/conftest/1IA1_TQ3/1IA1_TQ3_ligands.sdf",
        "tests/conftest/1IA1_TQ3/1IA1_TQ3_no_ligand_no_solvent.pdb",
    ),
    (
        "tests/conftest/sanity_error/pred.sdf",
        "tests/conftest/sanity_error/true.sdf",
        "tests/conftest/sanity_error/protein.pdb",
    ),
]

CASES: dict[str, list[tuple[str, str | None, str | None]]] = {
    "mol": [(p, None, None) for p in _ligands],
    "mol_fast": [(p, None, None) for p in _ligands],
    "dock": _dock,
    "dock_fast": _dock,
    "gen": _gen,
    "gen_fast": _gen,
    "redock": _redock,
    "redock_fast": _redock,
    "regen": [(p, t, None) for p, t, _ in _redock],
    "regen_fast": [(p, t, None) for p, t, _ in _redock],
}


def run_mode(mode: str) -> pd.DataFrame:
    """Run one built-in mode on its cases and return the passed columns as strings."""
    table = pd.DataFrame(CASES[mode], columns=["mol_pred", "mol_true", "mol_cond"])
    buster = PoseBusters(mode)
    df = buster.bust_table(table)
    columns = ["file", "molecule", "position", *passed_columns(buster.config)]
    out = df.reset_index()[columns]
    return out.astype(object).where(out.notna(), "NA").astype(str)


@pytest.mark.parametrize("mode", sorted(CASES))
def test_mode_pass_fail_columns_unchanged(mode: str) -> None:
    expected = pd.read_csv(EXPECTED_DIR / f"{mode}.csv", dtype=str, keep_default_na=False)
    observed = run_mode(mode)
    assert list(observed.columns) == list(expected.columns)
    pd.testing.assert_frame_equal(
        observed.sort_values(["file", "position"]).reset_index(drop=True),
        expected.sort_values(["file", "position"]).reset_index(drop=True),
        check_dtype=False,
    )


@pytest.mark.parametrize("mode", sorted(CASES))
def test_mode_standard_columns(mode: str) -> None:
    columns = record_columns(PoseBusters(mode).config)
    assert columns[0] == "run.posebusters_version"
    assert "pose.passed" in columns
    assert any(column.endswith(".passed") for column in columns)


if __name__ == "__main__":
    EXPECTED_DIR.mkdir(parents=True, exist_ok=True)
    for mode_name in sorted(CASES):
        run_mode(mode_name).to_csv(EXPECTED_DIR / f"{mode_name}.csv", index=False)
        print(f"wrote {mode_name}", file=sys.stderr)
