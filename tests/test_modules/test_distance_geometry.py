from __future__ import annotations

import pandas as pd
import pytest
from rdkit.Chem.rdmolfiles import MolFromPDBFile

from posebusters.modules.distance_geometry import _clash_check, _two_bonds_to_angle, check_geometry


def test_check_geometry(mol_pm2):
    out = check_geometry(mol_pm2)
    assert out["results"]["bond_lengths_within_bounds"] is True
    assert out["results"]["bond_angles_within_bounds"] is True
    assert out["results"]["no_internal_clash"] is True


def test_clash_check():
    df = pd.DataFrame(
        {
            "distance": [1.0, 2.0, 3.0, 1.0, 1.0],
            "lower_bound": [2.0, 2.0, 2.0, 2.0, 2.0],
            "is_bond": [False, False, False, True, False],
            "is_angle": [False, False, False, False, True],
        }
    )
    # bonds and angles are ignored and only distances below the lower bound are errors
    assert _clash_check(df)["bound_percent_error"].tolist() == pytest.approx([-0.5, 0.0, 0.0])
    assert len(_clash_check(df[df["is_bond"]])) == 0


def test_two_bonds_to_angle():
    assert _two_bonds_to_angle((0, 1), (0, 1)) is None
    assert _two_bonds_to_angle((0, 1), (1, 0)) is None
    assert _two_bonds_to_angle((0, 1), (1, 2)) == (0, 1, 2)
    assert _two_bonds_to_angle((0, 1), (2, 1)) == (0, 1, 2)
    assert _two_bonds_to_angle((1, 0), (1, 2)) == (0, 1, 2)
    assert _two_bonds_to_angle((1, 0), (2, 1)) == (0, 1, 2)
    assert _two_bonds_to_angle((0, 1), (2, 3)) is None


def test_molecule_issue_80():
    """Test sanitizable molecule from issue 80 that causes a RunTime error in GetMoleculeBoundsMatrix."""

    mol = MolFromPDBFile("tests/conftest/mol_issue_80.pdb", removeHs=False, sanitize=True)
    assert mol is not None
    # should not raise an error
    check_geometry(mol)
