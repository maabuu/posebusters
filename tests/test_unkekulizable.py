"""Molecules that cannot be kekulized (an aromatic N-H written without its hydrogen) get graded, not rejected.

The molecule is built from the generic SMILES of 5-methylindole: no molecule file is used.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.rdchem import Mol

from posebusters import PoseBusters
from posebusters.cli import bust
from posebusters.modules.sanity import check_chemistry, check_radicals
from posebusters.tools.molecules import repair_kekulization, sanitize_with_fallback


def _unkekulizable_indole() -> Mol:
    """5-methylindole with 3D coordinates and aromatic bonds, without the hydrogen on the aromatic nitrogen."""
    mol = Chem.AddHs(Chem.MolFromSmiles("Cc1ccc2[nH]ccc2c1"))
    AllChem.EmbedMolecule(mol, randomSeed=42)
    block = Chem.MolToMolBlock(mol, kekulize=False)
    rwmol = Chem.RWMol(Chem.MolFromMolBlock(block, sanitize=False, removeHs=False))
    nitrogen = next(atom for atom in rwmol.GetAtoms() if atom.GetSymbol() == "N")
    hydrogen = next(atom.GetIdx() for atom in nitrogen.GetNeighbors() if atom.GetSymbol() == "H")
    rwmol.RemoveAtom(hydrogen)
    return rwmol.GetMol()


@pytest.fixture
def mol() -> Mol:
    return _unkekulizable_indole()


def test_molecule_cannot_be_sanitized(mol: Mol) -> None:
    with pytest.raises(Chem.KekulizeException):
        Chem.SanitizeMol(Chem.Mol(mol))


def test_check_chemistry_reports_repairable(mol: Mol) -> None:
    results = check_chemistry(mol)["results"]
    assert not results["passes_kekulization"]
    assert results["passes_valence_checks"]
    assert results["kekulization_repairable"]


def test_repair_kekulization(mol: Mol) -> None:
    repaired = repair_kekulization(mol)
    assert repaired is not None
    assert Chem.MolToSmiles(Chem.RemoveHs(repaired)) == Chem.CanonSmiles("Cc1ccc2[nH]ccc2c1")


def test_repair_ignores_valence_errors() -> None:
    mol = Chem.MolFromSmiles("C(C)(C)(C)(C)C", sanitize=False)
    assert repair_kekulization(mol) is None


def test_sanitize_with_fallback(mol: Mol) -> None:
    assert sanitize_with_fallback(mol, "none") == (None, "")
    sanitized, used = sanitize_with_fallback(mol, "no_kekulize")
    assert sanitized is not None and used == "no_kekulize"
    assert sum(atom.GetIsAromatic() for atom in sanitized.GetAtoms()) == 9
    sanitized, used = sanitize_with_fallback(mol, "repair")
    assert sanitized is not None and used == "repaired"


def test_check_radicals_does_not_mutate_input(mol: Mol) -> None:
    before = Chem.MolToMolBlock(mol, kekulize=False)
    flags = [atom.GetNoImplicit() for atom in mol.GetAtoms()]
    check_radicals(mol, sanitize_fallback="no_kekulize")
    check_radicals(mol)
    assert Chem.MolToMolBlock(mol, kekulize=False) == before
    assert [atom.GetNoImplicit() for atom in mol.GetAtoms()] == flags


def test_mol_mode_grades_unkekulizable_molecule(mol: Mol) -> None:
    before = Chem.MolToMolBlock(mol, kekulize=False)
    df = PoseBusters("mol").bust([mol])
    row = df.iloc[0]

    assert row["sanitization.passed"] == False  # noqa: E712
    assert row["sanitization.outcome"] == "fail"
    assert row["sanitization.severity"] == "warning"
    assert row["kekulization.severity"] == "warning"
    assert row["inchi_convertible.outcome"] == "not_evaluated"
    assert row["inchi_convertible.reason"] == "requires:kekulization"
    assert pd_isna(row["inchi_convertible.passed"])

    for check in ("bond_lengths", "bond_angles", "internal_steric_clash", "aromatic_ring_flatness", "internal_energy"):
        assert row[f"{check}.outcome"] == "pass", check

    assert row["category.representation"] == "warning"
    assert row["pose.overall_severity"] == "warning"
    assert row["pose.number_not_evaluated"] == 1
    assert Chem.MolToMolBlock(mol, kekulize=False) == before
    assert df.attrs["posebusters"]["config_hash"].startswith("sha256:")


def _write_sdf(mol: Mol, path: Path) -> Path:
    writer = Chem.SDWriter(str(path))
    writer.SetKekulize(False)
    writer.write(mol)
    writer.close()
    return path


def test_diagnostic_terminal(mol: Mol, tmp_path: Path, capsys) -> None:
    bust([_write_sdf(mol, tmp_path / "pose.sdf")], mode="mol", terminal="diagnostic")
    text = capsys.readouterr().out
    assert "severity: warning" in text
    assert "Sanitization" in text
    assert "requires:kekulization" in text


def test_html_report_shows_severity(mol: Mol, tmp_path: Path) -> None:
    output = tmp_path / "report.html"
    bust(
        [_write_sdf(mol, tmp_path / "pose.sdf")],
        mode="mol",
        output=output,
        outfmt="extended",
        terminal="none",
        overwrite=True,
    )
    html = output.read_text(encoding="utf-8")
    assert "<th>Severity</th>" in html
    assert "sev-warning" in html


def pd_isna(value) -> bool:
    import pandas as pd

    return bool(pd.isna(value))
