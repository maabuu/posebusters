import math
from pathlib import Path

from rdkit.Chem.rdmolfiles import MolFromMolFile, MolFromPDBFile, MolFromSmiles
from rdkit.Chem.rdmolops import AddHs, SanitizeMol

from posebusters import PoseBusters

mols_table = "tests/conftest/sample_bust_docks_table.csv"

mol_conf_2 = "tests/conftest/mol_1a30_clash_2.sdf"
mol_conf_3 = "tests/conftest/mol_1a30_clash_3.sdf"

mol_pred_1ia1 = "tests/conftest/1IA1_TQ3/1IA1_TQ3_ligand.sdf"
mol_true_1ia1 = "tests/conftest/1IA1_TQ3/1IA1_TQ3_ligands.sdf"
mol_cond_1ia1 = "tests/conftest/1IA1_TQ3/1IA1_TQ3_no_ligand_no_solvent.pdb"

mol_pred_1w1p = "tests/conftest/1W1P_GIO/1W1P_GIO_ligand.sdf"
mol_true_1w1p = "tests/conftest/1W1P_GIO/1W1P_GIO_ligands.sdf"
mol_cond_1w1p = "tests/conftest/1W1P_GIO/1W1P_GIO_protein.pdb"

mol_pred_7w2p = "tests/conftest/7W2P_8AI/7W2P_8AI_ligand.sdf"
mol_true_7w2p = "tests/conftest/7W2P_8AI/7W2P_8AI_ligands.sdf"
mol_cond_7w2p = "tests/conftest/7W2P_8AI/7W2P_8AI_no_ligand_no_solvent.pdb"

mol_single_h = "tests/conftest/mol_single_hydrogen.sdf"

mol_smaller = "tests/conftest/2HA2_SCK_2HA3_CHT/2HA2_SCK_2HA3_CHT_smaller_ligand.sdf"
mol_larger = "tests/conftest/2HA2_SCK_2HA3_CHT/2HA2_SCK_2HA3_CHT_larger_ligand.sdf"
mol_cond_smaller = "tests/conftest/2HA2_SCK_2HA3_CHT/2HA2_SCK_2HA3_CHT_smaller_receptor.pdb"

mol_true_5ze6 = "tests/conftest/5ze6/5ze6_true.mol2"
mol_pred_5ze6 = "tests/conftest/5ze6/5ze6_pred.sdf"
mol_cond_5ze6 = "tests/conftest/5ze6/5ze6_cond.pdb"

mol_true_sanity = "tests/conftest/sanity_error/true.sdf"
mol_pred_sanity = "tests/conftest/sanity_error/pred.sdf"
mol_cond_sanity = "tests/conftest/sanity_error/protein.pdb"

mol_true_sanity_2 = "tests/conftest/sanity_error_2/true.sdf"
mol_pred_sanity_2 = "tests/conftest/sanity_error_2/pred.sdf"
mol_cond_sanity_2 = "tests/conftest/sanity_error_2/protein.pdb"


def test_bust_redocks_1ia1() -> None:
    posebusters = PoseBusters("redock")
    df = posebusters.bust([mol_pred_1ia1], mol_true_1ia1, mol_cond_1ia1)
    assert df["pose.passed"].iloc[0] == True  # noqa: E712


def test_bust_redocks_1w1p() -> None:
    posebusters = PoseBusters("redock")
    df = posebusters.bust([mol_pred_1w1p], mol_true_1w1p, mol_cond_1w1p)
    assert df["pose.passed"].iloc[0] == True  # noqa: E712


def test_bust_redocks_5ze6() -> None:
    posebusters = PoseBusters("redock")
    df = posebusters.bust([mol_pred_5ze6], mol_true_5ze6, mol_cond_5ze6)
    assert df["mol_true_loaded.passed"].all()


def test_bust_docks() -> None:
    posebusters = PoseBusters("dock")
    df = posebusters.bust([mol_pred_1ia1], mol_cond=mol_cond_1ia1)
    assert df["pose.passed"].iloc[0] == True  # noqa: E712


def test_bust_mols() -> None:
    posebusters = PoseBusters("mol")
    df = posebusters.bust(mol_pred_1ia1)
    assert df["pose.passed"].iloc[0] == True  # noqa: E712
    df = posebusters.bust([mol_pred_1ia1])
    assert df["pose.passed"].iloc[0] == True  # noqa: E712


def test_bust_mol_rdkit() -> None:
    posebusters = PoseBusters(config="mol")
    mol = MolFromSmiles("C")
    df = posebusters.bust(mol)
    assert df["pose.passed"].iloc[0] == True  # noqa: E712
    df = posebusters.bust([mol])
    assert df["pose.passed"].iloc[0] == True  # noqa: E712


def test_bust_mols_hydrogen(threshold=7) -> None:
    posebusters = PoseBusters("mol")
    df = posebusters.bust([mol_single_h])
    # Flatness checks are not applicable; they do not count as passed.
    assert int(df["pose.number_passed"].iloc[0]) >= threshold


def test_bust_mols_consistency(atol=1e-6) -> None:
    posebusters = PoseBusters("mol")
    result_2 = posebusters.bust([mol_conf_2])
    posebusters = PoseBusters("mol")
    result_3 = posebusters.bust([mol_conf_2])
    for column in result_2.columns:
        if not column.endswith(".value"):
            continue
        v1, v2 = result_2[column].iloc[0], result_3[column].iloc[0]
        if v1 == v2 or (isinstance(v1, float) and math.isnan(v1)):
            continue
        assert abs(v1 - v2) < atol, f"{column}: {v1} != {v2}"


def test_bust_gen() -> None:
    posebusters = PoseBusters("gen")
    result = posebusters.bust(mol_pred=mol_larger, mol_true=mol_smaller, mol_cond=mol_cond_smaller, raw=True)
    assert result["sucos.value"].iloc[0] > 0.2


def test_bust_loaded_mols() -> None:
    posebuster = PoseBusters("redock")
    mol_pred = MolFromMolFile(mol_pred_1ia1)
    mol_true = MolFromMolFile(mol_true_1ia1)
    mol_cond = MolFromPDBFile(mol_cond_1ia1)
    df = posebuster.bust([mol_pred], mol_true, mol_cond)
    assert df["mol_pred_loaded.passed"].all()
    assert df["mol_true_loaded.passed"].all()
    assert df["mol_cond_loaded.passed"].all()


def test_check_energy_ratio_14gs_0(mol_pred_14gs_gen0):
    posebuster = PoseBusters("mol")
    df = posebuster.bust(mol_pred_14gs_gen0)
    assert df["mol_pred_loaded.passed"].all()
    assert not df["pose.passed"].isna().any()


def test_check_energy_ratio_1afs_87(mol_pred_1afs_gen87):
    posebuster = PoseBusters("mol")
    df = posebuster.bust(mol_pred_1afs_gen87)
    assert df["mol_pred_loaded.passed"].all()
    assert not df["pose.passed"].isna().any()


def test_check_energy_ratio_1afs_94(mol_pred_1afs_gen94):
    posebuster = PoseBusters("mol")
    df = posebuster.bust(mol_pred_1afs_gen94)
    assert df["mol_pred_loaded.passed"].all()
    assert not df["pose.passed"].isna().any()


def test_check_energy_ratio_1jn2_3(mol_pred_1jn2_gen3):
    posebuster = PoseBusters("mol")
    df = posebuster.bust(mol_pred_1jn2_gen3)
    assert df["mol_pred_loaded.passed"].all()
    assert not df["pose.passed"].isna().any()


def test_check_energy_ratio_1jn2_62(mol_pred_1jn2_gen62):
    posebuster = PoseBusters("mol")
    df = posebuster.bust(mol_pred_1jn2_gen62)
    assert df["mol_pred_loaded.passed"].all()
    assert not df["pose.passed"].isna().any()


def test_check_sanity():
    posebusters = PoseBusters("redock")
    df = posebusters.bust([mol_pred_sanity], mol_true_sanity, mol_cond_sanity, raw=True)
    assert df["mol_true_loaded.passed"].all()
    assert (df["rmsd.value"] < 3).all()


def test_check_sanity_2():
    posebusters = PoseBusters("redock")
    df = posebusters.bust([mol_pred_sanity_2], mol_true_sanity_2, mol_cond_sanity_2, raw=True)
    assert df["mol_true_loaded.passed"].all()
    assert (df["rmsd.value"] < 3).all()


def test_parallel_with_path():
    posebusters = PoseBusters("mol", max_workers=3)
    df = posebusters.bust(mol_pred=Path("tests/conftest/mol_1jn2_62_out.sdf"))
    assert df["mol_pred_loaded.passed"].all()


def test_parallel_with_mol(mol_pred_1jn2_gen62):
    posebusters = PoseBusters("mol", max_workers=3)
    df = posebusters.bust(mol_pred=mol_pred_1jn2_gen62)
    assert df["mol_pred_loaded.passed"].all()


def test_issue_67(mol_issue_67):
    buster = PoseBusters(config="mol", max_workers=0)
    pb_result = buster.bust([mol_issue_67], None, None)
    assert pb_result["bond_lengths.passed"].iloc[0]

    SanitizeMol(mol_issue_67, catchErrors=True)
    buster = PoseBusters(config="mol", max_workers=0)
    pb_result = buster.bust([mol_issue_67], None, None)
    assert pb_result["bond_lengths.passed"].iloc[0]

    mol_with_hs = AddHs(mol_issue_67)
    buster = PoseBusters(config="mol", max_workers=0)
    pb_result = buster.bust([mol_with_hs], None, None)
    assert pb_result["bond_lengths.passed"].iloc[0]


def test_parallel_preserves_order():
    path = Path("tests/conftest/mol_1jn2_62_out.sdf")
    sequential = PoseBusters("mol", max_workers=0).bust(mol_pred=path)
    parallel = PoseBusters("mol", max_workers=2, chunk_size=2).bust(mol_pred=path)
    assert list(sequential.index) == list(parallel.index)
    assert sequential["pose.passed"].tolist() == parallel["pose.passed"].tolist()


def test_dataframe_attrs_metadata():
    df = PoseBusters("mol").bust(mol_pred_1ia1)
    metadata = df.attrs["posebusters"]
    assert metadata["mode"] == "mol"
    assert metadata["config_hash"].startswith("sha256:")
    assert "posebusters_version" in metadata
