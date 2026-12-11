"""Tests for loading, merging, validating and compiling configurations."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from posebusters import PoseBusters
from posebusters.config_loader import (
    BUILTIN_MODES,
    ConfigError,
    config_hash,
    deep_merge,
    is_legacy,
    load_config,
)
from posebusters.posebusters import module_dict


def _write(path: Path, content: dict) -> Path:
    path.write_text(yaml.safe_dump(content), encoding="utf-8")
    return path


def _summary_outputs(config: dict) -> list[str]:
    return [output for module in config["modules"] for output in module["chosen_binary_test_output"]]


@pytest.mark.parametrize("mode", BUILTIN_MODES)
def test_builtin_modes_compile(mode: str) -> None:
    config = load_config(mode, functions=module_dict)
    assert config["version"] == 2
    assert config["modules"]
    assert config["checks"]
    assert sorted(config["execution_order"]) == list(range(len(config["modules"])))
    for module in config["modules"]:
        assert {"name", "function", "parameters", "chosen_binary_test_output", "rename_outputs"} <= set(module)


def test_fast_modes_disable_internal_energy() -> None:
    for mode in ("mol", "gen", "dock", "redock", "regen"):
        assert "internal_energy" in load_config(mode)["checks"]
        fast = load_config(f"{mode}_fast")["checks"]
        assert "internal_energy" not in fast
        assert set(fast) == set(load_config(mode)["checks"]) - {"internal_energy"}


def test_non_summary_checks_stay_out_of_table() -> None:
    config = load_config("mol")
    assert not config["checks"]["valence"]["summary"]
    assert "passes_valence_checks" not in _summary_outputs(config)
    assert "passes_rdkit_sanity_checks" in _summary_outputs(config)


def test_custom_overrides(tmp_path: Path) -> None:
    path = _write(
        tmp_path / "custom.yml",
        {
            "base": "mol",
            "disable": ["inchi_convertible", "internal_energy"],
            "modules": {"geometry": {"params": {"threshold_bad_bond_length": 0.3}}},
            "checks": {
                "bond_lengths": {"severity": "error"},
                "strict_bond_lengths": {
                    "module": "geometry",
                    "output": "bond_lengths_within_bounds",
                    "label": "Strict bond lengths",
                    "category": "internal_geometry",
                    "summary": False,
                },
            },
            "aggregation": {"not_evaluated": "warning"},
        },
    )
    config = load_config("custom", config_path=path, functions=module_dict)
    checks = config["checks"]

    assert "inchi_convertible" not in checks
    assert "internal_energy" not in checks
    assert "strict_bond_lengths" in checks  # new checks are selected
    assert checks["bond_lengths"]["severity"] == [{"when": {}, "level": "error"}]
    assert checks["bond_lengths"]["grading"]["bands"] == [{"above": 0.5, "level": "error"}]  # merged, not replaced
    geometry = next(m for m in config["modules"] if m["id"] == "geometry")
    default_geometry = next(m for m in load_config("mol")["modules"] if m["id"] == "geometry")
    assert geometry["parameters"]["threshold_bad_bond_length"] == 0.3
    assert geometry["parameters"]["threshold_clash"] == default_geometry["parameters"]["threshold_clash"]
    assert config["aggregation"]["not_evaluated"] == "warning"
    assert all(m["function"] != "inchi_convertible" for m in config["modules"])


def test_custom_select_and_enable(tmp_path: Path) -> None:
    path = _write(tmp_path / "select.yml", {"base": "mol", "select": ["mol_pred_loaded", "sanitization"]})
    assert list(load_config("custom", config_path=path)["checks"]) == ["mol_pred_loaded", "sanitization"]

    path = _write(tmp_path / "enable.yml", {"base": "mol", "enable": ["min_distance_protein"]})
    assert list(load_config("custom", config_path=path)["checks"])[-1] == "min_distance_protein"

    path = _write(tmp_path / "list.yml", {"base": "dock", "checks": ["mol_pred_loaded", "bond_lengths"]})
    assert list(load_config("custom", config_path=path)["checks"]) == ["mol_pred_loaded", "bond_lengths"]


def test_relative_base_chain(tmp_path: Path) -> None:
    _write(tmp_path / "parent.yml", {"base": "mol", "disable": ["internal_energy"]})
    child = _write(tmp_path / "child.yml", {"base": "parent.yml", "checks": {"no_radicals": {"severity": "warning"}}})
    config = load_config("custom", config_path=child)
    assert "internal_energy" not in config["checks"]
    assert config["checks"]["no_radicals"]["severity"][0]["level"] == "warning"


def test_base_cycle(tmp_path: Path) -> None:
    _write(tmp_path / "a.yml", {"base": "b.yml"})
    path = _write(tmp_path / "b.yml", {"base": "a.yml"})
    with pytest.raises(ConfigError, match="cycle"):
        load_config("custom", config_path=path)


def test_requires_cycle(tmp_path: Path) -> None:
    path = _write(
        tmp_path / "cycle.yml",
        {"base": "mol", "checks": {"valence": {"requires": ["inchi_convertible"]}}},
    )
    with pytest.raises(ConfigError, match="cycle"):
        load_config("custom", config_path=path)


@pytest.mark.parametrize(
    ("content", "match"),
    [
        ({"base": "mol", "unknown_key": 1}, "Unknown configuration keys"),
        ({"base": "mol", "version": 3}, "Unsupported configuration version"),
        ({"base": "mol", "checks": {"no_radicals": {"severity": "fatal"}}}, "Unknown severity level"),
        ({"base": "mol", "checks": {"no_radicals": {"colour": "red"}}}, "unknown keys"),
        ({"base": "mol", "checks": {"no_radicals": {"requires": ["missing"]}}}, "requires unknown checks"),
        ({"base": "mol", "checks": {"new": {"module": "nowhere", "output": "x", "category": "c"}}}, "unknown module"),
        (
            {"base": "mol", "checks": {"bond_lengths": {"grading": {"bands": [{"below": 0.1, "level": "error"}]}}}},
            "Grading bands",
        ),
        ({"base": "mol", "modules": {"geometry": {"params": {"threshold": 1}}}}, "Unknown parameters"),
        ({"base": "mol", "modules": {"geometry": {"function": "nothing"}}}, "Invalid function name"),
        ({"base": "mol", "disable": ["missing"]}, "Unknown checks in 'disable'"),
        ({"base": "mol", "select": ["missing"]}, "Unknown checks selected"),
        ({"base": "mol", "select": []}, "selects no checks"),
        ({"base": "mol", "severity_levels": ["low", "none"]}, "reserved"),
        ({"base": "mol", "aggregation": {"overall": "mean"}}, "Aggregation"),
        ({"base": "not_a_mode"}, "neither a built-in mode nor a YAML file"),
    ],
)
def test_invalid_configurations(tmp_path: Path, content: dict, match: str) -> None:
    path = _write(tmp_path / "invalid.yml", content)
    with pytest.raises(ConfigError, match=match):
        load_config("custom", config_path=path, functions=module_dict)


def test_mode_arguments(tmp_path: Path) -> None:
    path = _write(tmp_path / "custom.yml", {"base": "mol"})
    with pytest.raises(ConfigError, match="needs a configuration file"):
        load_config("custom")
    with pytest.raises(ConfigError, match="only used with mode"):
        load_config("dock", config_path=path)
    with pytest.raises(ConfigError, match="not valid"):
        load_config("unknown")
    with pytest.raises(ConfigError, match="not found"):
        load_config("custom", config_path=tmp_path / "missing.yml")
    assert load_config(path)["checks"] == load_config("mol")["checks"]


def test_posebusters_custom_mode(tmp_path: Path) -> None:
    path = _write(tmp_path / "custom.yml", {"base": "mol", "disable": ["internal_energy"]})
    assert "internal_energy" not in PoseBusters("custom", config_path=path).config["checks"]
    assert "internal_energy" not in PoseBusters(config_path=path).config["checks"]
    with pytest.raises(ConfigError):
        PoseBusters("mol", config_path=path)


def test_deep_merge() -> None:
    base = {"a": {"b": 1, "c": [1, 2]}, "d": 1}
    merged = deep_merge(base, {"a": {"c": [3], "e": 2}, "d": None})
    assert merged == {"a": {"b": 1, "c": [3], "e": 2}}
    assert base == {"a": {"b": 1, "c": [1, 2]}, "d": 1}


def test_legacy_configuration() -> None:
    legacy = {
        "modules": [
            {
                "name": "Loading",
                "function": "loading",
                "chosen_binary_test_output": ["mol_pred_loaded"],
                "rename_outputs": {"mol_pred_loaded": "MOL_PRED loaded"},
            },
            {
                "name": "Geometry",
                "function": "distance_geometry",
                "parameters": {"bound_matrix_params": {"set15bounds": True}},
                "chosen_binary_test_output": ["bond_lengths_within_bounds"],
                "rename_outputs": {"bond_lengths_within_bounds": "Bond lengths"},
            },
            {
                "name": "Geometry",
                "function": "distance_geometry",
                "parameters": {"bound_matrix_params": {"set15bounds": True}},
                "chosen_binary_test_output": ["no_internal_clash"],
                "rename_outputs": {"no_internal_clash": "Internal steric clash"},
            },
        ],
        "loading": {"mol_pred": {"cleanup": False}},
    }
    assert is_legacy(legacy)
    with pytest.warns(DeprecationWarning):
        config = load_config(legacy, functions=module_dict)

    assert len(config["modules"]) == 2  # identical modules are merged
    assert _summary_outputs(config) == ["mol_pred_loaded", "bond_lengths_within_bounds", "no_internal_clash"]
    assert config["modules"][1]["rename_outputs"]["no_internal_clash"] == "Internal steric clash"
    assert {c["category"] for c in config["checks"].values()} == {"loading", "internal_geometry"}
    assert config["loading"] == {"mol_pred": {"cleanup": False}}


def test_config_hash_stable(tmp_path: Path) -> None:
    mol = load_config("mol")
    equivalent = _write(tmp_path / "same.yml", {"base": "mol", "output": {"terminal": "verbose"}})
    assert config_hash(mol) == config_hash(load_config("custom", config_path=equivalent))
    assert mol["metadata"]["config_hash"] == config_hash(mol)
    assert mol["metadata"]["mode"] == "mol"
    assert mol["metadata"]["base_chain"][0].startswith("builtin:")


def test_config_hash_ignores_runtime_settings(tmp_path: Path) -> None:
    base = load_config("mol")
    changed = _write(
        tmp_path / "workers.yml",
        {"base": "mol", "max_workers": 4, "chunk_size": 10, "output": {"outfmt": "extended"}},
    )
    assert config_hash(load_config("custom", config_path=changed)) == config_hash(base)


def test_config_hash_changes_with_results(tmp_path: Path) -> None:
    base = config_hash(load_config("mol"))
    disabled = _write(tmp_path / "disable.yml", {"base": "mol", "disable": ["internal_energy"]})
    severity = _write(tmp_path / "severity.yml", {"base": "mol", "checks": {"no_radicals": {"severity": "warning"}}})
    assert config_hash(load_config("custom", config_path=disabled)) != base
    assert config_hash(load_config("custom", config_path=severity)) != base


def test_invalid_output_section(tmp_path: Path) -> None:
    path = _write(tmp_path / "bad.yml", {"base": "mol", "output": {"terminal": "loud"}})
    with pytest.raises(ConfigError, match="terminal"):
        load_config("custom", config_path=path)
