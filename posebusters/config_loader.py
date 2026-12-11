"""Load, merge, validate and compile PoseBusters configurations.

A configuration (schema version 2) has a catalog of ``modules`` (computations) and ``checks`` (one boolean output of
a module with its category, dependencies and severity rules), a selection of checks, and aggregation settings.
`posebusters/config/defaults.yml` holds the default catalog. Built-in modes and custom files name a ``base``
configuration and only override what differs.

`load_config` compiles a configuration into the dictionary used by `PoseBusters`:

- ``modules``: legacy module entries (``name``, ``function``, ``parameters``, ``chosen_binary_test_output``,
  ``rename_outputs``, ``rename_suffix``) in column order, so existing consumers keep working;
- ``checks``: the selected checks, normalized, in column order;
- ``severity_levels``, ``aggregation``, ``skip_blocked_modules``, ``loading`` and ``execution_order``.

Configurations without ``version: 2`` (the original format, a list of ``modules``) are translated with a
`DeprecationWarning`.
"""

from __future__ import annotations

import hashlib
import inspect
import json
import logging
import re
import warnings
from collections.abc import Callable, Mapping
from copy import deepcopy
from pathlib import Path
from typing import Any

from yaml import safe_load

logger = logging.getLogger(__name__)

CONFIG_DIR = Path(__file__).parent / "config"
SCHEMA_VERSION = 2
DEFAULTS = "defaults"
CUSTOM = "custom"
BUILTIN_MODES = (
    "mol",
    "mol_fast",
    "gen",
    "gen_fast",
    "dock",
    "dock_fast",
    "redock",
    "redock_fast",
    "regen",
    "regen_fast",
)
AGGREGATION_METHODS = ("worst",)
DIRECTIONS = ("max", "min")
TERMINAL_LEVELS = ("short", "verbose", "diagnostic", "none")
OUTFMT_LEVELS = ("auto", "standard", "extended")
DEFAULT_OUTPUT = {"terminal": "short", "outfmt": "auto"}
_UNHASHED_KEYS = ("metadata", "output", "max_workers", "chunk_size")

_LEGACY_CATEGORIES = {
    "loading": "loading",
    "sanity": "representation",
    "rdkit_sanity": "representation",
    "inchi_convertible": "representation",
    "atoms_connected": "composition",
    "check_radicals": "composition",
    "identity": "reference_identity",
    "distance_geometry": "internal_geometry",
    "flatness": "internal_geometry",
    "energy_ratio": "energy",
    "intermolecular_distance": "environment",
    "volume_overlap": "environment",
    "rmsd": "accuracy",
    "sucos": "accuracy",
}
_PASSTHROUGH_KEYS = ("top_n", "max_workers", "chunk_size")
_MODULE_KEYS = {"name", "function", "params", "rename_outputs", "rename_suffix"}
_CHECK_KEYS = {
    "module",
    "output",
    "label",
    "category",
    "summary",
    "requires",
    "metric",
    "severity",
    "grading",
    "not_applicable_when",
}
_TOP_LEVEL_KEYS = {
    "version",
    "base",
    "severity_levels",
    "aggregation",
    "skip_blocked_modules",
    "modules",
    "checks",
    "select",
    "enable",
    "disable",
    "loading",
    "output",
    *_PASSTHROUGH_KEYS,
}
_BASE_CHAIN = "_base_chain"


class ConfigError(ValueError):
    """Raised when a PoseBusters configuration is invalid."""


def load_config(
    config: str | Path | Mapping[str, Any],
    config_path: str | Path | None = None,
    functions: Mapping[str, Callable] | None = None,
) -> dict[str, Any]:
    """Load and compile a PoseBusters configuration.

    Args:
        config: A built-in mode name (e.g. ``"dock"``), ``"custom"`` (requires ``config_path``), the path to a YAML
            configuration file, or a configuration dictionary (schema version 2 or the original format).
        config_path: Path to the YAML file of a custom configuration. If given, ``config`` must be ``"custom"``.
        functions: Available check functions by name, used to validate ``function`` and ``params``.

    Returns:
        Compiled configuration dictionary, with ``metadata`` describing where it comes from and its hash.

    Raises:
        ConfigError: If the configuration cannot be found or is invalid.
    """
    raw, origin, key = _read_config(config, config_path)
    resolved = _resolve(raw, origin=origin, chain=(key,) if key else ())
    base_chain = resolved.pop(_BASE_CHAIN, [])
    compiled = compile_config(resolved, functions=functions)
    compiled["metadata"] = _metadata(compiled, config, config_path, raw, base_chain)
    return compiled


def config_hash(compiled: Mapping[str, Any]) -> str:
    """SHA-256 hash of the parts of a compiled configuration that can change the results.

    Output settings, parallelization settings and metadata are left out, and the hash does not depend on how the
    configuration is written (comments, key order, base files), only on the effective configuration.
    """
    hashed = {k: v for k, v in compiled.items() if k not in _UNHASHED_KEYS}
    canonical = json.dumps(hashed, sort_keys=True, separators=(",", ":"), default=str)
    return "sha256:" + hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def _metadata(
    compiled: Mapping[str, Any],
    config: Any,
    config_path: str | Path | None,
    raw: Mapping[str, Any],
    base_chain: list[str],
) -> dict[str, Any]:
    from . import __version__

    if config_path is not None or (isinstance(config, (str, Path)) and str(config) not in BUILTIN_MODES):
        mode = CUSTOM
        path: Path | None = Path(config_path if config_path is not None else config).resolve()
    elif isinstance(config, Mapping):
        mode, path = ("legacy" if is_legacy(raw) else "dict"), None
    else:
        mode, path = str(config), None
    return {
        "mode": mode,
        "config_file": str(path) if path is not None else None,
        "base_chain": list(base_chain),
        "schema_version": SCHEMA_VERSION,
        "posebusters_version": __version__,
        "config_hash": config_hash(compiled),
    }


def read_yaml(path: str | Path) -> dict[str, Any]:
    """Read a YAML configuration file into a dictionary."""
    path = Path(path)
    if not path.is_file():
        raise ConfigError(f"Configuration file {path} not found.")
    with open(path, encoding="utf-8") as file:
        content = safe_load(file)
    if content is None:
        return {}
    if not isinstance(content, dict):
        raise ConfigError(f"Configuration file {path} must contain a mapping, not {type(content).__name__}.")
    return content


def is_legacy(raw: Mapping[str, Any]) -> bool:
    """Whether a configuration uses the original format (a list of modules, no ``version: 2``)."""
    return raw.get("version") is None and isinstance(raw.get("modules"), list)


def translate_legacy(raw: Mapping[str, Any]) -> dict[str, Any]:
    """Translate a configuration in the original format into a self-contained version 2 configuration.

    Identical duplicated modules are merged. Each chosen output becomes a check in the category of its function,
    with severity ``error``. The loading options are kept as given (no defaults are added).
    """
    warnings.warn(
        "PoseBusters configurations with a list of 'modules' are deprecated. Use the version 2 format, see "
        "posebusters/config/defaults.yml.",
        DeprecationWarning,
        stacklevel=4,
    )
    defaults = read_yaml(CONFIG_DIR / f"{DEFAULTS}.yml")
    modules: dict[str, Any] = {}
    checks: dict[str, Any] = {}
    select: list[str] = []
    seen: dict[str, str] = {}

    for index, module in enumerate(raw["modules"]):
        if not isinstance(module, Mapping) or "function" not in module:
            raise ConfigError(f"Module {index} of the configuration needs a 'function'.")
        name = str(module.get("name", module["function"]))
        params = dict(module.get("parameters") or {})
        signature = json.dumps([name, module["function"], params], sort_keys=True, default=str)
        module_id = seen.get(signature)
        if module_id is None:
            module_id = f"{_slug(name)}_{index}"
            seen[signature] = module_id
            modules[module_id] = {"name": name, "function": module["function"], "params": params}
        entry = modules[module_id]
        renames = dict(module.get("rename_outputs") or {})
        entry.setdefault("rename_outputs", {}).update(renames)
        if "rename_suffix" in module:
            entry["rename_suffix"] = module["rename_suffix"]

        for output in module.get("chosen_binary_test_output") or []:
            check_id = f"{module_id}__{_slug(output)}"
            if check_id in checks:
                continue
            check: dict[str, Any] = {
                "module": module_id,
                "output": output,
                "category": _LEGACY_CATEGORIES.get(module["function"], "other"),
                "severity": "error",
            }
            if output in renames:
                check["label"] = renames[output]
            checks[check_id] = check
            select.append(check_id)

    translated: dict[str, Any] = {
        "version": SCHEMA_VERSION,
        "base": None,
        "severity_levels": defaults["severity_levels"],
        "aggregation": defaults["aggregation"],
        "skip_blocked_modules": False,
        "modules": modules,
        "checks": checks,
        "select": select,
        "loading": deepcopy(raw.get("loading") or {}),
    }
    translated.update({k: raw[k] for k in _PASSTHROUGH_KEYS if k in raw})
    return translated


def deep_merge(base: Mapping[str, Any], override: Mapping[str, Any]) -> dict[str, Any]:
    """Merge ``override`` into a copy of ``base``.

    Mappings are merged key by key, any other value (including lists) replaces the base value, and a ``None``
    value removes the key.
    """
    merged = deepcopy(dict(base))
    for key, value in override.items():
        if value is None:
            merged.pop(key, None)
        elif isinstance(value, Mapping) and isinstance(merged.get(key), Mapping):
            merged[key] = deep_merge(merged[key], value)
        else:
            merged[key] = deepcopy(value)
    return merged


def compile_config(resolved: Mapping[str, Any], functions: Mapping[str, Callable] | None = None) -> dict[str, Any]:
    """Validate a resolved version 2 configuration and compile it for `PoseBusters`.

    Args:
        resolved: Configuration with every base merged in and the selection in ``select``.
        functions: Available check functions by name, used to validate ``function`` and ``params``.

    Returns:
        Compiled configuration dictionary.
    """
    levels = _validate_levels(resolved.get("severity_levels"))
    aggregation = _validate_aggregation(resolved.get("aggregation") or {}, levels)
    modules = resolved.get("modules") or {}
    checks = resolved.get("checks") or {}
    if not isinstance(modules, Mapping) or not isinstance(checks, Mapping):
        raise ConfigError("'modules' and 'checks' must be mappings from identifiers to definitions.")

    for module_id, module in modules.items():
        _validate_module(module_id, module, functions)
    normalized = {check_id: _normalize_check(check_id, check, modules, checks, levels) for check_id, check in checks.items()}
    _check_requires_cycles(normalized)

    select = list(resolved.get("select") or [])
    unknown = [check_id for check_id in select if check_id not in normalized]
    if unknown:
        raise ConfigError(f"Unknown checks selected: {unknown}. Available checks: {sorted(normalized)}.")
    if not select:
        raise ConfigError("The configuration selects no checks.")

    # modules in order of first use, their checks in selection order
    module_order: list[str] = []
    for check_id in select:
        module_id = normalized[check_id]["module"]
        if module_id not in module_order:
            module_order.append(module_id)
    _validate_module_names(module_order, modules)

    legacy_modules = []
    for module_id in module_order:
        module = modules[module_id]
        module_checks = [normalized[c] for c in select if normalized[c]["module"] == module_id]
        rename_outputs = dict(module.get("rename_outputs") or {})
        for check in module_checks:
            if check["summary"] and check["label"] is not None:
                rename_outputs[check["output"]] = check["label"]
        entry: dict[str, Any] = {
            "id": module_id,
            "name": module.get("name", module_id),
            "function": module["function"],
            "parameters": deepcopy(dict(module.get("params") or {})),
            "chosen_binary_test_output": [c["output"] for c in module_checks if c["summary"]],
            "rename_outputs": rename_outputs,
        }
        if "rename_suffix" in module:
            entry["rename_suffix"] = module["rename_suffix"]
        legacy_modules.append(entry)

    names = {module_id: modules[module_id].get("name", module_id) for module_id in module_order}
    compiled_checks = {}
    for check_id in select:
        check = deepcopy(normalized[check_id])
        check["module_name"] = names[check["module"]]
        compiled_checks[check_id] = check

    skip_blocked = resolved.get("skip_blocked_modules", False)
    if not isinstance(skip_blocked, bool):
        raise ConfigError("'skip_blocked_modules' must be true or false.")

    compiled: dict[str, Any] = {
        "version": SCHEMA_VERSION,
        "modules": legacy_modules,
        "checks": compiled_checks,
        "severity_levels": levels,
        "aggregation": aggregation,
        "skip_blocked_modules": skip_blocked,
        "loading": deepcopy(dict(resolved.get("loading") or {})),
        "execution_order": _execution_order(module_order, compiled_checks),
        "output": _validate_output(resolved.get("output") or {}),
    }
    compiled.update({k: resolved[k] for k in _PASSTHROUGH_KEYS if k in resolved})
    return compiled


def _read_config(config: Any, config_path: str | Path | None) -> tuple[dict[str, Any], Path | None, str | None]:
    """Read the raw configuration, the directory relative bases are resolved from, and its identity."""
    if config_path is not None:
        if config not in (CUSTOM, None):
            raise ConfigError(f"A configuration file is only used with mode '{CUSTOM}', not with {config!r}.")
        path = Path(config_path)
        return read_yaml(path), path.parent, str(path.resolve())

    if isinstance(config, Mapping):
        return deepcopy(dict(config)), None, None
    if config == CUSTOM:
        raise ConfigError(f"Mode '{CUSTOM}' needs a configuration file.")
    if isinstance(config, str) and config in BUILTIN_MODES + (DEFAULTS,):
        return read_yaml(CONFIG_DIR / f"{config}.yml"), CONFIG_DIR, f"builtin:{config}"
    if isinstance(config, (str, Path)) and Path(config).suffix in {".yml", ".yaml"}:
        path = Path(config)
        return read_yaml(path), path.parent, str(path.resolve())
    raise ConfigError(
        f"Configuration {config!r} not valid. Provide one of {', '.join(BUILTIN_MODES)}, '{CUSTOM}' with a "
        "configuration file, the path to a YAML file, or a dictionary."
    )


def _resolve(raw: Mapping[str, Any], origin: Path | None, chain: tuple[str, ...]) -> dict[str, Any]:
    """Merge a raw configuration with its base chain and resolve the selection into ``select``."""
    if is_legacy(raw):
        raw = translate_legacy(raw)

    unknown = set(raw) - _TOP_LEVEL_KEYS
    if unknown:
        raise ConfigError(f"Unknown configuration keys: {sorted(unknown)}. Allowed keys: {sorted(_TOP_LEVEL_KEYS)}.")
    version = raw.get("version", SCHEMA_VERSION)
    if version != SCHEMA_VERSION:
        raise ConfigError(f"Unsupported configuration version {version!r}. Use version {SCHEMA_VERSION}.")

    is_defaults_file = chain[-1:] == (f"builtin:{DEFAULTS}",)
    base_name = raw.get("base", None if is_defaults_file else DEFAULTS)

    if base_name is None:
        base: dict[str, Any] = {"select": None, _BASE_CHAIN: list(chain)}
    else:
        key, base_raw, base_origin = _read_base(str(base_name), origin)
        if key in chain:
            raise ConfigError(f"Configuration bases form a cycle: {' -> '.join(chain + (key,))}.")
        base = _resolve(base_raw, origin=base_origin, chain=chain + (key,))

    overrides = {k: v for k, v in raw.items() if k not in {"base", "select", "enable", "disable", "checks"}}
    checks = raw.get("checks")
    selection_from_checks = None
    if isinstance(checks, list):
        selection_from_checks = [str(c) for c in checks]
    elif checks is not None:
        if not isinstance(checks, Mapping):
            raise ConfigError("'checks' must be a mapping of check definitions or a list of selected checks.")
        overrides["checks"] = checks

    merged = deep_merge({k: v for k, v in base.items() if k != "select"}, overrides)

    if base_name is None:
        selection = list((merged.get("checks") or {}).keys())
    else:
        selection = list(base["select"])
    if selection_from_checks is not None:
        selection = selection_from_checks
    if "select" in raw:
        selection = [str(c) for c in raw["select"] or []]
    elif isinstance(checks, Mapping) and base_name is not None:
        # checks defined here but absent from the base catalog are new and selected
        base_catalog = base.get("checks") or {}
        selection = list(selection) + [c for c in checks if c not in base_catalog and c not in selection]

    for check_id in _as_list(raw.get("enable"), "enable"):
        if check_id not in selection:
            selection.append(check_id)
    disabled = set(_as_list(raw.get("disable"), "disable"))
    unknown_disabled = disabled - set((merged.get("checks") or {}).keys())
    if unknown_disabled:
        raise ConfigError(f"Unknown checks in 'disable': {sorted(unknown_disabled)}.")
    merged["select"] = [c for c in selection if c not in disabled]
    return merged


def _read_base(name: str, origin: Path | None) -> tuple[str, dict[str, Any], Path]:
    """Read a base configuration given by mode name or path (relative to the configuration that names it)."""
    if name in BUILTIN_MODES + (DEFAULTS,):
        path = CONFIG_DIR / f"{name}.yml"
        return f"builtin:{name}", read_yaml(path), CONFIG_DIR
    path = Path(name)
    if not path.is_absolute() and origin is not None:
        path = origin / path
    if path.suffix not in {".yml", ".yaml"}:
        raise ConfigError(f"Base configuration {name!r} is neither a built-in mode nor a YAML file.")
    return str(path.resolve()), read_yaml(path), path.parent


def _as_list(value: Any, key: str) -> list[str]:
    if value is None:
        return []
    if isinstance(value, str):
        return [value]
    if not isinstance(value, list):
        raise ConfigError(f"'{key}' must be a list of check identifiers.")
    return [str(v) for v in value]


def _validate_levels(levels: Any) -> list[str]:
    if not isinstance(levels, list) or not levels or not all(isinstance(level, str) for level in levels):
        raise ConfigError("'severity_levels' must be a non-empty list of names, from least to most severe.")
    if len(set(levels)) != len(levels):
        raise ConfigError("'severity_levels' must not contain duplicates.")
    reserved = {"none", "not_evaluated", "not_applicable", "pass", "fail", "ignore"}
    if reserved & set(levels):
        raise ConfigError(f"'severity_levels' must not use the reserved names {sorted(reserved & set(levels))}.")
    return list(levels)


def _validate_aggregation(aggregation: Mapping[str, Any], levels: list[str]) -> dict[str, Any]:
    unknown = set(aggregation) - {"category", "overall", "exclude_from_overall", "not_evaluated"}
    if unknown:
        raise ConfigError(f"Unknown aggregation keys: {sorted(unknown)}.")
    result = {
        "category": aggregation.get("category", "worst"),
        "overall": aggregation.get("overall", "worst"),
        "exclude_from_overall": list(aggregation.get("exclude_from_overall") or []),
        "not_evaluated": aggregation.get("not_evaluated", "ignore"),
    }
    for key in ("category", "overall"):
        if result[key] not in AGGREGATION_METHODS:
            raise ConfigError(f"Aggregation '{key}' must be one of {AGGREGATION_METHODS}, not {result[key]!r}.")
    if result["not_evaluated"] not in ["ignore", *levels]:
        raise ConfigError(f"Aggregation 'not_evaluated' must be 'ignore' or one of {levels}.")
    return result


def _validate_output(output: Any) -> dict[str, str]:
    if not isinstance(output, Mapping):
        raise ConfigError("'output' must be a mapping with 'terminal' and 'outfmt'.")
    unknown = set(output) - set(DEFAULT_OUTPUT)
    if unknown:
        raise ConfigError(f"Unknown output keys: {sorted(unknown)}. Allowed keys: {sorted(DEFAULT_OUTPUT)}.")
    result = {**DEFAULT_OUTPUT, **output}
    if result["terminal"] not in TERMINAL_LEVELS:
        raise ConfigError(f"Output 'terminal' must be one of {TERMINAL_LEVELS}, not {result['terminal']!r}.")
    if result["outfmt"] not in OUTFMT_LEVELS:
        raise ConfigError(f"Output 'outfmt' must be one of {OUTFMT_LEVELS}, not {result['outfmt']!r}.")
    return result


def _validate_module(module_id: str, module: Any, functions: Mapping[str, Callable] | None) -> None:
    if not isinstance(module, Mapping):
        raise ConfigError(f"Module '{module_id}' must be a mapping.")
    unknown = set(module) - _MODULE_KEYS
    if unknown:
        raise ConfigError(f"Module '{module_id}' has unknown keys {sorted(unknown)}. Allowed: {sorted(_MODULE_KEYS)}.")
    function_name = module.get("function")
    if not isinstance(function_name, str):
        raise ConfigError(f"Module '{module_id}' needs a 'function'.")
    params = module.get("params") or {}
    if not isinstance(params, Mapping):
        raise ConfigError(f"Parameters of module '{module_id}' must be a mapping.")
    if functions is None:
        return
    if function_name not in functions:
        raise ConfigError(
            f"Invalid function name {function_name!r} in module '{module_id}'. Available functions: "
            f"{sorted(functions)}."
        )
    signature = inspect.signature(functions[function_name])
    if any(p.kind is inspect.Parameter.VAR_KEYWORD for p in signature.parameters.values()):
        return
    allowed = set(signature.parameters) - {"mol_pred", "mol_true", "mol_cond"}
    unknown_params = set(params) - allowed
    if unknown_params:
        raise ConfigError(
            f"Unknown parameters {sorted(unknown_params)} for function {function_name!r} in module '{module_id}'. "
            f"Allowed: {sorted(allowed)}."
        )


def _validate_level(level: Any, levels: list[str], where: str) -> str:
    if level not in levels:
        raise ConfigError(f"Unknown severity level {level!r} in {where}. Levels: {levels}.")
    return str(level)


def _normalize_check(  # noqa: PLR0912
    check_id: str, check: Any, modules: Mapping[str, Any], checks: Mapping[str, Any], levels: list[str]
) -> dict[str, Any]:
    where = f"check '{check_id}'"
    if not isinstance(check, Mapping):
        raise ConfigError(f"Check '{check_id}' must be a mapping.")
    unknown = set(check) - _CHECK_KEYS
    if unknown:
        raise ConfigError(f"Check '{check_id}' has unknown keys {sorted(unknown)}. Allowed: {sorted(_CHECK_KEYS)}.")
    for key in ("module", "output", "category"):
        if not isinstance(check.get(key), str):
            raise ConfigError(f"Check '{check_id}' needs a '{key}'.")
    if check["module"] not in modules:
        raise ConfigError(f"Check '{check_id}' uses unknown module '{check['module']}'.")

    requires = _as_list(check.get("requires"), f"requires of {where}")
    missing = [r for r in requires if r not in checks]
    if missing:
        raise ConfigError(f"Check '{check_id}' requires unknown checks {missing}.")

    severity = check.get("severity", "error")
    if isinstance(severity, str):
        rules = [{"when": {}, "level": _validate_level(severity, levels, where)}]
    elif isinstance(severity, list) and severity:
        rules = []
        for rule in severity:
            if not isinstance(rule, Mapping) or set(rule) - {"when", "level"} or "level" not in rule:
                raise ConfigError(f"Severity rules of {where} must be mappings with 'level' and optional 'when'.")
            when = rule.get("when") or {}
            if not isinstance(when, Mapping):
                raise ConfigError(f"'when' in the severity rules of {where} must be a mapping of outputs to values.")
            rules.append({"when": dict(when), "level": _validate_level(rule["level"], levels, where)})
    else:
        raise ConfigError(f"Severity of {where} must be a level or a non-empty list of rules.")

    metric = check.get("metric")
    if metric is not None and not isinstance(metric, str):
        raise ConfigError(f"'metric' of {where} must be an output name.")
    grading = check.get("grading")
    if grading is not None:
        grading = _normalize_grading(grading, levels, where)
        if metric is None:
            raise ConfigError(f"Check '{check_id}' has 'grading' but no 'metric'.")

    not_applicable_when = check.get("not_applicable_when") or {}
    if not isinstance(not_applicable_when, Mapping):
        raise ConfigError(f"'not_applicable_when' of {where} must be a mapping of outputs to values.")
    summary = check.get("summary", True)
    if not isinstance(summary, bool):
        raise ConfigError(f"'summary' of {where} must be true or false.")
    label = check.get("label")
    if label is not None and not isinstance(label, str):
        raise ConfigError(f"'label' of {where} must be a string.")

    return {
        "id": check_id,
        "module": check["module"],
        "function": modules[check["module"]]["function"],
        "output": check["output"],
        "label": label,
        "category": check["category"],
        "summary": summary,
        "requires": requires,
        "metric": metric,
        "severity": rules,
        "grading": grading,
        "not_applicable_when": dict(not_applicable_when),
    }


def _normalize_grading(grading: Any, levels: list[str], where: str) -> dict[str, Any]:
    if not isinstance(grading, Mapping) or set(grading) - {"direction", "grade_passes", "bands"}:
        raise ConfigError(f"'grading' of {where} must have 'direction', 'bands' and optional 'grade_passes'.")
    direction = grading.get("direction", "max")
    if direction not in DIRECTIONS:
        raise ConfigError(f"Grading direction of {where} must be one of {DIRECTIONS}.")
    grade_passes = grading.get("grade_passes", False)
    if not isinstance(grade_passes, bool):
        raise ConfigError(f"'grade_passes' of {where} must be true or false.")
    key = "above" if direction == "max" else "below"
    bands = []
    for band in grading.get("bands") or []:
        if not isinstance(band, Mapping) or set(band) != {key, "level"}:
            raise ConfigError(f"Grading bands of {where} must be mappings with '{key}' and 'level' ({direction}).")
        try:
            threshold = float(band[key])
        except (TypeError, ValueError) as error:
            raise ConfigError(f"Grading band thresholds of {where} must be numbers.") from error
        bands.append({key: threshold, "level": _validate_level(band["level"], levels, where)})
    return {"direction": direction, "grade_passes": grade_passes, "bands": bands}


def _check_requires_cycles(checks: Mapping[str, Mapping[str, Any]]) -> None:
    state: dict[str, int] = {}

    def visit(check_id: str, path: tuple[str, ...]) -> None:
        if state.get(check_id) == 1:
            raise ConfigError(f"Check dependencies form a cycle: {' -> '.join(path + (check_id,))}.")
        if state.get(check_id) == 2:  # noqa: PLR2004
            return
        state[check_id] = 1
        for required in checks[check_id]["requires"]:
            visit(required, path + (check_id,))
        state[check_id] = 2

    for check_id in checks:
        visit(check_id, ())


def _validate_module_names(module_order: list[str], modules: Mapping[str, Any]) -> None:
    """Selected modules sharing a display name must use different functions, so their outputs cannot collide."""
    seen: dict[tuple[str, str], str] = {}
    for module_id in module_order:
        key = (str(modules[module_id].get("name", module_id)), str(modules[module_id]["function"]))
        if key in seen:
            raise ConfigError(
                f"Modules '{seen[key]}' and '{module_id}' have the same name {key[0]!r} and function {key[1]!r}. "
                "Give them different names."
            )
        seen[key] = module_id


def _execution_order(module_order: list[str], checks: Mapping[str, Mapping[str, Any]]) -> list[int]:
    """Order in which to run the modules so that required checks are computed first (stable topological sort)."""
    depends: dict[str, set[str]] = {module_id: set() for module_id in module_order}
    for check in checks.values():
        for required in check["requires"]:
            if required in checks and checks[required]["module"] != check["module"]:
                depends[check["module"]].add(checks[required]["module"])
    order: list[str] = []
    remaining = list(module_order)
    while remaining:
        ready = next((m for m in remaining if depends[m] <= set(order)), remaining[0])
        order.append(ready)
        remaining.remove(ready)
    return [module_order.index(module_id) for module_id in order]


def _slug(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(text).lower()).strip("_") or "x"
