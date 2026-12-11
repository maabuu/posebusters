"""Command line interface for PoseBusters."""

from __future__ import annotations

import argparse
import logging
import sys
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import pandas as pd

from . import __version__
from .config_loader import BUILTIN_MODES, CUSTOM, ConfigError
from .output import AUTO, EXTENDED, OUTFMTS, STANDARD, OutputError, open_writer, resolve_output
from .posebusters import PoseBusters
from .terminal import DIAGNOSTIC, NONE, SHORT, TERMINAL_LEVELS, VERBOSE, TerminalPrinter, needs_diagnostics

logger = logging.getLogger(__name__)

AUTO_MODE = "auto"


def main() -> None:
    """Safe entry point for PoseBusters from the command line."""
    try:
        args = _parse_args(sys.argv[1:])
        bust(**vars(args))
    except (ConfigError, OutputError, ValueError) as error:
        sys.stderr.write(f"{error}\n")
        raise SystemExit(2) from error
    except Exception as error:
        logger.exception("%s", error)
        raise SystemExit(1) from error


def bust(  # noqa: PLR0913
    mol_pred: list[Path] | None = None,
    mol_true: Path | None = None,
    mol_cond: Path | None = None,
    table: Path | None = None,
    terminal: str | None = None,
    log: Path | None = None,
    output: Path | None = None,
    outfmt: str | None = None,
    split_size: int | None = None,
    overwrite: bool = False,
    config: Path | None = None,
    top_n: int | None = None,
    max_workers: int | None = 0,
    chunk_size: int | None = None,
    mode: str = AUTO_MODE,
) -> None:
    """PoseBusters: Plausibility checks for generated molecule poses."""
    mol_pred = list(mol_pred or [])
    if table is None and not mol_pred:
        raise ValueError("Provide either MOLS_PRED or TABLE.")

    if table is not None:
        file_paths = pd.read_csv(table, index_col=None)
        selected, config_path = _select_mode(config, file_paths.columns.tolist(), mode)
        posebusters = PoseBusters(
            selected, top_n=top_n, max_workers=max_workers, chunk_size=chunk_size, config_path=config_path
        )
        posebusters.file_paths = file_paths.reindex(columns=["mol_pred", "mol_true", "mol_cond"])
    else:
        inputs = {k for k, v in dict(mol_pred=mol_pred, mol_true=mol_true, mol_cond=mol_cond).items() if v}
        selected, config_path = _select_mode(config, inputs, mode)
        posebusters = PoseBusters(
            selected, top_n=top_n, max_workers=max_workers, chunk_size=chunk_size, config_path=config_path
        )
        posebusters.set_inputs(mol_pred, mol_true, mol_cond)

    posebusters.mode_requested = mode
    output_defaults = posebusters.config.get("output") or {}
    terminal_level = terminal if terminal is not None else str(output_defaults.get("terminal", SHORT))
    content_level = outfmt if outfmt is not None else str(output_defaults.get("outfmt", AUTO))

    estimated = posebusters.estimate_poses()
    number_checks = len(posebusters.config.get("checks") or {})
    spec = None
    if output is not None:
        spec = resolve_output(
            output,
            outfmt=content_level,
            overwrite=overwrite,
            split_size=split_size,
            estimated_poses=estimated,
            number_checks=number_checks,
        )

    extended = needs_diagnostics(terminal_level, bool(spec and spec.extended))
    metadata = posebusters.prepare_run()
    writer = open_writer(spec, posebusters.config, metadata) if spec is not None else None
    files: list[Path] = []

    with TerminalPrinter(level=terminal_level, log_path=log, overwrite=overwrite) as printer:
        printer.write_header(metadata, posebusters.config)
        context = writer if writer is not None else _nullcontext()
        with context:
            for pose in posebusters._run(extended=extended, prepare=False):
                printer.write_pose(pose, posebusters.config)
                if writer is not None:
                    writer.write(pose)
            if writer is not None:
                files = writer.close()
        printer.write_summary(files)


def _parse_args(args: list[str]) -> argparse.Namespace:
    desc = "PoseBusters: Plausibility checks for generated molecule poses."
    parser = argparse.ArgumentParser(description=desc, add_help=False)

    in_group = parser.add_argument_group(title="Input")
    out_group = parser.add_argument_group(title="Output")
    cfg_group = parser.add_argument_group(title="Configuration")
    inf_group = parser.add_argument_group(title="Information")

    in_group.add_argument("mol_pred", default=[], type=_path, nargs="*", help="molecule(s) to check")
    in_group.add_argument("-l", dest="mol_true", type=_path, help="true molecule, e.g. crystal ligand")
    in_group.add_argument("-p", dest="mol_cond", type=_path, help="conditioning molecule, e.g. protein")
    in_group.add_argument("-t", dest="table", type=_path, help="run multiple inputs listed in a .csv file")

    help = (
        f"terminal print: {SHORT} (one line per pose), {VERBOSE} (failed checks), {DIAGNOSTIC} (atom-level details) "
        f"or {NONE} (default: from the configuration, usually {SHORT})"
    )
    out_group.add_argument("--terminal", choices=list(TERMINAL_LEVELS), default=None, help=help)
    out_group.add_argument(
        "--log", type=Path, default=None, help="write the terminal print and warnings to a .log file"
    )
    out_group.add_argument(
        "--output", type=Path, default=None, help="result file (.csv, .xlsx, .feather, .json or .html)"
    )
    help = (
        f"result file content: {AUTO} (standard for tables, extended for json/html), {STANDARD} or {EXTENDED} "
        "(default: from the configuration, usually auto)"
    )
    out_group.add_argument("--outfmt", choices=list(OUTFMTS), default=None, help=help)
    out_group.add_argument(
        "--split-size", type=int, default=None, help="write at most N poses per result file (results.part0001.ext, ...)"
    )
    out_group.add_argument("--overwrite", action="store_true", help="replace existing --output and --log files")

    help = (
        f"checks to run: a built-in mode, '{CUSTOM}' (requires --config), or '{AUTO_MODE}' to choose the built-in mode "
        f"from the inputs (default: {AUTO_MODE})"
    )
    cfg_group.add_argument("--mode", choices=[AUTO_MODE, *BUILTIN_MODES, CUSTOM], default=AUTO_MODE, help=help)
    help = f"custom configuration file (YAML), merged on top of its base; implies --mode {CUSTOM}"
    cfg_group.add_argument("--config", type=_path, default=None, help=help)
    cfg_group.add_argument(
        "--top-n", type=int, default=None, help="run on TOP_N results in MOL_PRED only (default: all)"
    )
    cfg_group.add_argument(
        "--max-workers",
        type=int,
        default=0,
        help="number of workers for parallel processing (0: single thread, None: all available cores)",
    )
    cfg_group.add_argument(
        "--chunk-size", type=int, help="chunk size for parallel processing of SDF files (default: 100)", default=100
    )

    inf_group.add_argument("-v", "--version", action="version", version=f"%(prog)s {__version__}")
    inf_group.add_argument("-h", "--help", action="help", help="show this help message and exit")

    namespace = parser.parse_args(args)

    if namespace.table is None and len(namespace.mol_pred) == 0:
        parser.print_help()
        parser.exit(status=2, message="\nProvide either MOL_PRED or TABLE as input.\n")

    if namespace.mode == CUSTOM and namespace.config is None:
        parser.exit(status=2, message=f"\n--mode {CUSTOM} requires --config FILE.\n")
    if namespace.config is not None and namespace.mode not in {AUTO_MODE, CUSTOM}:
        parser.exit(status=2, message=f"\n--config FILE is only used with --mode {CUSTOM}.\n")

    if namespace.output is None:
        for name in ("outfmt", "split_size"):
            if getattr(namespace, name) is not None:
                parser.exit(status=2, message=f"\n--{name.replace('_', '-')} requires --output FILE.\n")
        if namespace.overwrite and namespace.log is None:
            parser.exit(status=2, message="\n--overwrite requires --output FILE and/or --log FILE.\n")

    return namespace


def _select_mode(
    config: Path | str | None, columns: Iterable[str], mode: str = AUTO_MODE
) -> tuple[str | dict[str, Any], Path | None]:
    """Decide which configuration to run based on the mode, the configuration file and the inputs.

    Returns:
        The mode (or configuration) to pass to `PoseBusters`, and the custom configuration file if any.
    """
    if isinstance(config, Path):
        return CUSTOM, config
    if isinstance(config, str):
        return str(config), None
    if mode == CUSTOM:
        raise ValueError(f"Mode '{CUSTOM}' requires a configuration file (--config).")
    if mode != AUTO_MODE:
        return mode, None
    return _auto_mode(columns), None


def _auto_mode(columns: Iterable[str]) -> str:
    """Select the built-in mode based on the inputs."""
    columns = list(columns)
    if "mol_pred" in columns and "mol_true" in columns and "mol_cond" in columns:
        return "redock"
    if "mol_pred" in columns and "mol_true" in columns:
        return "regen"
    if "mol_pred" in columns and ("protein" in columns or "mol_cond" in columns):
        return "dock"
    if any(column in columns for column in ("mol_pred", "mols_pred", "molecule", "molecules")):
        return "mol"
    raise NotImplementedError(f"No supported columns found in csv. Columns found are {columns}")


def _path(path_str: str | Path) -> Path:
    path = Path(path_str)
    if not path.exists():
        raise argparse.ArgumentTypeError(f"File {path} not found!")
    return path


class _nullcontext:
    """No-op context manager used when no result file is written."""

    def __enter__(self) -> _nullcontext:
        return self

    def __exit__(self, *exc: object) -> None:
        return None
