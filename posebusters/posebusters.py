"""PoseBusters class for running all tests on a set of molecules."""

from __future__ import annotations

import inspect
import logging
from collections.abc import Callable, Iterable, Iterator
from concurrent.futures import Future, ProcessPoolExecutor
from functools import partial
from math import ceil
from pathlib import Path
from typing import Any, TypeAlias

import pandas as pd
from rdkit.Chem.rdchem import Mol

from .config_loader import CUSTOM, load_config
from .diagnostics import Diagnostic, annotate_diagnostics, diagnose_module
from .modules.distance_geometry import check_geometry
from .modules.energy_ratio import check_energy_ratio
from .modules.flatness import check_flatness
from .modules.identity import check_identity
from .modules.intermolecular_distance import check_intermolecular_distance
from .modules.loading import check_loading
from .modules.rmsd import check_rmsd
from .modules.sanity import (
    check_all_atoms_connected,
    check_chemistry,
    check_chemistry_using_inchi,
    check_chemistry_using_rdkit,
    check_radicals,
)
from .modules.sucos import check_sucos
from .modules.volume_overlap import check_volume_overlap
from .results import INPUT_NAMES, PoseResult, RawResult, RunMetadata, build_pose_result, results_table
from .scoring import STATUS_MODULE, CheckEvaluator
from .tools.loading import get_num_mols, safe_load_mol, safe_supply_mols

logger = logging.getLogger(__name__)


module_dict: dict[str, Callable] = {
    "loading": check_loading,
    "sanity": check_chemistry,  # for backwards compatibility
    "rdkit_sanity": check_chemistry_using_rdkit,
    "inchi_convertible": check_chemistry_using_inchi,
    "atoms_connected": check_all_atoms_connected,
    "check_radicals": check_radicals,
    "identity": check_identity,
    "distance_geometry": check_geometry,
    "flatness": check_flatness,
    "energy_ratio": check_energy_ratio,
    "intermolecular_distance": check_intermolecular_distance,
    "volume_overlap": check_volume_overlap,
    "rmsd": check_rmsd,
    "sucos": check_sucos,
}
molecule_args = {"mol_cond", "mol_true", "mol_pred"}

MolInput: TypeAlias = Mol | Path | str


class PoseBusters:
    """Class to run all tests on a set of molecules."""

    file_paths: pd.DataFrame
    module_id: list[str]
    module_func: list[Callable]
    module_args: list[set[str]]
    fname: list[str]

    def __init__(  # noqa: PLR0913
        self,
        config: str | Path | dict[str, Any] = "redock",
        top_n: int | None = None,
        max_workers: int | None = 0,
        chunk_size: int | None = 100,
        config_path: str | Path | None = None,
    ) -> None:
        """Initialize PoseBusters object.

        Args:
            config: A built-in mode ("mol", "dock", "redock", "gen", "regen" or their "_fast" versions), "custom"
                together with ``config_path``, the path to a YAML configuration file, or a configuration dictionary.
                See `posebusters.config_loader` for the configuration format.
            top_n: Number of poses to process per prediction file. If None, all poses are processed.
            max_workers: Maximum number of workers for parallelization. If None, all available cores are used. If 0 or
                negative, no parallelization is used.
            chunk_size: Number of poses to process per process if parallelization is used. If None, parallelization over
                files only.
            config_path: Path to the YAML file of a custom configuration (with ``config="custom"``).

        Raises:
            ConfigError: If the configuration is invalid.
        """
        if config_path is not None and config == "redock":
            config = CUSTOM
        logger.info("Using configuration %s.", config_path or (config if isinstance(config, (str, Path)) else "dict"))
        self.config = load_config(config, config_path=config_path, functions=module_dict)

        self.config["top_n"] = self.config.get("top_n", top_n)
        self.config["max_workers"] = self.config.get("max_workers", max_workers)
        self.config["chunk_size"] = self.config.get("chunk_size", chunk_size)
        self.file_paths = pd.DataFrame(columns=list(INPUT_NAMES))
        self.mode_requested: str | None = None
        self.metadata = RunMetadata.from_config(self.config)

    def bust(
        self,
        mol_pred: Iterable[MolInput] | MolInput,
        mol_true: MolInput | None = None,
        mol_cond: MolInput | None = None,
        raw: bool = False,
    ) -> pd.DataFrame:
        """Run tests on one or more molecules.

        Args:
            mol_pred: Generated molecule(s), e.g. de-novo generated molecule or docked ligand, with one or more poses.
            mol_true: True molecule, e.g. crystal ligand, with one or more poses.
            mol_cond: Conditioning molecule, e.g. protein.
            raw: Whether to add the raw module outputs as ``raw.<module>.<output>`` columns.

        Notes:
            - Molecules can be provided as rdkit molecule objects or file paths.

        Returns:
            One standard row per pose (see `posebusters.results.record_columns`), indexed by (file, molecule,
            position), with the run metadata in ``df.attrs["posebusters"]``.
        """
        return self._table(self.iter_results(mol_pred, mol_true, mol_cond), raw=raw)

    def bust_table(self, mol_table: pd.DataFrame, raw: bool = False) -> pd.DataFrame:
        """Run tests on molecules provided in pandas dataframe as paths or rdkit molecule objects.

        Args:
            mol_table: Pandas dataframe with columns "mol_pred", "mol_true", "mol_cond" containing paths to molecules.
            raw: Whether to add the raw module outputs as ``raw.<module>.<output>`` columns.

        Returns:
            One standard row per pose, see `bust`.
        """
        return self._table(self.iter_table(mol_table), raw=raw)

    def iter_results(
        self,
        mol_pred: Iterable[MolInput] | MolInput,
        mol_true: MolInput | None = None,
        mol_cond: MolInput | None = None,
        extended: bool = False,
    ) -> Iterator[PoseResult]:
        """Run tests on one or more molecules and yield one result per pose, in input order.

        Args:
            mol_pred: Generated molecule(s), with one or more poses.
            mol_true: True molecule, e.g. crystal ligand, with one or more poses.
            mol_cond: Conditioning molecule, e.g. protein.
            extended: Whether to also compute atom-level diagnostics and keep the molecules for depictions.
        """
        self.set_inputs(mol_pred, mol_true, mol_cond)
        return self._run(extended=extended)

    def iter_table(self, mol_table: pd.DataFrame, extended: bool = False) -> Iterator[PoseResult]:
        """Run tests on the inputs listed in a table and yield one result per pose, in input order.

        See `iter_results`.
        """
        self.file_paths = mol_table.reindex(columns=list(INPUT_NAMES))
        return self._run(extended=extended)

    def set_inputs(
        self,
        mol_pred: Iterable[MolInput] | MolInput,
        mol_true: MolInput | None = None,
        mol_cond: MolInput | None = None,
    ) -> None:
        """Set the inputs of the next run, one row per prediction."""
        mol_pred_list: Iterable[MolInput] = [mol_pred] if isinstance(mol_pred, (Mol, Path, str)) else mol_pred
        rows = [[pred, mol_true, mol_cond] for pred in mol_pred_list]
        self.file_paths = pd.DataFrame(rows, columns=list(INPUT_NAMES), dtype=object)

    def estimate_poses(self) -> int:
        """Number of poses the next run will check (prediction poses, capped by ``top_n`` per input)."""
        top_n = self.config.get("top_n")
        total = 0
        for _, paths in self.file_paths.iterrows():
            count = get_num_mols(paths["mol_pred"])
            total += count if top_n is None else min(count, top_n)
        return total

    def _table(self, poses: Iterable[PoseResult], raw: bool) -> pd.DataFrame:
        df = results_table(poses, self.config, raw=raw)
        df.attrs["posebusters"] = self.metadata.as_dict()
        return df

    def prepare_run(self) -> RunMetadata:
        """Build the run metadata from the current inputs and initialize the modules."""
        self.metadata = RunMetadata.from_config(
            self.config, self.file_paths.to_dict("records"), mode_requested=self.mode_requested
        )
        self._initialize_modules()
        return self.metadata

    def _run(self, extended: bool = False, *, prepare: bool = True) -> Iterator[PoseResult]:
        """Run all tests on the molecules in ``file_paths`` and yield the results in input order."""
        if prepare:
            self.prepare_run()

        max_workers = self.config.get("max_workers", None)
        chunk_size = self.config.get("chunk_size", 100)
        if max_workers is not None and max_workers <= 0:
            for input_index, (_, paths) in enumerate(self.file_paths.iterrows()):
                yield from self._run_multiple_poses(paths, input_index, extended=extended)
        else:
            yield from self._run_parallel(max_workers=max_workers, chunk_size=chunk_size, extended=extended)

    def _run_parallel(self, max_workers: int | None, chunk_size: int | None, extended: bool) -> Iterator[PoseResult]:
        """Run in worker processes, over files or chunks of poses, and yield the results in submission order."""
        with ProcessPoolExecutor(max_workers=max_workers) as executor:
            futures: list[Future[list[PoseResult]]] = []
            for input_index, (_, paths) in enumerate(self.file_paths.iterrows()):
                if chunk_size is None:
                    futures.append(executor.submit(self._run_and_combine, paths, input_index, None, extended))
                    continue
                num_poses = get_num_mols(paths["mol_pred"])
                top_n = self.config.get("top_n")
                if top_n is not None:
                    num_poses = min(num_poses, top_n)
                for chunk in range(ceil(num_poses / chunk_size)):
                    indices = range(chunk * chunk_size, min((chunk + 1) * chunk_size, num_poses))
                    futures.append(executor.submit(self._run_and_combine, paths, input_index, indices, extended))
            for future in futures:
                yield from future.result()

    def _run_and_combine(
        self, paths: pd.Series, input_index: int, indices: Iterable[int] | None, extended: bool
    ) -> list[PoseResult]:
        """Run and collect all tests for the selected poses in the prediction file."""
        return list(self._run_multiple_poses(paths, input_index, indices=indices, extended=extended))

    def _run_multiple_poses(
        self,
        paths: pd.Series,
        input_index: int,
        indices: Iterable[int] | None = None,
        extended: bool = False,
    ) -> Iterator[PoseResult]:
        """Run all tests on indexed poses in the prediction file.

        Args:
            paths: Pandas series with keys "mol_pred", "mol_true", "mol_cond" containing paths to molecules.
            input_index: Index of the input row, used to keep results in input order.
            indices: Indices of poses to process. If None, all poses are processed.
            extended: Whether to compute atom-level diagnostics and keep the molecules.

        Yields:
            One result per pose.
        """
        loading = self.config.get("loading", {})
        mol_args = {}
        for name in ("mol_cond", "mol_true"):
            if name in paths and paths[name] is not None and not _is_na(paths[name]):
                mol_args[name] = safe_load_mol(path=paths[name], **loading.get(name, {}))

        top_n = self.config["top_n"]
        positions = list(indices) if indices is not None else None
        supplier = safe_supply_mols(paths["mol_pred"], indices=positions, **loading.get("mol_pred", {}))
        for i, mol_pred in enumerate(supplier):
            position = positions[i] if positions is not None else i
            if top_n is not None and position >= top_n:
                break
            mol_args["mol_pred"] = mol_pred

            results, diagnostics = self._execute_one_pose(mol_args, diagnose=extended)
            if extended:
                diagnostics = annotate_diagnostics(diagnostics, self.config, results)
            yield build_pose_result(
                self.config,
                input_index=input_index,
                inputs=paths.to_dict(),
                molecule=self._get_name(mol_pred),
                position=position,
                results=results,
                diagnostics=diagnostics,
                mol_pred=mol_pred if extended else None,
                mol_cond=mol_args.get("mol_cond") if extended else None,
            )

    def _execute_one_pose(self, molecules: dict[str, Any], diagnose: bool) -> tuple[list[RawResult], list[Diagnostic]]:
        """Run all tests on a single pose and optionally collect diagnostics."""
        results: list[RawResult] = []
        diagnostics: list[Diagnostic] = []
        checks = self.config.get("checks") or {}
        skip_blocked = self.config.get("skip_blocked_modules", False)
        order = self.config.get("execution_order") or range(len(self.module_func))
        for index in order:
            module, module_id, fname = self.config["modules"][index], self.module_id[index], self.fname[index]
            func, args = self.module_func[index], self.module_args[index]

            # pick needed arguments for module, loading takes all inputs
            args_needed = {k: v for k, v in molecules.items() if k in args}
            missing = [m for m in sorted(args) if not isinstance(molecules.get(m), Mol)]

            if fname != "loading" and missing:
                # run module only when all needed input molecules are valid Mol objects
                results.append((STATUS_MODULE, module_id, "missing_input:" + ",".join(missing)))
                continue

            if skip_blocked and fname != "loading":
                blocked = self._blocking_requirements(module_id, checks, results)
                if blocked is not None:
                    results.append((STATUS_MODULE, module_id, "requires:" + ",".join(blocked)))
                    continue

            module_output: dict[str, Any] = func(**args_needed)

            results.extend([(module_id, k, v) for k, v in module_output["results"].items()])
            if diagnose:
                diagnostics.extend(diagnose_module(module, module_output, molecules))

        return results, diagnostics

    def _blocking_requirements(
        self, module_id: str, checks: dict[str, Any], results: list[RawResult]
    ) -> list[str] | None:
        """Checks blocking every check of a module, or None if at least one of its checks can be evaluated."""
        module_checks = [check_id for check_id, check in checks.items() if check["module"] == module_id]
        if not module_checks:
            return None
        evaluator = CheckEvaluator(self.config, results)
        blocking: list[str] = []
        for check_id in module_checks:
            required = evaluator.blocking_requirements(check_id)
            if not required:
                return None
            blocking.extend(r for r in required if r not in blocking)
        return blocking

    def _initialize_modules(self) -> None:
        self.module_id = []
        self.module_func = []
        self.module_args = []
        self.fname = []
        for module in self.config["modules"]:
            function = module_dict[module["function"]]
            parameters = module.get("parameters", {})
            module_args = set(inspect.signature(function).parameters).intersection({"mol_pred", "mol_true", "mol_cond"})

            self.module_id.append(module.get("id", module["name"]))
            self.fname.append(module["function"])
            self.module_func.append(partial(function, **parameters))
            self.module_args.append(module_args)

    @staticmethod
    def _get_name(mol: Mol | None) -> str:
        """Get the name of a molecule from the RDKit molecule object. Returns empty string if no name found."""
        if mol is None or not mol.HasProp("_Name"):
            return ""
        return str(mol.GetProp("_Name", autoConvert=False))


def _is_na(value: Any) -> bool:
    if isinstance(value, Mol):
        return False
    try:
        return bool(pd.isna(value))
    except (TypeError, ValueError):
        return False
