# AGENTS.md

Guidance for AI coding agents (and humans) working in this repository.

## Context

This is Bioprojet's internal fork of [PoseBusters](https://github.com/maabuu/posebusters)
(MIT, © Martin Buttenschoen), forked at upstream v0.7.0 (commit `5fa994f`).
We no longer depend on the PyPI `posebusters` package: this codebase is the source of truth and
we develop our own features on top of it. Upstream is a reference only — we do not sync
automatically and we do not contribute back from this repository.

PoseBusters runs plausibility checks on 3D molecule poses (generated molecules, docked or
re-docked ligands): chemical sanity, bond lengths and angles, ring flatness, internal energy,
protein-ligand clashes, volume overlap, RMSD to a reference, and so on.

## Repository layout

- `posebusters/posebusters.py`: `PoseBusters` class. Loads a YAML config, runs each module on each pose
  (optionally in parallel with `ProcessPoolExecutor`), and collects the results into a pandas DataFrame
  indexed by `(file, molecule, position)`.
- `posebusters/modules/`: one file per check. Each `check_*` function takes some of `mol_pred`,
  `mol_true` and `mol_cond` (RDKit `Mol`) plus keyword parameters, and returns `{"results": {...}}`.
- `posebusters/config/defaults.yml`: catalog of modules and checks (schema version 2) with parameters,
 categories, dependencies and severities. `posebusters/config/<mode>.yml` (`mol`, `gen`, `regen`, `dock`,
 `redock` and `*_fast` versions) select checks from it. A custom file (mode `custom`) merges over a base.
- `posebusters/config_loader.py`: loads, merges, validates and compiles configurations (it still produces the
 legacy `modules` list) and the configuration hash. `posebusters/scoring.py`: outcomes, severities and
 category/overall aggregation.
- `posebusters/results.py`: run metadata and pose results (standard row, check rows, diagnostics, JSON views).
- `posebusters/output.py`: result file registry, validation before a run, and writers (csv, xlsx, feather, json, html).
- `posebusters/terminal.py`: terminal print (`short` / `verbose` / `diagnostic` / `none`) and optional log file.
- `posebusters/tools/`: shared helpers (loading molecules, protein handling, InChI, stats).
- `posebusters/diagnostics.py`, `posebusters/html_report.py`: per-pose failure diagnostics and the HTML report.
- `posebusters/cli.py`: the `bust` command-line tool (`bust pred.sdf -l true.sdf -p protein.pdb --output results.csv`).
- `posebusters/datasets/`: a small set of public PDB examples (1ia1, 1of6, 1s3v, 1uou).
- `tests/`: pytest tests. `tests/conftest/` holds public test structures.
- `docs/`: Sphinx documentation. `docs/source/inputs/` holds public example structures.

## Adding or changing a check

1. Write `check_<name>(mol_pred, [mol_true], [mol_cond], **params) -> dict` in `posebusters/modules/<name>.py`.
   The function signature decides which molecules it receives. Return `{"results": {...}}` with the
   boolean pass/fail keys and any numeric details.
2. Register it in `module_dict` in `posebusters/posebusters.py`, and export it from `posebusters/__init__.py`
 if it is public.
3. Declare it in `posebusters/config/defaults.yml`: a `modules` entry (function and parameters) and one `checks`
 entry per boolean output (category, severity, and optionally `requires`, `metric`, `grading`,
 `not_applicable_when`). Set the thresholds and severities there, not hard-coded in the function.
4. Select the check in the relevant mode files (`config/<mode>.yml`). Their `checks` list sets the column order.
 `tests/test_mode_regression.py` guards the pass/fail columns of every mode; regenerate its expected files
 only for intended changes.
5. Add tests in `tests/test_modules/test_<name>.py` using only public structures.
6. If the change affects results, add diagnostics support in `diagnostics.py` and update `docs/source/checks.rst`
 and `docs/source/configuration.rst`.

## Development

- Environment: `uv sync` (installs the `dev` and `test` groups by default). Python 3.10 or newer.
- Tests: `uv run pytest` (skips tests marked `integration`), or `uv run pytest --doctest-modules` as CI does.
- Lint and format: `uv run pre-commit run --all-files`. It must pass before you push.
  Install the git hook once with `uv run pre-commit install`.
- Style: ruff, 120-character lines, type hints, a docstring for every module and public function.
  No `print()` in library code; use `logging.getLogger(__name__)`. No bare `# noqa` or `# type: ignore`.
- Keep checks deterministic. Seed any RDKit conformer generation.

## Confidentiality: mandatory rules

This repository belongs to Bioprojet. Nothing about Bioprojet's research may leave it.

**Never commit, log, or put in code, tests, docs, comments, commit messages, branch names, issues or pull requests:**

- Internal molecules: structures, SMILES, InChI or InChIKeys, SDF, MOL2, PDB, CIF or MAE files,
  compound IDs or series names.
- Target or project identities: internal protein structures, target names linked to projects,
  project code names, assay results.
- Docking or generation outputs from internal campaigns, results tables, screenshots or HTML reports made from them.
- Credentials, tokens, internal hostnames, file-share paths, or cluster and database URLs.

**Test data:** use only public structures (for example from the PDB) or synthetic molecules made from
generic SMILES. New fixtures go in `tests/conftest/` and must cite their public source. A pre-commit hook
rejects molecule files anywhere else. When in doubt, don't commit it.

**Remotes and publishing:**

- The only allowed remote is `github.com/Bioprojet-Biotech/posebusters`, which must stay private.
  Never push, open pull requests, or open issues against `maabuu/posebusters` or any other public repository.
  With `gh`, always pass `--repo Bioprojet-Biotech/posebusters`.
- Never publish to PyPI, conda-forge, or any public registry. Never run `flit publish`.
- Don't add CI steps or dependencies that send code, coverage, or data to outside services without approval.

**Runtime behaviour:** the library must not make network calls (no telemetry, no downloading structures
at runtime). New dependencies must be widely used open-source packages with permissive licences.

**For AI agents specifically:**

- Don't put internal identifiers, structures, or file contents into web searches, external tools, or pastebins.
- Don't read files outside this repository (shared drives, `~/data`, and so on) unless the user asks to.
  Even then, never copy their contents into the repository.
- If a task seems to need internal data, stop and ask. Don't make up stand-ins that look like real compounds.

## Licence

The code comes from MIT-licensed upstream. Keep `LICENSE` and the original copyright notice.
