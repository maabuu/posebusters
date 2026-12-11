![PoseBusters](docs/source/_static/logo_banner.png)

# PoseBusters

Plausibility checks for generated molecule poses (generated molecules, docked or re-docked ligands).

This repository is Bioprojet's private fork of
[PoseBusters](https://github.com/maabuu/posebusters) (MIT, © Martin Buttenschoen),
based on upstream v0.7.0. It is the source of truth for our usage: severity-graded checks,
configurable YAML modes, structured result files, and the `bust` CLI described below.
We do not publish this package to PyPI and we do not contribute changes back to upstream from this repository.

Paper: [Chemical Science](https://pubs.rsc.org/en/content/articlelanding/2024/sc/d3sc04185a) ·
Preprint: [arXiv](https://arxiv.org/abs/2308.05777)

## Installation

Requires Python 3.10+.

```bash
# from this repository
uv sync

# optional extras for Excel / Feather result files
uv sync --extra xlsx      # openpyxl
uv sync --extra feather   # pyarrow
uv sync --extra all
```

The `bust` command is then available via `uv run bust`, or after activating the environment.

## What is checked

Built-in modes select checks from a catalog (`posebusters/config/defaults.yml`):

| Mode | Typical inputs | Focus |
|------|----------------|--------|
| `mol` / `mol_fast` | predicted molecule | chemistry, geometry, energy |
| `dock` / `dock_fast` | ligand + protein | + protein–ligand clashes and volume |
| `redock` / `redock_fast` | ligand + reference + protein | + identity and RMSD / SuCOS |
| `gen` / `gen_fast` | generated ligand + reference + protein | generation-oriented suite |
| `regen` / `regen_fast` | generated ligand + reference | without protein environment |

`_fast` modes skip the internal-energy check. With `--mode auto` (default), the mode is chosen from the inputs.

Each check has an **outcome** (`pass`, `fail`, `not_evaluated`, `not_applicable`) and a **severity**
(`info`, `warning`, `error`, `critical`, or `none`). Categories and the pose get the worst severity.
The `accuracy` category (RMSD, SuCOS) is reported separately as `accuracy_grade`.

A failure does not stop the rest of the suite: only checks that `require` a failed check become
`not_evaluated` (for example InChI conversion after a kekulization failure).

## Command-line usage

`bust` has two independent channels:

1. **Terminal** (`--terminal`, optional `--log`) — for people.
2. **Result file** (`--output`, `--outfmt`) — for programs. The file type is deduced from the extension.

```bash
# Check generated molecule poses (auto → mol).
bust molecule_pred.sdf
bust molecule_a.sdf molecule_b.sdf

# Docked ligand vs protein (auto → dock).
bust ligand_pred.sdf -p protein.pdb

# Re-docked ligand vs crystal ligand and protein (auto → redock).
bust ligand_pred.sdf -l crystal_ligand.sdf -p protein.pdb

# Several cases from a CSV table (columns mol_pred, mol_true, mol_cond).
bust -t file_table.csv

# Explicit mode and human-readable detail.
bust ligand_pred.sdf -p protein.pdb --mode dock_fast --terminal verbose

# Persist results (format from the extension).
bust ligand_pred.sdf -p protein.pdb --output results.csv
bust ligand_pred.sdf -p protein.pdb --output report.html --outfmt extended --overwrite
bust -t file_table.csv --output results.xlsx --split-size 500 --overwrite

# Custom configuration (YAML merged on top of its base).
bust ligand_pred.sdf --config my_checks.yml --output results.json --overwrite

# Cluster-friendly: no stdout, log + CSV.
bust -t file_table.csv --terminal none --log run.log --output results.csv --overwrite
```

### Terminal (`--terminal`)

| Value | Content |
|-------|---------|
| `short` (default) | Run header, one line per pose (PASS/FAIL, severity, counts), summary |
| `verbose` | + categories and checks that did not pass |
| `diagnostic` | + atom-level details (bonds, clashes, residues) |
| `none` | Silence stdout |

`--log FILE` always receives the header, PoseBusters/RDKit warnings and the summary, plus the terminal print.

### Result files (`--output`)

| Extension | Kind | Content levels |
|-----------|------|----------------|
| `.csv` | table | `standard` only (streamed) |
| `.feather` | table | `standard` only (`posebusters[feather]`) |
| `.xlsx` | workbook | `standard` or `extended` (`posebusters[xlsx]`) |
| `.json` | document | `standard` or `extended` |
| `.html` | report | `standard` or `extended` |

`--outfmt auto` (default) means `standard` for tables and `extended` for json/html.
`extended` adds atom-level diagnostics and raw module outputs (xlsx sheets / nested JSON / HTML depictions).

Unknown extensions and incompatible combinations are rejected **before** the run.
Existing files require `--overwrite`. Large outputs can be split with `--split-size N`
(`results.part0001.xlsx`, …).

Each result row includes run metadata (`run.mode`, `run.config_hash`, …), inputs, pose verdicts,
per-check `.passed` / `.outcome` / `.severity` / `.value` / `.reason`, and category severities.
See `docs/source/output.rst`.

## Python API

```python
from posebusters import PoseBusters

# One standard row per pose (severity and outcomes included).
df = PoseBusters("dock").bust("ligand.sdf", mol_cond="protein.pdb")
df[["pose.passed", "pose.overall_severity", "sanitization.severity"]]

# Stream structured results (optionally with atom-level diagnostics).
for pose in PoseBusters("mol").iter_results("molecules.sdf", extended=True):
    print(pose.summary.overall_severity, pose.diagnostics)

# Custom configuration file.
df = PoseBusters("custom", config_path="my_checks.yml").bust("ligand.sdf")

# Table of paths.
import pandas as pd
table = pd.read_csv("file_table.csv")
df = PoseBusters("redock").bust_table(table)
```

`df.attrs["posebusters"]` holds the run metadata, including `config_hash`
(`sha256:…` of the effective configuration; output and parallelization settings are excluded).

## Configuration

- `posebusters/config/defaults.yml` — catalog of modules and checks (schema version 2): parameters,
  categories, dependencies, severities and grading bands.
- `posebusters/config/<mode>.yml` — selection and column order for each built-in mode.
- A custom YAML file (`--config` / `config_path=`) merges on top of its `base` (default: `defaults`).
  Use `enable` / `disable` / `select`, override module `params`, and change check severities or grading.

Example custom file:

```yaml
version: 2
base: mol
disable: [internal_energy]
modules:
  geometry:
    params:
      threshold_bad_bond_length: 0.3
checks:
  sanitization:
    severity: warning
output:
  terminal: short
  outfmt: auto
```

Full reference: `docs/source/configuration.rst` and `docs/source/output.rst`.

## Development

```bash
uv sync                          # installs the default, dev and test groups
uv run pytest                    # unit tests (skips tests marked integration)
uv run pytest --doctest-modules  # as CI does
uv run pre-commit run --all-files
uv run pre-commit install        # install the git hook once
```

Guidance for contributors and agents: [`AGENTS.md`](AGENTS.md).
Test fixtures must use public structures only (under `tests/conftest/`).

## Documentation

Sphinx sources live under `docs/`. Build them locally if needed:

```bash
uv sync --group docs
uv run sphinx-build -b html docs/source docs/build/html
```

Upstream documentation for the original project:
[https://posebusters.readthedocs.io](https://posebusters.readthedocs.io).

## Citation

For the scientific method and the docking-method comparison study:

```bibtex
@article{buttenschoen2024posebusters,
  title = {{{PoseBusters}}: {{AI-based}} Docking Methods Fail to Generate Physically Valid Poses or Generalise to Novel Sequences},
  shorttitle = {{{PoseBusters}}},
  author = {Buttenschoen, Martin and Morris, Garrett M. and Deane, Charlotte M.},
  year = "2024",
  journal = "Chemical Science",
  volume = "15",
  issue = "9",
  pages = "3130-3139",
  publisher = "The Royal Society of Chemistry",
  doi = "10.1039/D3SC04185A",
  url = "http://dx.doi.org/10.1039/D3SC04185A",
}
```

Data used in the paper: [https://zenodo.org/record/8278563](https://zenodo.org/record/8278563).

## Licence

MIT. Keep the upstream copyright notice; see [`LICENSE`](LICENSE).

## Thanks

This program uses software written by other people. Notably:

- RDKit — [https://github.com/rdkit/rdkit](https://github.com/rdkit/rdkit)
- Pandas — [https://github.com/pandas-dev/pandas](https://github.com/pandas-dev/pandas)
