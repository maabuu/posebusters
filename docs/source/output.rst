.. highlight:: none

.. _output:

====================================
Output reference
====================================

Every terminal renderer and result file is built from the same pose result model
(`posebusters.results`). The column names and JSON keys below depend only on the configuration.


Standard row (csv, feather, xlsx poses, DataFrame)
====================================

One row per pose. Boolean verdicts use True, False, or empty (csv) / null (json) / NA (DataFrame) when the check
was not evaluated or not applicable. Counts cover the summary checks only.

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Column
     - Meaning
   * - ``run.posebusters_version``, ``run.mode``, ``run.config_hash``
     - Version, resolved mode and SHA-256 of the effective configuration
   * - ``input.mol_pred``, ``input.mol_true``, ``input.mol_cond``
     - Input paths, ``<rdkit.Mol>`` for in-memory molecules, or empty
   * - ``pose.molecule``, ``pose.position``
     - Molecule name and pose index in the prediction file
   * - ``pose.passed``
     - True if no summary check failed
   * - ``pose.overall_severity``, ``pose.accuracy_grade``
     - Worst severity of the pose; accuracy category reported separately when selected
   * - ``pose.number_checks``, ``pose.number_passed``, ``pose.number_failed``,
     - Counts over the summary checks
   * - ``pose.number_not_evaluated``, ``pose.number_not_applicable``
     -
   * - ``category.<name>``
     - Worst severity of each category
   * - ``<check>.passed``
     - True, False, or empty / null / NA
   * - ``<check>.outcome``
     - ``pass``, ``fail``, ``not_evaluated`` or ``not_applicable``
   * - ``<check>.severity``
     - A severity level or ``none``
   * - ``<check>.value``
     - Metric used for grading, if any
   * - ``<check>.reason``
     - Why the check was not evaluated, if any

In Python, ``PoseBusters(...).bust(...)`` returns this table. The run metadata is also in
``df.attrs["posebusters"]``.


Excel workbook
====================================

``.xlsx`` (standard):

- ``run``: key / value metadata (version, mode, config hash, inputs, part number).
- ``checks``: catalog of the selected checks (id, label, category, summary, requires, metric).
- ``poses``: the standard rows above.

``.xlsx`` (extended) adds:

- ``check_results``: one row per pose and check.
- ``diagnostics``: one row per atom-level diagnostic (``ligand_atoms`` as ``3:C;17:O``,
  ``condition_atoms`` as ``845:O:ASP:A:189:OD1``, plus ``metric.<name>`` columns).
- ``raw``: raw module outputs as ``raw.<module>.<output>``.


JSON document
====================================

::

  {
    "output_version": 1,
    "run": { "posebusters_version", "mode", "mode_requested", "config_file", "base_chain",
             "config_hash", "created_at", "inputs", "aggregation", "part", "number_parts" },
    "checks": [ { "check", "label", "category", "summary", "requires", "metric", "module", "output" } ],
    "poses": [
      {
        "input": { "mol_pred", "mol_true", "mol_cond" },
        "pose": { "molecule", "position", "passed", "overall_severity", ... },
        "categories": { "<name>": "<level>" },
        "checks": { "<check>": { "passed", "outcome", "severity", "value", "reason" } },
        "diagnostics": [ ... ],   // extended only
        "raw": { ... }            // extended only
      }
    ],
    "summary": { "number_poses", "number_passed", "number_failed", "overall_severity": { ... } }
  }

NaN values are written as ``null``.


Configuration hash
====================================

``run.config_hash`` is ``sha256:`` followed by the SHA-256 of the effective compiled configuration (canonical JSON).
Output settings and parallelization (``output``, ``max_workers``, ``chunk_size``) are left out, so the hash changes
only when the checks, parameters, severities, aggregation or loading options change. Two runs with the same hash are
comparable; different hashes mean the scoring rules may differ.


Split files
====================================

``--split-size N`` writes at most N poses per file: ``results.part0001.xlsx``, ``results.part0002.xlsx``, …
Each part is a complete file with its own run header and ``part`` / ``number_parts`` when known.
