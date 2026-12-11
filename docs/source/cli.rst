.. highlight:: none

.. _ref_cli:

====================================
Command line interface
====================================

PoseBusters provides the command ``bust`` for checking generated molecules
and optionally taking a conditioning protein or ligands into account.

The command has two independent channels:

- **Terminal** (``--terminal``, optional ``--log``): human-readable print.
- **Result file** (``--output``, ``--outfmt``): machine-readable results. The file type is deduced from the extension.


Checking molecules
====================================

Check a series of molecules within one ``.sdf`` file.

.. command-output:: bust generated_molecules.sdf --terminal short
  :cwd: inputs
  :ellipsis: 21

Check a docked ligand or generated molecule conditioned on a protein.

.. command-output:: bust generated_ligands.sdf -p protein.pdb --terminal short
  :cwd: inputs
  :ellipsis: 21

Check a series of re-docked ligands against the crystal ligand and protein.

.. command-output:: bust redocked_ligand.sdf -l crystal_ligand.sdf -p protein.pdb --terminal short
  :cwd: inputs
  :ellipsis: 21

Use the ``-t`` option to bulk check multiple sets of files.

.. command-output:: bust -t molecule_table.csv --terminal short
  :cwd: inputs
  :ellipsis: 21


Terminal print and log
====================================

``--terminal`` controls what is printed (defaults come from the configuration, usually ``short``):

``short``
   Run header, one line per pose (PASS/FAIL, severity, counts), final summary.
``verbose``
   ``short``, plus categories and every check that did not pass.
``diagnostic``
   ``verbose``, plus atom-level details (bonds, clashes, residues).
``none``
   Nothing on stdout (useful on a cluster with ``--output`` / ``--log`` only).

``--log FILE`` always receives the run header, the warnings (PoseBusters and RDKit) and the summary, plus the
terminal print at the selected level. Existing log and result files need ``--overwrite``.


Result files
====================================

``--output FILE`` writes the results. The format is deduced from the extension (case-insensitive):

- ``.csv``: one row per pose (standard content only, written as poses are checked).
- ``.feather``: same rows with typed columns (needs ``pip install posebusters[feather]``).
- ``.xlsx``: workbook with run, checks and poses sheets; extended adds check_results, diagnostics and raw
  (needs ``pip install posebusters[xlsx]``).
- ``.json``: one document with run metadata, check catalog, poses and summary.
- ``.html``: interactive report.

``--outfmt`` sets the content level (default ``auto`` from the configuration):

- ``auto``: ``standard`` for tables, ``extended`` for json and html.
- ``standard``: one record per pose (see :ref:`output`).
- ``extended``: also atom-level diagnostics and raw module outputs. Only xlsx, json and html accept it.

Unknown extensions and incompatible combinations are rejected before the run starts. Large HTML or JSON
outputs trigger a warning; ``--split-size N`` writes at most N poses per file as ``results.part0001.xlsx``,
``results.part0002.xlsx``, and so on.

::

  bust generated_molecules.sdf --output results.csv
  bust generated_molecules.sdf --output report.html --outfmt extended --overwrite
  bust -t molecule_table.csv --output results.xlsx --split-size 500 --overwrite


Modes and custom configurations
====================================

By default, ``bust`` chooses the mode from the inputs: ``mol`` for molecules alone, ``dock`` with a protein,
``regen`` with a reference ligand, and ``redock`` with both. Use ``--mode`` to choose a built-in mode, for example
the faster version without the internal energy check::

  bust generated_molecules.sdf --mode mol_fast

Use ``--mode custom`` with ``--config`` (or ``--config`` alone) to run your own configuration file, see
:ref:`configuration`::

  bust generated_molecules.sdf --mode custom --config my_checks.yml

A built-in ``--mode`` cannot be combined with ``--config``.


Help
====================================

Running with the ``--help`` option prints information about the command line options.

.. command-output:: bust --help

.. command-output:: bust --version
