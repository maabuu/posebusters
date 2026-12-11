.. highlight:: yaml

.. _configuration:

====================================
Configuration and severities
====================================

Each check reports more than pass or fail. It has an outcome and a severity, and the severities are summarised
per category and per pose. Which checks run, their parameters, thresholds and severities are set in YAML
configuration files.


Outcomes and severities
====================================

Each selected check has one of four outcomes:

``pass``
   The module output is ``True``.
``fail``
   The module output is ``False``.
``not_evaluated``
   The check could not be meaningfully run. The reason says why:

   - ``requires:<check>``: a check it depends on did not pass. For example, InChI conversion is not evaluated
     when kekulization failed, since it would fail for the same reason.
   - ``missing_input:mol_true``: an input the module needs was not given.
   - ``not_computable``: the module could not compute its output.
``not_applicable``
   There was nothing to check, for example no aromatic ring for the aromatic ring flatness check.

A failed check gets a severity level: ``info``, ``warning``, ``error`` or ``critical``. Other outcomes get ``none``
(see the ``not_evaluated`` aggregation setting below, and ``grade_passes`` for passes). Every check that can
logically run on a molecule still runs after another check failed. Only checks that ``require`` the failed check
become ``not_evaluated``.

A category gets the worst severity of its checks, and the pose gets the worst severity of its categories. The
``accuracy`` category (RMSD, SuCOS) is excluded from the overall severity and reported as ``accuracy_grade``.

The Python API and the result files always include these fields (see :ref:`output`):

- ``<check>.passed``, ``.outcome``, ``.severity``, ``.value`` and ``.reason`` for each check;
- ``category.<name>`` for each category;
- ``pose.passed``, ``pose.overall_severity``, ``pose.accuracy_grade`` and the pose counts.

.. code-block:: python

   from posebusters import PoseBusters

   df = PoseBusters("mol").bust("molecules.sdf")
   df[["pose.overall_severity", "category.representation", "sanitization.severity"]]


Default severities
====================================

Default severities are set in ``posebusters/config/defaults.yml``.

.. list-table::
   :header-rows: 1
   :widths: 20 35 45

   * - Category
     - Checks
     - Default severity on failure
   * - loading
     - MOL_PRED, MOL_TRUE and MOL_COND loaded
     - ``critical`` for the predicted molecule, ``error`` for the others
   * - representation
     - Sanitization, valence, kekulization, InChI convertible
     - ``warning`` if the only problem is kekulization and adding a hydrogen or a charge to an aromatic nitrogen
       fixes it, ``error`` otherwise. InChI conversion is ``warning`` and requires valence and kekulization.
   * - composition
     - All atoms connected, no radicals
     - ``warning`` for several fragments, ``error`` if the largest fragment has less than 75 % of the heavy atoms;
       ``error`` for radicals
   * - reference_identity
     - Molecular formula, bonds, stereochemistry
     - ``critical`` for formula and bonds; stereochemistry is ``error`` and requires them
   * - internal_geometry
     - Bond lengths and angles, internal clash, ring and double bond flatness
     - ``warning``, ``error`` when the worst deviation is above 0.5 (relative error, overlap or distance in Å)
   * - energy
     - Internal energy
     - ``error``; a passing pose with an energy ratio above 7 is ``warning``
   * - environment
     - Distances and volume overlaps with protein, cofactors and waters
     - ``error`` for a ligand too far from the protein; ``warning`` for clashes, ``error`` below 0.6 of the
       summed radii or above 15 % volume overlap with the protein or organic cofactors
   * - accuracy
     - RMSD, SuCOS
     - ``warning``; RMSD above 3 Å is ``error`` and a passing RMSD above 1 Å is ``info``

Molecules that cannot be kekulized are still checked: geometry and flatness checks use the aromatic bonds as
written, and the internal energy uses the repaired molecule.


Modes
====================================

The built-in modes ``mol``, ``gen``, ``regen``, ``dock`` and ``redock`` (and their ``_fast`` versions without the
internal energy) select checks from ``defaults.yml``. A mode file only lists the selected checks, in column order:

.. code-block:: yaml

   version: 2
   base: defaults
   checks:
     - mol_pred_loaded
     - sanitization
     - ...

The ``custom`` mode reads your own configuration file:

.. code-block:: python

   PoseBusters("custom", config_path="my_checks.yml")
   PoseBusters(config_path="my_checks.yml")  # same

.. code-block:: bash

   bust molecules.sdf --mode custom --config my_checks.yml
   bust molecules.sdf --config my_checks.yml  # same


Custom configuration files
====================================

A custom file is merged on top of its ``base``: a built-in mode, ``defaults`` (the default), or another YAML file
(relative to the file that names it). When merging:

- mappings are merged key by key;
- lists and other values replace the base value;
- ``null`` removes a key.

The check selection is inherited from the base and can be changed with:

``enable``
   Checks added to the selection.
``disable``
   Checks removed from the selection.
``select``
   The full selection, in column order (``checks`` given as a list does the same).

Checks defined in the file that are not in the base are selected automatically.

.. code-block:: yaml

   version: 2
   base: mol

   # checks to drop
   disable: [internal_energy]

   # module parameters
   modules:
     geometry:
       params:
         threshold_bad_bond_length: 0.3

   checks:
     # stricter severity for an existing check
     all_atoms_connected:
       severity: error
     # a sanitization failure is never worse than a warning
     sanitization:
       severity: warning
     # different grading bands (replace the list)
     bond_lengths:
       grading:
         direction: max
         bands: [{ above: 0.3, level: error }, { above: 1.0, level: critical }]
     # a new check on an existing module output, not shown in the pass/fail table
     strict_bond_lengths:
       module: geometry
       output: bond_lengths_within_bounds
       category: internal_geometry
       summary: false
       severity: info

   aggregation:
     not_evaluated: warning # give checks that could not be evaluated a severity
     exclude_from_overall: [] # include accuracy in the overall severity

Configuration keys
------------------------------------

``version``
   Must be ``2``.
``base``
   Configuration to merge on top of (``defaults`` if omitted, ``null`` for a self-contained file).
``severity_levels``
   Level names from least to most severe.
``aggregation``
   ``category`` and ``overall`` (only ``worst``), ``exclude_from_overall`` (categories reported in
   ``accuracy_grade``), and ``not_evaluated`` (``ignore`` or a level given to checks that were not evaluated).
``skip_blocked_modules``
   If ``true``, a module is not run when all its checks are blocked by a ``requires``. This is faster, but its
   pass/fail columns are then empty.
``output``
   Defaults for the ``bust`` command: ``terminal`` (``short``, ``verbose``, ``diagnostic`` or ``none``) and
   ``outfmt`` (``auto``, ``standard`` or ``extended``). Overridden by ``--terminal`` and ``--outfmt``. Not part of
   the configuration hash.
``modules``
   Computations by identifier: ``name`` (display name), ``function``, ``params``, ``rename_outputs`` and
   ``rename_suffix``. Unknown functions or parameters are rejected.
``checks``
   Checks by identifier, or a list giving the selection:

   - ``module`` and ``output``: the boolean module output deciding pass (``True``) or fail (``False``);
   - ``label``: display name of the check;
   - ``category``: category the severities are aggregated in;
   - ``summary``: whether the check counts in ``pose.passed`` and the pose counts (default ``true``);
   - ``requires``: checks that must pass for this check to be evaluated;
   - ``metric``: module output holding the value used for grading, reported in ``<check>.value``;
   - ``severity``: a level, or rules ``{when: {<output>: <value>}, level: <level>}`` where the first matching rule
     wins and a rule without ``when`` always matches;
   - ``grading``: ``direction`` (``max``: bands with ``above``; ``min``: bands with ``below``), ``bands`` and
     ``grade_passes``. A failure gets the worst of its severity and the matched bands. With ``grade_passes``,
     a pass also gets the level of a matched band;
   - ``not_applicable_when``: module outputs and values for which the check is ``not_applicable``.
``select``, ``enable``, ``disable``
   Selection changes, see above.
``loading``
   Options for loading ``mol_pred``, ``mol_true`` and ``mol_cond``.

Configuration errors (unknown keys, levels, checks or parameters, invalid bands, dependency cycles) raise
``posebusters.config_loader.ConfigError`` with a message naming the problem.

Configurations in the previous format (a list of ``modules`` with ``chosen_binary_test_output``) are still
accepted with a ``DeprecationWarning``: each chosen output becomes a check with severity ``error``.


Adding a check
====================================

A check function can output extra values (for example a repairability flag or a continuous metric) without
changing the pass/fail table. Register the module and the check in ``defaults.yml``, set ``summary: false`` if it
should not be a new column, and use its outputs in ``severity`` rules, ``metric`` or ``not_applicable_when``.
