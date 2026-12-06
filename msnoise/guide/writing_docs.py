# Documentation module: the text below is the page "Writing the documentation"
# of the MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _writing_docs:

Writing the documentation
=========================

The documentation lives in the Python files, next to the code it describes:
whoever changes the code (a person or an AI assistant) sees the text to update
in the same file. The ``.rst`` files under ``doc/`` are stubs
(``.. automodule::``) or are generated at build time.

Where each text lives
---------------------

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Content
     - Where
   * - A workflow step page
     - The module docstring of the step (``msnoise/s*.py``)
   * - A guide (install, concepts, recipes…)
     - A module of ``msnoise.guide``, docstring only
   * - Glossary
     - ``msnoise.guide.glossary`` (:ref:`glossary`)
   * - A parameter
     - Its row in ``msnoise/config/config_<category>.csv`` (``definition``,
       ``default``, ``unit``, ``level``)
   * - A command
     - The docstring of its click function (``msnoise/scripts/msnoise.py``)
   * - A function or class
     - Its docstring (``:param:``, ``:returns:``)
   * - A benchmark
     - A notebook ``doc/notebooks/nb_unit_*.pct.py`` (py:percent)

Step page template
------------------

Every step module docstring has the same sections, in this order:

.. code-block:: rst

    .. _step_mwcs:

    MWCS: delays between moving stacks and the reference
    ====================================================

    One paragraph: what it does, what comes before and after, when to use it.

    Run
    ---
    (the command, the options that matter)

    Parameters
    ----------
    .. msnoise-params:: mwcs

    Outputs
    -------
    (path, variables, units; how to read them with MSNoiseResult)

    Check
    -----
    (the plot command; the benchmark notebook)

    How it works
    ------------
    .. msnoise-flow:: msnoise.s05_compute_mwcs.main

    (the method, equations, references)

    .. footbibliography::

Directives and roles
--------------------

``.. msnoise-params:: <category> [<category>…]``
    Lists the parameters of the categories from the config CSV files, as
    links to their definitions; essential ones first. ``:only: a, b`` keeps
    some.

``.. msnoise-flow:: <module.function>``
    Draws the flow chart of a function from its ``# flow:`` comments
    (:mod:`msnoise.core.flowchart`): ``# flow: text`` is a box,
    ``# flow: ? text`` just above an ``if`` / ``for`` / ``while`` is a
    decision or a loop, ``# flow: > module.function`` draws another function
    inside a frame. Options: ``:title:`` (start box), ``:caption:``. A
    misplaced comment fails the build and ``tests/test_flowchart.py``: when
    you change a worker, keep its ``# flow:`` comments true.

``:confval:`cat.name```
    Link to a parameter, e.g. :confval:`mwcs.mwcs_wlen`. The older
    ``|cat.name|`` substitutions render the same link with its description.

``:term:`CCF```
    Link to the :ref:`glossary`.

Style
-----

- Short sentences, plain words, present tense. Say what the reader does or
  gets; no history ("since 1.4…") outside the release notes.
- One idea per paragraph; lists for steps and options.
- Each command shown must exist (``tests/test_doc_commands.py`` checks).
- Every image has ``:alt:`` text that says what it shows.
- Units with every number; parameters by their full name
  (``cat.name``).

Building
--------

.. code-block:: sh

    pip install -r doc/requirements.txt
    cd doc
    sphinx-build -b html -D nbsphinx_execute=never . .build/html   # fast
    sphinx-build -b html . .build/html                              # runs the notebooks

Pull requests publish a preview at ``https://docs.msnoise.org/pr-<number>/``;
``master`` is published at ``/master/``, releases at ``/<tag>/`` and
``/latest/``.
'''
