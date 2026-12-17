# Documentation module: the text below is the page "Writing the documentation"
# of the MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _writing_docs:

Writing the documentation
=========================

The documentation lives in the Python files, next to the code it describes:
whoever changes the code sees the text to update in the same file. The ``.rst`` files under ``doc/`` are stubs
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
    (``doc/_ext/msnoise_flowchart.py``, see :ref:`flow_charts`): ``# flow: text`` is a box,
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

Write as you would explain MSNoise to a colleague at the next desk: what
happens to the data, in order, with the parameter names and their values.
The readers are seismologists.

- Tell the processing in order ("first … then …"), with verbs acting on the
  data: the traces are tapered, whitened, stacked.
- One idea per sentence, 15–25 words; 3–6 sentences per paragraph. A
  sentence that needs two semicolons or three parentheses is two sentences.
- Plain verbs: *is*, *has*, *uses*, *gives*, *lets you*. Avoid robust
  (unless it is a robust estimator), seamless, leverage, comprehensive,
  powerful, fully, enables, ensures, simply, just, easy.
- "We" for the project, "you" for the reader: "we recommend …", "you can …".
- No em dashes, no arrows in prose, no emoji. A comma, a colon or a full
  stop does the job.
- Bold only for labels in the interface and table headers. No capitals for
  emphasis: rewrite the sentence instead.
- No "- **Thing** — text" bullets: a definition list or a sentence.
- Headings in sentence case ("Phase cross-correlation"). No "Overview",
  "Key points" or "Why X" sections that repeat the text.
- Every number has a unit and a source; a benchmark number links to its
  notebook and has the same value on every page. History ("before 2.0 …")
  only in the release notes.
- Say the limits plainly, and what to do about them: "PWS is not
  cross-validated", "with a rolling reference, the first 5 days have no
  measurement".
- Step pages do not show private code (``_data_bp``, array shapes): link the
  function with ``:func:``.
- Parameter definitions (config CSV): what it is, with the unit; what a
  larger or smaller value does; when it is used. Under 300 characters.
- Each command shown must exist (``tests/test_docs.py`` checks).
  Every image has ``:alt:`` text that says what it shows.

Before a pull request, check the changed files:

.. code-block:: sh

    python tools/style_check.py <changed files>

It lists em dashes, arrows in prose, "- **Term**: text" bullets and the words
above, in the rendered text only (not in code blocks or code comments).
Readers associate these marks with machine-written text. Every hit needs a
reason to stay.

Examples:

- "MSNoise 2.0 is a complete architectural overhaul. The processing pipeline
  is now driven by a workflow DAG …" becomes "Almost all of the code has
  been rewritten. A project can now run several filters, references or dv/v
  methods, and MSNoise keeps their results apart."
- "This enables mixed local+remote network processing in a single project"
  becomes "One project can read some stations from a local archive and
  others from an FDSN service."
- "``freqmin`` / ``freqmax`` are taken automatically from the parent filter
  configset — no extra configuration is needed" becomes "``freqmin`` and
  ``freqmax`` come from the filter set above this stack."

.. _flow_charts:

Flow charts
-----------

The documentation of each step shows how its worker runs. The chart is not
drawn by hand: short comments in the code mark the boxes, and the Python
structure around them (``if``, ``for``, ``while``, ``continue``…) gives the
arrows. The chart therefore changes with the code.

Comment syntax (one per line, anywhere inside the function):

``# flow: Read the files``
    A step (box). It is placed where the comment stands.
``# flow: ? Gaps in the trace?``
    A decision (diamond), on the line just above an ``if``. The ``if`` body
    is the "yes" branch, the ``else`` body the "no" branch (put its comments
    below the ``else:`` line).
``# flow: ? each station``
    A loop (hexagon), on the line just above a ``for`` or ``while``. Its body
    is repeated; ``continue`` returns to it, ``break`` leaves it.
``# flow: > msnoise.core.preprocessing.preprocess``
    Draws the flow of another function here, in a frame (one level deep; draw
    deeper functions in a chart of their own).

Statements with no comment are not drawn. An unmarked ``if``, ``for``,
``with`` or ``try`` is transparent: the comments inside it are drawn in
sequence. ``continue``, ``break`` and ``return`` are followed only in the
branches of a marked decision or loop.

In the documentation: ``.. msnoise-flow:: msnoise.s02_preprocessing.main``.

Building
--------

.. code-block:: sh

    pip install -r doc/requirements.txt
    cd doc
    sphinx-build -b html -D nbsphinx_execute=never . .build/html   # fast, no notebook output
    # as CI: execute the notebooks (changed ones only, 4 at a time), then render
    python run_notebooks.py --store _outputs --jobs 4
    MSNOISE_DOC_PREEXECUTED=1 sphinx-build -b html -j auto . .build/html

The notebooks take almost all of the build. ``run_notebooks.py`` executes them
outside Sphinx, in parallel (each in its own work folder), and keeps the
executed notebooks in ``_outputs``: a notebook runs again only when its source
changes (or with ``--force``). On CI the store is the ``doc-outputs`` branch:
pushes re-execute the changed notebooks only, the nightly build re-executes
all of them with the current code.

The data of the notebooks come from a release of ``ROBelgium/msnoise-testdata``
(:func:`msnoise.demo.data.fetch_doc_data`: Ridgecrest records, mirrors of MRP
result levels), not from the data centres: the docs build fast and always
from the same records. A new data set for a notebook: add it to
``doc_data/build.py`` in ``msnoise-testdata``, run its "Doc data release"
workflow with a new tag, then update ``DOC_DATA_VERSION``. Every data
notebook shows a "Shortcut for this documentation" box: what the shortcut is
and how to do the same with your own data.

Pull requests publish a preview at ``https://docs.msnoise.org/pr-<number>/``;
``master`` is published at ``/master/``, releases at ``/<tag>/`` and
``/latest/``.
'''
