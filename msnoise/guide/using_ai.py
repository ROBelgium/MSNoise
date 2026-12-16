# Documentation module: the text below is the page "Using MSNoise with an AI assistant" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _using_ai:

Using MSNoise with an AI assistant
==================================

AI assistants (chat models, coding agents) are good at explaining a
parameter, writing a project YAML, reading an error or writing analysis code
with :class:`~msnoise.results.MSNoiseResult`. Their weak point: most of what
they learned about MSNoise is the 1.x series (2013–2024). Left alone they
propose the 1.x commands (``install``, ``compute_cc``), ``config set
key=value`` or a ``filters`` table, which do not exist in 2.x. The fix is to give them the
code and the documentation of the version you run.

.. contents::
    :local:

Give it the source: clone MSNoise
---------------------------------

The best context is the repository itself, at the version you use: the
parameters (``msnoise/config/config_*.csv``: name, default, meaning, unit,
allowed values, when they apply), the documentation (``msnoise/guide/*.py``
and the step modules ``msnoise/s*.py``, whose docstrings are the pages of
this site), the commands (``msnoise/scripts/msnoise.py``) and the tests.

.. code-block:: sh

    git clone https://github.com/ROBelgium/MSNoise.git
    cd MSNoise
    git checkout master            # or the tag of your release
    msnoise --version              # the version you run

With a coding agent (it reads files and runs commands), open it in that
folder, or in your project folder with the clone next to it, and start with:

.. code-block:: text

    You are helping me with MSNoise 2. The MSNoise source is in ./MSNoise
    (version: <msnoise --version>). Before answering, read
    ARCHITECTURE.md, the relevant page in MSNoise/msnoise/guide/ or the
    step module MSNoise/msnoise/sNN_*.py, and the parameters in
    MSNoise/msnoise/config/config_*.csv. Do not use MSNoise 1.x commands
    or parameters. Use the msnoise CLI to change the project, never SQL.
    Cite the file you rely on.

With a chat assistant (no file access), attach or paste the relevant files:
the guide page or step module of the question and its ``config_*.csv``.

Without the code: llms.txt
--------------------------

The documentation site publishes two plain-text files for assistants:
``llms.txt`` (every page with its link, by section) and ``llms-full.txt``
(the text of the documentation pages, without the notebooks, the
Python API and the command reference: for those, the source is better). Give the
assistant their address, or attach ``llms-full.txt``. They follow the
version of the documentation they come from.

Give it your project
--------------------

These outputs describe your project without secrets:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Command
     - What it gives
   * - ``msnoise db export-yaml project.yaml``
     - every non-default parameter, the workflow, data sources and stations
   * - ``msnoise config check``
     - what does not fit (bands, lag windows, references…)
   * - ``msnoise config explain NAME``
     - the meaning, default and values of one parameter (an unknown name is
       an error: a quick test of a name the assistant proposes)
   * - ``msnoise info -j``
     - the jobs per step (To do, Done, Failed)
   * - ``msnoise utils run-workflow --dry-run``
     - what would run, in which order
   * - ``msnoise utils bugreport -s -m``
     - system and package versions
   * - the worker log of a failed step
     - the error

Do not paste ``db.ini``: it holds the database credentials in plain text.
``bugreport -e`` lists the environment variables; it hides those named
``*PASS*``, ``*TOKEN*``, ``*SECRET*`` and ``*KEY*``, not user names.

Check what it proposes
----------------------

- Run ``msnoise config check`` after any change of parameters, and
  ``msnoise utils run-workflow --dry-run`` before running.
- Every parameter name must exist: ``msnoise config explain NAME``.
- Try new settings on a small period or the Quickstart dataset first
  (:doc:`Quickstart notebook <notebooks/nb_quickstart_demo>`), then reset
  and run the real project (:ref:`reprocess_data`).
- A claim about the method should come with a page or a file: the step page
  (*How it works*), :doc:`methods`, :doc:`audit_chain`. If the assistant
  cannot point to one, check it.
- Read results with :class:`~msnoise.results.MSNoiseResult`, not by parsing
  output paths (they follow the lineage, :ref:`concepts_output_paths`).
'''
