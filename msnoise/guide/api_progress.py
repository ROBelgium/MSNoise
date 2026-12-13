# Documentation module: the text below is the page "Progress API" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.core.progress

Progress of a run, read from the job table.

The workers never draw anything: every job is a row of the ``jobs`` table
with a flag (``T`` to do, ``I`` in progress, ``D`` done, ``F`` failed), so
the progress of any step, of any number of workers on any number of
machines, is a count of these flags. :func:`snapshot` makes that count;
:class:`ProgressView` draws one bar per step with :mod:`rich`:

.. code-block:: text

    preprocess  ━━━━━━━━━━━━━━━━━━━━━━━━  1825/1825 jobs  done      4:12
    cc          ━━━━━━━━━━━╸━━━━━━━━━━━━   912/1825 jobs  3.1/s  ETA 4:55  2 failed
    stack       ━━━━━━━━━━━━━━━━━━━━━━━━     0/45   jobs  waiting

Shown, when the output is a terminal, by ``msnoise utils run-workflow`` and
by every step command (``msnoise cc compute-cc``…): the log lines then go to
``logs/<step>_<time>.log`` in the project folder; errors are printed above
the bars, warnings are counted (the number is printed at the end of each
step). ``msnoise scan-archive`` draws a bar of the folders scanned (log in
``logs/scan_archive_<time>.log``). ``msnoise utils watch`` follows the
workers of a project from another terminal. ``--no-progress``, ``-v`` or
``MSNOISE_PROGRESS=0`` print the log lines instead.
'''
