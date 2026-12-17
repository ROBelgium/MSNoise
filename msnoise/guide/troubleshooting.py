# Documentation module: the text below is the page "Troubleshooting" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _troubleshooting:

Troubleshooting
===============

Start with these two commands. They answer most questions:

.. code-block:: sh

    msnoise info -j          # jobs per step: Todo / In progress / Done / Failed
    msnoise config check     # parameters that do not work together

Every issue ``config check`` can report, with its fix: :ref:`project_checks`.

A step reports Failed jobs
--------------------------

``run-workflow`` prints ``⚠ … N job(s) Failed``. The worker log says why:
in a terminal the steps draw progress bars, the warnings and errors are printed
above them and every line is in ``logs/<step>_<time>.log`` (path printed at
the end). ``--no-progress`` (``msnoise --no-progress utils run-workflow``),
``-v`` or ``MSNOISE_PROGRESS=0`` print the lines on screen instead, as does
any output to a file or a pipe. Fix the cause, then put the jobs back to Todo and run again:

.. code-block:: sh

    msnoise reset mwcs_1          # Failed (and In progress) jobs of mwcs_1
    msnoise utils run-workflow

When a batch crashes, its jobs are marked Failed and the worker goes on with
the next jobs. One bad pair does not stop the step. Exit codes, for scripts:
a worker command (``msnoise cc stack`` …) exits 0 even when some of its jobs
failed; ``msnoise utils run-workflow`` exits 1 when any step left Failed
jobs. Check ``msnoise info -j`` (Failed counts) in unattended runs.

Jobs stay In progress
---------------------

A worker was killed (Ctrl-C, out of memory, end of an HPC allocation) while it
held jobs. ``run-workflow`` says ``N job(s) left In progress``. When no worker
is running, ``msnoise reset <step>`` puts them back to Todo. The web Jobs page
does the same with *Retry failed/stuck*.

Following a run from another terminal
-------------------------------------

``msnoise utils watch`` draws the bars of a project from the jobs table: for
workers started by hand, on several machines or by a scheduler. It stops when
no job is left Todo or In progress. The ``utils watch --step cc`` option
limits it to some steps.

"No REF for …" / refstack jobs Failed
-------------------------------------

The reference (fixed dates) is built from the moving stacks inside
``refstack.ref_begin`` … ``ref_end``. Check that:

* the stacks ran first (``run-workflow`` orders them correctly);
* the reference period has data: ``msnoise config check`` warns when it does not.

Then ``msnoise reset refstack`` and run again.

"Nothing to do"
---------------

No job is Todo. What to run depends on what changed:

* New data: ``msnoise scan-archive`` then ``msnoise new-jobs``.
* A parameter changed: ``msnoise reset <step> -a -d``. ``config set``
  prints this command, with the number of jobs it concerns.
* A new set or band: ``msnoise reset <upstream step> -a -d``. For
  example, ``msnoise reset cc -a -d`` after ``config add-band``, or
  ``msnoise reset refstack -a -d`` after copying an MWCS set.

"database is locked" (SQLite)
-----------------------------

SQLite does not handle several writers well. Run with one worker (no ``-t``),
or move the project to PostgreSQL/MySQL (see :doc:`installation`, MSNoiseDB)
for parallel processing.

A dv/v curve in the web Results looks old
-----------------------------------------

The Results page says *Not up to date* when jobs are still Todo or Failed
in the dv/v step or before it. Run the workflow, or fix the failed jobs.

The modified data of a day are not reprocessed
----------------------------------------------

``scan-archive --crondays N`` only looks at files changed in the last N
days. Use ``msnoise scan-archive --init`` to re-scan everything, then
``msnoise new-jobs``. The changed days are processed again, along with
everything computed from them (stacks whose window contains them, the
reference if they fall in its period, dv/v).

Reporting a problem
-------------------

Include the output of ``msnoise utils bugreport -s -m``, ``msnoise info -j``
and ``msnoise config check``. Also include the export of the project
(``msnoise db export-yaml project.yaml``), which holds no data or passwords.
'''
