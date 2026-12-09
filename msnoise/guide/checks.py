# Documentation module: the text below is the page "Project checks" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _project_checks:

Project checks
==============

.. currentmodule:: msnoise.core.checks

Parameters can be valid one by one and wrong together: a filter band above the
Nyquist frequency, a coda window longer than ``maxlag``, a rolling reference
without reconstruction… :func:`check_project` walks the workflow graph, builds
the parameters of every lineage and runs the rules below. It is used by
``msnoise config check``, by ``msnoise utils run-workflow`` before running, and
by the web interface (live, while you edit).

.. code-block:: sh

    msnoise config check            # errors and warnings; exit code 1 on errors
    msnoise config check --all      # also the remarks (info)
    msnoise config check --json     # for scripts

Levels: ``error`` — the run would fail or give wrong results; ``warning`` —
probably not what you want; ``info`` — a remark. Each issue has a stable
``code`` (below), the steps and parameters involved, and a fix.

Catalogue
---------

Generated from the code (:func:`catalog`); ``…`` stands for values filled in
at run time.

.. msnoise-checks::
'''
