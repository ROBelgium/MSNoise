# Documentation module: the text below is the page "Logging API" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.core.log

Logging of the MSNoise commands and workers.

One handler per process, on the ``msnoise`` logger (standard
:mod:`logging`): every ``msnoise.*`` logger, including those of the core
modules, writes through it. :func:`setup` is called once by the command line
(``-q``, ``-v``) and once by each worker; :func:`msnoise.core.db.get_logger`
only returns a logger.

Format::

    2026-12-08 21:36:29 INFO    [cc 13716] start cc
    2026-12-08 21:36:29 INFO    [cc 13716] job cc_1: 2019-06-20, 3 jobs
    2026-12-08 21:36:39 INFO    [cc 13716] end cc: 15 jobs in 10.2 s

The tag is ``main`` for the command itself and ``<step> <pid>`` for a
worker. Levels: INFO for the start and end of a step, one line per batch of
jobs and the results written; DEBUG for the job bookkeeping and details;
TRACE (5, below DEBUG) for per-window lines.
'''
