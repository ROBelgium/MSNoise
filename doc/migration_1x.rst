.. _migration_1x:

Coming from MSNoise 1.x
=======================

MSNoise 2.x keeps the same science (cross-correlations, stacks, MWCS,
stretching, dv/v) but organises a project differently. This page maps the
1.x habits to 2.x. For a complete first run see :doc:`getting_started`.

What changed, in five points
----------------------------

1. **Config sets instead of one config table + a filters table.** Every
   step category has numbered parameter sets: ``cc_1``, ``filter_1``,
   ``filter_2``, ``stack_1``, ``mwcs_1``… A second frequency band is a
   second *filter* set (``msnoise config create-set filter``), not a row in
   a ``filters`` table.
2. **A workflow graph.** Steps are linked (``preprocess_1 → cc_1 →
   filter_1 → stack_1 / refstack_1 → mwcs_1 → …``); results are stored per
   *lineage* (the path through the graph), so several parameter branches
   coexist without overwriting each other.
   ``msnoise config show-workflow-graph`` prints the graph.
3. **Preprocessing is its own step** (``msnoise cc preprocess``), before
   the cross-correlation.
4. **Reference stacks are a separate step, run after the moving stacks**:
   ``msnoise cc stack`` then ``msnoise cc stack_refstack`` (the REF is built
   from the Done stack days).
5. **One command runs everything in order**: ``msnoise utils run_workflow``
   (``--dry-run`` to preview, ``--from``/``--until`` to run a part).

Command map
-----------

=======================================  ==========================================================  ======================================
1.x                                      2.x                                                         Note
=======================================  ==========================================================  ======================================
``msnoise install``                      ``msnoise db init`` (``--tech 1 -y`` for SQLite)            creates the default workflow
``msnoise upgrade_db``                   ``msnoise db upgrade``                                      also wires new config sets
``msnoise config set key=value``         ``msnoise config set [category[.N].]name VALUE``            e.g. ``filter.2.freqmin 1.0``
``msnoise config gui`` / ``admin``       ``msnoise admin``                                           http://127.0.0.1:5000
``data_folder`` / ``data_structure``     ``msnoise datasource set local --uri PATH --structure SDS``  local SDS, FDSN or EIDA
``msnoise populate``                     ``msnoise utils import-stationxml FILES…``                  or ``msnoise populate``
``msnoise scan_archive --init``          same
``msnoise new_jobs --init``              same                                                        creates preprocess (+ PSD) jobs
—                                        ``msnoise cc preprocess``                                   new step
``msnoise compute_cc``                   ``msnoise cc compute_cc``
``msnoise stack -m``                     ``msnoise cc stack``
``msnoise stack -r``                     ``msnoise cc stack_refstack``                               **after** ``cc stack``
``msnoise compute_mwcs``                 ``msnoise cc dtt compute_mwcs``
``msnoise compute_dtt``                  ``msnoise cc dtt compute_mwcs_dtt``                         then ``cc dtt dvv compute_mwcs_dtt_dvv``
``msnoise compute_stretching``           ``msnoise cc dtt compute_stretching``                       then ``cc dtt dvv compute_stretching_dvv``
—                                        ``msnoise cc dtt compute_wct``                              wavelet method
all of the above                         ``msnoise utils run_workflow``                              recommended
``insert into filters …``                ``msnoise config create-set filter`` + ``config set``       the new set is wired automatically
``mov_stack=1,5,10``                     ``msnoise config set stack.mov_stack "(('1D','1D'),('5D','1D'))"``
``msnoise reset CC --all``               ``msnoise reset cc -a`` (``-d`` = also downstream)
``msnoise plot dvv``                     ``msnoise cc dtt dvv plot mwcs_dvv``                        also ``stretching_dvv``, ``wavelet_dvv``
``msnoise plot ccftime A B``             ``msnoise cc plot ccftime NET.STA.LOC NET.STA.LOC``
``msnoise plot interferogram``           ``msnoise cc plot interferogram``
``msnoise plot distance``                ``msnoise cc plot distance``
``msnoise plot mwcs``                    ``msnoise cc dtt plot mwcs``
``msnoise plot dtt``                     ``msnoise cc dtt plot mwcs_dtt_day``
``msnoise plot timing``                  ``msnoise cc dtt plot mwcs_dtt_timing``
``msnoise compute_cc_rot``               ``msnoise cc rotate`` (on stacked CCFs)                    compute the 9 Z/E/N components first
``msnoise bugreport``                    ``msnoise utils bugreport``
``msnoise -t N compute_cc``              ``msnoise -t N cc compute_cc``                              parallel workers need PostgreSQL/MySQL
=======================================  ==========================================================  ======================================

Typing an old command name prints its 2.x equivalent.

Pitfalls
--------

* **Station pair names** now include the location code:
  ``NET.STA.LOC:NET.STA.LOC`` (e.g. ``BE.UCC.00:BE.MEM.00``).
* **dv/v is stored as a fraction** unless ``dvv_output_percent = Y``; the
  dv/v plots always display percent.
* **Changing which pairs exist** (enabling autocorrelations with
  ``filter.AC``, or new components) requires recreating the cross-correlation
  jobs from the preprocessing: ``msnoise reset preprocess -a -d``.
* **Results are read with** :class:`~msnoise.results.MSNoiseResult`, not by
  opening files by path (see :doc:`results`).
