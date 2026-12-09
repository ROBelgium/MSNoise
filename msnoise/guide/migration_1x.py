# Documentation module: the text below is the page "Coming from MSNoise 1.x" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _migration_1x:

Coming from MSNoise 1.x
=======================

MSNoise 2.x keeps the same science (cross-correlations, stacks, MWCS,
stretching, dv/v) but organises a project differently. This page maps the
1.x habits to 2.x. For a complete first run see :doc:`getting_started`.

.. important::

   A 1.x database cannot be upgraded in place: ``msnoise db upgrade`` only
   upgrades 2.x projects. Create a new project in a new folder
   (:doc:`getting_started`), set the same parameters with
   ``msnoise config set`` (table below) and import the stations again. Keep
   the 1.x folder to compare results.

   :doc:`comparison` shows what to expect: the same long-term dv/v, NaN
   where 1.x reported noise (decorrelated days), and day labels one day
   later than 1.6.5 (2.0 labels a stack by the end of its window).

What changed, in five points
----------------------------

1. **Config sets instead of one config table + a filters table.** Every
   step category has numbered parameter sets: ``cc_1``, ``filter_1``,
   ``filter_2``, ``stack_1``, ``mwcs_1``… A second frequency band is a new
   branch (``msnoise config add-band FMIN FMAX``), not a row in
   a ``filters`` table.
2. **A workflow graph.** Steps are linked (``preprocess_1 → cc_1 →
   filter_1 → stack_1 / refstack_1 → mwcs_1 → …``); results are stored per
   *lineage* (the path through the graph), so several parameter branches
   coexist without overwriting each other.
   ``msnoise config show-workflow-graph`` prints the graph.
3. **Preprocessing is its own step** (``msnoise cc preprocess``), before
   the cross-correlation.
4. **Reference stacks are a separate step, run after the moving stacks**:
   ``msnoise cc stack`` then ``msnoise cc stack-refstack`` (the REF is built
   from the Done stack days).
5. **One command runs everything in order**: ``msnoise utils run-workflow``
   (``--dry-run`` to preview, ``--from``/``--until`` to run a part).

Command map
-----------

.. list-table::
   :header-rows: 1
   :widths: 30 45 25

   * - 1.x
     - 2.x
     - Note
   * - ``msnoise install``
     - ``msnoise db init`` (``--tech 1 -y`` for SQLite)
     - creates the default workflow
   * - ``msnoise upgrade-db``
     - new project (see above)
     - ``db upgrade`` is for 2.x projects
   * - ``msnoise config set key=value``
     - ``msnoise config set [category[.N].]name VALUE``
     - e.g. ``filter.2.freqmin 1.0``
   * - ``msnoise config gui`` / ``admin``
     - ``msnoise admin``
     - local only; ``--host 0.0.0.0`` to share
   * - ``data_folder`` / ``data_structure``
     - ``msnoise datasource set local --uri PATH --structure SDS``
     - local SDS, FDSN or EIDA
   * - ``msnoise populate``
     - ``msnoise utils import-stationxml FILES…``
     - or ``msnoise populate``
   * - ``msnoise scan-archive --init``
     - same
     -
   * - ``msnoise new-jobs --init``
     - same
     - creates preprocess (+ PSD) jobs
   * - —
     - ``msnoise cc preprocess``
     - new step
   * - ``msnoise compute_cc``
     - ``msnoise cc compute-cc``
     -
   * - ``msnoise stack -m``
     - ``msnoise cc stack``
     -
   * - ``msnoise stack -r``
     - ``msnoise cc stack-refstack``
     - after ``cc stack``
   * - ``msnoise compute_mwcs``
     - ``msnoise cc dtt compute-mwcs``
     -
   * - ``msnoise compute_dtt``
     - ``msnoise cc dtt compute-mwcs-dtt``
     - then ``cc dtt dvv compute-mwcs-dtt-dvv``
   * - ``msnoise compute_stretching``
     - ``msnoise cc dtt compute-stretching``
     - then ``cc dtt dvv compute-stretching-dvv``
   * - —
     - ``msnoise cc dtt compute-wct``
     - wavelet method
   * - all of the above
     - ``msnoise utils run-workflow``
     - recommended
   * - ``insert into filters …``
     - ``msnoise config add-band FMIN FMAX``
     - filter, MWCS band and all steps after them
   * - ``mov_stack=1,5``
     - ``msnoise config set stack.mov_stack "(('1D','1D'),('5D','1D'))"``
     -
   * - ``msnoise reset CC --all``
     - ``msnoise reset cc -a`` (``-d`` = also downstream)
     -
   * - ``msnoise plot dvv``
     - ``msnoise cc dtt dvv plot mwcs-dvv``
     - also ``stretching-dvv``, ``wavelet-dvv``
   * - ``msnoise plot ccftime A B``
     - ``msnoise cc plot ccftime NET.STA.LOC NET.STA.LOC``
     -
   * - ``msnoise plot interferogram``
     - ``msnoise cc plot interferogram``
     -
   * - ``msnoise plot distance``
     - ``msnoise cc plot distance``
     -
   * - ``msnoise plot mwcs``
     - ``msnoise cc dtt plot mwcs``
     -
   * - ``msnoise plot dtt``
     - ``msnoise cc dtt plot mwcs-dtt-day``
     -
   * - ``msnoise plot timing``
     - ``msnoise cc dtt plot mwcs-dtt-timing``
     -
   * - ``msnoise compute_cc_rot``
     - ``msnoise cc rotate`` (on stacked CCFs)
     - 9 Z/E/N components, see pitfalls
   * - ``msnoise bugreport``
     - ``msnoise utils bugreport``
     -
   * - ``msnoise -t N compute_cc``
     - ``msnoise -t N cc compute-cc``
     - parallel workers need PostgreSQL/MySQL

The 1.x command names are gone: use the table above (an unknown command
suggests close 2.x names). Parameters are set with
``msnoise config set NAME VALUE``, where NAME is ``name``,
``category.name`` or ``category.N.name`` (config set N); the 1.x form
``name=value`` is no longer accepted. Negative values need no quoting
(``msnoise config set refstack.ref_begin -5``).

Pitfalls
--------

* **Station pair names** now include the location code:
  ``NET.STA.LOC:NET.STA.LOC`` (e.g. ``BE.UCC.00:BE.MEM.00``).
* **dv/v units:** the aggregated dv/v is in percent by default
  (``dvv_output_percent = Y``); per-pair dt/t and stretching files stay
  fractions. The dv/v plots always display percent.
* **Moving stacks are labelled at the end of their window:** the stack of
  the window ending on day D is stamped D+1 00:00 (1.x stamped D). Compare
  1.x and 2.x curves with a one-day shift.
* **Relative reference periods:** in 1.x ``ref_begin = -100`` meant "a fixed
  REF over the last 100 days". In 2.x a negative ``ref_begin``/``ref_end``
  is a *rolling* reference: each window gets the mean of the
  ``ref_begin``..``ref_end`` previous windows (``ref_end = -1``: up to the
  previous one). For a fixed REF use dates.
* **Rotation (R/T components)** is done on the stacked Z/E/N tensor and is
  only valid when the processing keeps the relative amplitudes of Z, E and
  N: ``cc.whitening N``, ``cc.time_norm_before_whiten 0`` and
  ``cc.time_norm_after_whiten 0``, ``cc_normalisation NO``,
  ``cc_type CC``, linear stacks, no Wiener filter, and responses removed
  (``preprocess.remove_response Y``) when E and N gains differ.
  ``msnoise cc rotate`` lists what is wrong and refuses otherwise
  (``--force`` to run anyway).
* **Time-domain normalisation:** 1.x ``windsorizing`` is
  ``cc.time_norm_before_whiten`` (same values: k > 0 clip at k σ, -1
  one-bit, -2 RAMN, 0 none). ``cc.time_norm_after_whiten`` normalises again
  per filter, after the whitening (or the band-pass for autocorrelations).
* **run_workflow** reports jobs that end Failed (e.g. a pair without
  reference) and carries on with the other pairs; it exits 1 at the end.
* **Changing which pairs exist** (enabling autocorrelations with
  ``filter.AC``, or new components) requires recreating the cross-correlation
  jobs from the preprocessing: ``msnoise reset preprocess -a -d``.
* **Reading results:** use :class:`~msnoise.results.MSNoiseResult`, do not
  open files by path (see :doc:`results`).
'''
