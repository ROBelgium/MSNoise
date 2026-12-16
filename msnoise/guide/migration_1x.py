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
   ``msnoise config set`` (the 1.x names that changed are in the command
   map and in "What computes differently" below) and import the stations
   again. Keep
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
   a ``filters`` table. :doc:`/workflow_000/005_configsets` shows how to
   add bands and sets.
2. **A workflow graph.** Steps are linked (``preprocess_1 → cc_1 →
   filter_1 → stack_1 / refstack_1 → mwcs_1 → …``); results are stored per
   *lineage* (the path through the graph), so several parameter branches
   coexist without overwriting each other.
   ``msnoise config show-workflow-graph`` prints the graph.
3. **Preprocessing is its own step** (``msnoise cc preprocess``), before
   the cross-correlation.
4. **Reference stacks are a separate step, run after the moving stacks**:
   ``msnoise cc stack`` then ``msnoise cc refstack`` (the REF is built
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
     - ``msnoise cc refstack``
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
   * - ``msnoise qc compute_psd``
     - ``msnoise stats compute-psd``
     - then ``stats compute-psd-rms``; plots ``stats plot-psd``, ``stats plot-psd-rms``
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

What computes differently
-------------------------

A line-by-line review of the 1.x (pre-alec) and 2.0 processing code, with
both versions run on the same inputs, found the maths unchanged wherever
the method was kept: cross-correlation, the brutal and Hann whitening, the
clipping and one-bit normalisation, linear stacks, the stretched references
and the CWT agree to rounding (``tests/test_legacy_1x.py``). What differs on
purpose:

* **PCC** is PCC2 (Ventosa et al. 2019), not the ν = 1 phase
  cross-correlation of the ``phasecorr`` package; the lag sign follows CC
  (1.x PCC was mirrored, which only mattered for station pairs).
  Autocorrelations default to PCC.
* **Band-pass** for autocorrelations and ``whitening N``: Butterworth order 4
  (1.x: order 8, which rang into the coda).
* **Windows** sit on a grid from midnight and are labelled by the end of
  their slot; a window cut by the start or end of the data needs 90 % of
  its samples. **Normalisation** runs at two stages, RAMN after whitening by
  default.
* **PSD whitening** clips the spectral magnitude; 1.x clipped the complex
  spectrum on its real part, which erased the phase of the clipped bins.
* **Lanczos resampling** uses ``a = 20`` (1.x: ``a = 1``, a low-pass that
  removed ~20 % of the power at 1–4 Hz for 125 → 20 Hz).
* **MWCS** finds the delay by a coherent search (1.x unwrapped the phase from
  0 Hz, wrong beyond half a period), smooths the coherence over 7
  independent frequencies, and reports errors that account for correlated
  frequency bins. **dt/t** keeps only windows entirely inside the lag
  window, rejects by ``dtt_maxerr_cycles`` and ``dtt_maxdtt`` (1.x
  ``dtt_maxdt`` was never applied) and fits robustly (Huber). On synthetics
  1.x dt/t was biased low at low SNR and its errors 1.3–1.7× too small.
* **Stretching** errors are in dv/v (Weaver); 1.x wrote the half width of
  the correlation peak in stretch steps. 1.x did not mask the current trace's
  negative lags beyond the window.
* **WCT**: 1.x smoothed each frequency with the next frequency's scale and
  wrapped the time smoothing around the lag axis; its dv/v was ~13 % low on
  synthetics.
* **Wiener filter** splits at data gaps (1.x never did) and uses an odd box.
  **PWS** no longer halves the coherence near ±maxlag.
* **Network dv/v**: the weighted mean uses 1/err² (1.x: 1/err), the trimmed
  mean trims (1.x: no trimming), pair types are kept apart, the sign is dv/v.
  Plots lead with the median, robust to single bad pairs.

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
