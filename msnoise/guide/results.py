# Documentation module: the text below is the page "Reading outputs with MSNoiseResult" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.results

MSNoiseResult — user-facing class for loading computed results.

``MSNoiseResult`` is the **recommended entry point** for reading any output
produced by the MSNoise pipeline from a notebook or script.  You do not need
to know the on-disk path layout or the low-level ``core.io`` functions: just
build a result object for your lineage and call the appropriate ``get_*``
method.

Build it with :meth:`~MSNoiseResult.from_ids`, :meth:`~MSNoiseResult.from_names`
or :meth:`~MSNoiseResult.list` in a project. Without a database (a project
archive), use :class:`~msnoise.project.MSNoiseProject` (:doc:`project`).

For the full reference see :class:`msnoise.results.MSNoiseResult`.

Dynamic method gating
---------------------

Methods are dynamically gated: only methods whose required step category is
present in the lineage are exposed.  Accessing an unavailable method raises
``AttributeError`` with a clear message, and the method is absent from
``dir()`` and tab-completion, so Jupyter's autocomplete only shows what is
actually readable.

Constructing a result object (DB-connected)
--------------------------------------------

Use :meth:`MSNoiseResult.from_ids` with the integer config-set numbers for
each step you want to include.  You only need to go as far down the pipeline
as the data you want to read::

    from msnoise.results import MSNoiseResult
    from msnoise.core.db import connect

    db = connect()

    # ----- read stacked CCFs and everything downstream -----
    r = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1,
                               stack=1, refstack=1)
    da = r.get_ccf("BE.UCC.--:BE.MEM.--", "ZZ", ("1D", "1D"))

    # ----- read all the way to dv/v -----
    r_dvv = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1,
                                   stack=1, refstack=1,
                                   mwcs=1, mwcs_dtt=1, mwcs_dtt_dvv=1)
    ds = r_dvv.get_dvv(pair_type="CC", components="ZZ", mov_stack=("1D", "1D"))

    # ----- to pandas / CSV (any get_* result) -----
    df = MSNoiseResult.to_dataframe(ds)   # index: times
    df.to_csv("dvv_CC_ZZ_1D.csv")

    # Only methods valid for this lineage are visible: on a lineage
    # ending at filter, get_ccf raises AttributeError, get_ccf_raw works.

Available get_* methods
------------------------

.. list-table::
   :header-rows: 1
   :widths: 30 25 45

   * - Method
     - Requires in lineage
     - Returns
   * - ``get_ccf_raw``
     - ``cc``
     - Raw per-window or daily-stacked CCFs written by ``compute-cc``
   * - ``get_ccf``
     - ``stack``
     - Moving-stacked CCFs written by ``stack``
   * - ``get_ref``
     - ``refstack``
     - Reference stacks written by ``refstack``
   * - ``get_mwcs``
     - ``mwcs``
     - MWCS results written by ``compute-mwcs``
   * - ``get_mwcs_dtt``
     - ``mwcs_dtt``
     - MWCS dt/t results written by ``compute-mwcs-dtt``
   * - ``get_stretching``
     - ``stretching``
     - Stretching results written by ``compute-stretching``
   * - ``get_spectro``
     - ``spectro``
     - df/f (spectroscopy) written by ``compute-spectro``, same layout as stretching
   * - ``get_wct``
     - ``wavelet``
     - Wavelet coherence results written by ``compute-wct``
   * - ``get_wct_dtt``
     - ``wavelet_dtt``
     - WCT dt/t results written by ``compute-wct-dtt``
   * - ``get_dvv``
     - any dvv step
     - Aggregated dv/v written by ``compute_<method>_dvv``
   * - ``get_dvv_pairs``
     - any dvv step
     - dv/v of every pair (``pair``, ``times``); ``pairs=`` / ``stations=`` select
   * - ``get_dvv_pair``
     - any dvv step
     - dv/v of one pair, e.g. ``get_dvv_pair("JRC2:TOW2", "ZZ", ("1D", "1D"))``
   * - ``get_psd``
     - ``psd``
     - Daily PSD written by ``psd_compute``
   * - ``get_psd_rms``
     - ``psd_rms``
     - PSD RMS written by ``psd_compute_rms``
   * - ``get_envelope``, ``get_rsam``, ``get_ssam``, ``get_dsar``, ``get_sara_ratio``
     - ``amplitude``
     - Band envelopes written by ``stats compute-amplitude``, and RSAM, SSAM,
       DSAR and SARA computed from them (:mod:`msnoise.s22_amplitude_compute`)
   * - ``get_amplitude_stats``, ``get_noise_class_counts``
     - ``amplitude``
     - Amplitude distributions and noise classes per window, class fractions
   * - ``get_hvsr``
     - ``cc`` (+ filter, ± stack) or ``psd``
     - H/V (diffuse field) from the autocorrelations or the PSDs: estimators,
       hours of the day, transient rejection (:mod:`msnoise.core.hvsr`)
   * - ``get_window_power``
     - ``cc`` (+ filter, ``keep_all``) or ``psd``
     - Power of every window per component (AC zero lag, PSD band power), for
       quality control: :func:`~msnoise.core.qc.flag_windows`,
       :func:`~msnoise.core.qc.daily_summary` (:mod:`msnoise.core.qc`)

Reading raw CC outputs (pre-stack)
------------------------------------

``get_ccf_raw`` reads the files written directly by ``s03_compute_no_rotation``
*before* any stacking.  Two storage layouts exist depending on the config:

* ``kind="all"`` — per-window CCFs under ``_output/all/`` with dims
  ``(times, taxis)`` where ``times`` is the window end time (its start
  plus ``corr_duration``; see :ref:`step_cc`).
* ``kind="daily"`` — daily-stacked CCFs under ``_output/daily/`` with dim
  ``(taxis,)`` per file.

The method only requires ``cc`` in the lineage, so you can call it on a
filter-level result without needing ``stack`` or anything further::

    r = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1)

    # Single day — per-window DataArray with dims (times, taxis)
    da = r.get_ccf_raw("BE.UCC.--:BE.MEM.--", "ZZ",
                        date="2023-01-01", kind="all")

    # All days for one pair, daily stacks — dict keyed by date string
    d = r.get_ccf_raw("BE.UCC.--:BE.MEM.--", "ZZ", kind="daily")

    # Concatenate all days into a single DataArray (times, taxis)
    import xarray as xr
    da_all = xr.concat(d.values(), dim="times").sortby("times")

Per-pair dv/v
-------------

The ``*_dvv`` steps also write the dv/v of every pair. One pair:
``r.get_dvv_pair("LDH:LME", "ZZ", ("30D", "1D"))``; the pairs of a station:
``r.get_dvv_pairs("CC", "ZZ", ("30D", "1D"), stations="LRR")``; plots by
virtual source: :mod:`msnoise.plots.virtual_source`. Worked example (close and
distant pairs, seasonal removal per pair, station effects):
:doc:`/notebooks/nb_dvv_pairs`.

Navigating branches
--------------------

When a lineage has more than one downstream branch (e.g. ``mwcs_1`` *and*
``stretching_1`` both follow ``refstack_1``), use :meth:`~MSNoiseResult.branches` to
enumerate them::

    r = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1,
                               stack=1, refstack=1)
    for branch in r.branches():
        print(branch)   # MSNoiseResult(category='mwcs', ...)

Without a database (project archives), ``branches()`` uses the DAG
topology from :func:`~msnoise.core.workflow.get_workflow_chains` and confirms
each branch by checking for an ``_output`` subdirectory on disk.

Iterating over all completed results
--------------------------------------

:meth:`~MSNoiseResult.list` returns every ``MSNoiseResult`` for which at least one Done job
exists in the given category::

    for r in MSNoiseResult.list(db, "mwcs_dtt"):
        ds = r.get_mwcs_dtt("BE.UCC.--:BE.MEM.--", "ZZ", ("1D", "1D"))

Large datasets
--------------

Results are stored one file per day (CCF windows, PSD windows) or one file
per pair and moving stack. The readers return :mod:`xarray` objects in memory;
what fits depends on how much you read at once. Orders of magnitude for one
station, 2 years (measured on 600-s PSD windows, 664 periods, and 2-hour AC
stacks; scale linearly with years and stations):

.. list-table::
   :header-rows: 1
   :widths: 46 18 36

   * - read
     - memory
     - comment
   * - ``get_hvsr(..., freq="1D")`` (windows reduced day by day)
     - ~40 MB
     - grows with the number of days only
   * - ``get_hvsr(..., freq=None)`` (every window)
     - ~0.6 GB
     - 105 000 windows; float32
   * - ``get_hvsr(method="ac")`` on 2-hour stacks
     - ~0.4 GB
     - FFT in blocks of 256 stacks
   * - ``get_psd`` → ``pd.concat`` of all days, 3 channels
     - ~2.4 GB
     - avoid over years: reduce per day instead

Rules of thumb:

- **Reduce early, per day.** Aggregate windows to what you will plot or
  test (daily curves, band means, percentiles) inside a loop over days, or
  let the reader do it (``freq=``, ``window=`` arguments). The reduced
  result is small: converting it to pandas (``.to_pandas()``,
  ``.to_series()``) is fine and convenient for time-series work.
- **Keep every window only for short periods** (a few weeks), e.g. to look
  at a transient: ``get_hvsr(freq=None)`` then ``.sel(times=slice(a, b))``.
- **xarray, not pandas, for 3-D or large 2-D data** (windows × frequency
  over months): pandas copies on most operations, xarray keeps float32 and
  labelled dimensions. Use ``.sel``, ``.resample(times="1D")``,
  ``.quantile(..., dim="times")`` before converting.
- **dask is optional.** The per-day files can be opened lazily with
  ``xr.open_mfdataset(files, combine="nested", concat_dim="times",
  chunks={"times": 1440})`` (install dask) and reduced with ``.compute()``;
  MSNoise's own readers do the same reduction day by day without it.
- ``n_jobs`` on the windowed ``get_hvsr`` routes reads days in parallel
  processes (each returns its reduced day).

Exporting dv/v with provenance
--------------------------------

:meth:`~MSNoiseResult.export_dvv` writes dv/v NetCDF files that embed full provenance
(lineage string, all config parameters, station metadata)::

    r = MSNoiseResult.list(db, "mwcs_dtt_dvv")[0]
    written = r.export_dvv("exports/")
    for f in written:
        print(f)  # dvv_CC_ZZ__pre1-cc1-f1-stk1-ref1-mwcs1-dtt1-dvv1__m1D-1D.nc

    # Reload and inspect the embedded params
    import xarray as xr
    from msnoise.params import MSNoiseParams
    ds = xr.open_dataset(written[0])
    params = MSNoiseParams.from_yaml_string(ds.attrs["msnoise_params"])
    print(params.mwcs.mwcs_wlen)

'''
