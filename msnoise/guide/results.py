# Documentation module: the text below is the page "Reading outputs with MSNoiseResult" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.results

MSNoiseResult — user-facing class for loading computed results.

``MSNoiseResult`` is the **recommended entry point** for reading any output
produced by the MSNoise pipeline from a notebook or script.  You do not need
to know the on-disk path layout or the low-level ``core.io`` functions: just
build a result object for your lineage and call the appropriate ``get_*``
method.

Two construction paths exist depending on whether a database is available:

* **DB-connected** (active project): use :meth:`~MSNoiseResult.from_ids`,
  :meth:`~MSNoiseResult.from_names`, or :meth:`~MSNoiseResult.list`.
* **DB-free** (portable bundle): use :meth:`~MSNoiseResult.from_bundle` —
  no database, no ``msnoise db init``, works anywhere the msnoise package is
  installed.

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
    da = r.get_ccf("BE.UCC..HHZ:BE.MEM..HHZ", "ZZ", ("1D", "1D"))

    # ----- read raw (pre-stack) CC outputs only -----
    # Initialise only to filter level — get_ccf_raw is still available.
    r_cc = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1)
    da = r_cc.get_ccf_raw("BE.UCC..HHZ:BE.MEM..HHZ", "ZZ",
                           date="2023-01-01", kind="all")

    # ----- read all the way to dv/v -----
    r_dvv = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1,
                                   stack=1, refstack=1,
                                   mwcs=1, mwcs_dtt=1, mwcs_dtt_dvv=1)
    ds = r_dvv.get_dvv(pair_type="CC", components="ZZ", mov_stack=("1D", "1D"))

    # Only methods valid for this lineage are visible
    r_cc.get_ccf(...)      # AttributeError — 'stack' not in lineage
    r_cc.get_ccf_raw(...)  # works — 'cc' is in lineage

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
     - Reference stacks written by ``stack-refstack``
   * - ``get_mwcs``
     - ``mwcs``
     - MWCS results written by ``compute-mwcs``
   * - ``get_mwcs_dtt``
     - ``mwcs_dtt``
     - MWCS dt/t results written by ``compute-mwcs-dtt``
   * - ``get_stretching``
     - ``stretching``
     - Stretching results written by ``compute-stretching``
   * - ``get_wct``
     - ``wavelet``
     - Wavelet coherence results written by ``compute_wavelet``
   * - ``get_wct_dtt``
     - ``wavelet_dtt``
     - WCT dt/t results written by ``compute_wavelet_dtt``
   * - ``get_dvv``
     - any dvv step
     - Aggregated dv/v written by ``compute_<method>_dvv``
   * - ``get_psd``
     - ``psd``
     - Daily PSD written by ``psd_compute``
   * - ``get_psd_rms``
     - ``psd_rms``
     - PSD RMS written by ``psd_compute_rms``

Reading raw CC outputs (pre-stack)
------------------------------------

``get_ccf_raw`` reads the files written directly by ``s03_compute_no_rotation``
*before* any stacking.  Two storage layouts exist depending on the config:

* ``kind="all"`` — per-window CCFs under ``_output/all/`` with dims
  ``(times, taxis)`` where ``times`` is the window start time.
* ``kind="daily"`` — daily-stacked CCFs under ``_output/daily/`` with dim
  ``(taxis,)`` per file.

The method only requires ``cc`` in the lineage, so you can call it on a
filter-level result without needing ``stack`` or anything further::

    r = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1)

    # Single day — per-window DataArray with dims (times, taxis)
    da = r.get_ccf_raw("BE.UCC..HHZ:BE.MEM..HHZ", "ZZ",
                        date="2023-01-01", kind="all")

    # All days for one pair, daily stacks — dict keyed by date string
    d = r.get_ccf_raw("BE.UCC..HHZ:BE.MEM..HHZ", "ZZ", kind="daily")

    # Concatenate all days into a single DataArray (times, taxis)
    import xarray as xr
    da_all = xr.concat(d.values(), dim="times").sortby("times")

Navigating branches
--------------------

When a lineage has more than one downstream branch (e.g. ``mwcs_1`` *and*
``stretching_1`` both follow ``refstack_1``), use :meth:`~MSNoiseResult.branches` to
enumerate them::

    r = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1,
                               stack=1, refstack=1)
    for branch in r.branches():
        print(branch)   # MSNoiseResult(category='mwcs', ...)

``branches()`` works identically on bundle-loaded results — it uses the DAG
topology from :func:`~msnoise.core.workflow.get_workflow_chains` and confirms
each branch by checking for an ``_output`` subdirectory on disk.

Iterating over all completed results
--------------------------------------

:meth:`~MSNoiseResult.list` returns every ``MSNoiseResult`` for which at least one Done job
exists in the given category::

    for r in MSNoiseResult.list(db, "mwcs_dtt"):
        ds = r.get_mwcs_dtt("BE.UCC..HHZ:BE.MEM..HHZ", "ZZ", ("1D", "1D"))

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

Portable bundles — HPC to laptop, or journal supplementary data
----------------------------------------------------------------

:meth:`~MSNoiseResult.export_bundle` packages a selectable slice of the computed ``_output/``
tree into a self-describing directory (or ``.zip``), together with
``params.yaml`` (full lineage config) and ``MANIFEST.json`` (sha256 per file,
station list, original output path).  The bundle can be read on any machine
with MSNoise installed — **no database required**.

**Selecting what to include** with the ``from_step=`` argument:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - ``from_step=``
     - What is copied
   * - ``"stack"``
     - Moving-stacked CCFs + all downstream steps (large)
   * - ``"refstack"``
     - Reference stacks + all dv/v branches (moderate; **default for CC workflows**)
   * - ``"mwcs_dtt_dvv"``
     - Only the final MWCS dv/v aggregates (small; ideal for paper supplements)
   * - ``"psd"``
     - PSD daily files + RMS (moderate; **default for PSD-only workflows**)
   * - ``"cc"`` / ``"filter"``
     - Raw per-window CCFs + everything downstream (very large; opt-in)
   * - ``None``
     - Earliest step with ``_output`` in the lineage (auto-detected)

The full lineage directory nesting is preserved verbatim inside the bundle
root, so :meth:`~MSNoiseResult.from_bundle` can set ``output_folder = bundle_root`` and all
``msnoise.core.io.xr_get_*`` calls resolve paths identically — nothing
in ``core/io.py`` needed to change.

**Typical HPC → laptop workflow**::

    # ── On the HPC (has DB) ───────────────────────────────────────────────
    from msnoise.results import MSNoiseResult
    from msnoise.core.db import connect

    db = connect()
    r = MSNoiseResult.list(db, "mwcs_dtt_dvv")[0]

    # Export reference stacks + all dv/v branches as a zip:
    bundle = r.export_bundle(
        "belgium_2023/",
        from_step="refstack",
        compress=True,          # → belgium_2023.zip  (~50 MB typical network)
    )

    # Export only the final dv/v for a journal data-availability statement:
    r.export_bundle("paper_SI/", from_step="mwcs_dtt_dvv", compress=True)

    # ── rsync to local machine ────────────────────────────────────────────
    # rsync -avz hpc:/scratch/user/msnoise/belgium_2023.zip ./

    # ── On the laptop / at the reviewer's machine (no DB needed) ─────────
    from msnoise.results import MSNoiseResult

    r2 = MSNoiseResult.from_bundle("belgium_2023.zip")

    # Optional integrity check (recommended for published data):
    r2.verify()
    # OK — 347 files verified.

    # Full MSNoiseResult API works immediately:
    ds  = r2.get_dvv("CC", "ZZ", ("1D", "1D"))
    da  = r2.get_ccf("BE.UCC..HHZ:BE.MEM..HHZ", "ZZ", ("1D", "1D"))
    ref = r2.get_ref("BE.UCC..HHZ:BE.MEM..HHZ", "ZZ")

    # Navigate branches (folder scan — no DB):
    for branch in r2.branches():
        print(branch)
    # MSNoiseResult(category='mwcs_dtt_dvv', lineage='...', available_methods=[...])
    # MSNoiseResult(category='stretching_dvv', lineage='...', available_methods=[...])

    # Inspect the exact parameters that produced the result:
    print(r2.params.mwcs.mwcs_wlen)        # → 12.0
    print(r2.params.cc.cc_sampling_rate)   # → 20.0

    # params.yaml is also preserved in MANIFEST.json alongside the original
    # HPC output_folder path, msnoise version, and generation timestamp —
    # sufficient for a data-availability or reproducibility statement.
'''
