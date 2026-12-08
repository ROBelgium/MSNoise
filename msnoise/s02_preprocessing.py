r""".. _step_preprocess:

Preprocessing
=============

Reads each station's waveforms for a day, merges them, fills small gaps,
filters, resamples to :confval:`preprocess.cc_sampling_rate` and optionally
removes the instrument response. The cross-correlation step reads the result.

Local or SDS archives are read through the data availability table (filled
by ``msnoise scan_archive``); FDSN/EIDA sources are fetched with
``get_waveforms_bulk`` and the raw files optionally kept
(:confval:`global.fdsn_keep_raw`).

Run
---

.. code-block:: sh

    msnoise cc preprocess                # msnoise -t 4 cc preprocess: 4 workers

Parameters
----------

.. msnoise-params:: preprocess

Also used: :confval:`global.response_path`, :confval:`global.fdsn_keep_raw`.

Outputs
-------

One MiniSEED file per station and day::

    <output_folder>/preprocess_N/_output/<YYYY-MM-DD>/<NET.STA.LOC>.mseed

Check
-----

- Benchmark: :doc:`/notebooks/nb_unit_01_preprocessing` (gaps, resampling
  and response on a known signal).

.. figure:: /.static/benchmarks/unit_01_gap_spectrum.png
   :width: 100%
   :alt: Top: a trace with a 4-second gap filled by a straight line. Bottom:
         amplitude spectra of two stations with the input sines at their true
         amplitude and no energy above 8 Hz.

   What the benchmark shows (Benchmark 01): a 4-s gap, shorter than
   :confval:`preprocess.preprocess_max_gap`, is interpolated (top). The three
   sines keep their amplitude (crosses) and nothing is left above
   :confval:`preprocess.preprocess_lowpass` (bottom). Station B, 13 ms late in
   the raw data, is aligned with A to 0.15 ms or better.

How it works
------------

The operations, in order (the flow charts are at the end of the page):

**Merge and align.** The files of a station and day are read, overlapping
traces merged and the result split at gaps. A chunk that does not start on the
sample grid (start time not a whole multiple of :math:`\Delta t`) is shifted
by the fraction of a sample :math:`\tau` (:math:`|\tau| \le \Delta t/2`) in
the frequency domain:

.. math::

    x(t + \tau) = \mathcal{F}^{-1}\{X(f)\, e^{2\pi i f \tau}\},

after removing the linear trend (put back, shifted) and extending the ends by
odd reflection, so the chunks join without notch or step
(:func:`~msnoise.core.signal.check_and_phase_shift`). Gaps up to
:confval:`preprocess.preprocess_max_gap` seconds are filled by interpolation;
longer gaps stay (the CC step drops the windows that contain them).

**Filter and resample.** Traces shorter than four tapers or sampled below
:confval:`preprocess.cc_sampling_rate` are dropped; the others are
linearly detrended and tapered (:confval:`preprocess.preprocess_taper_length`).
Each day is processed on its own: the first and last CC windows of the day,
and those next to a gap, contain the taper (20 s of a 30-min window by
default). On a synthetic day this changed those windows by 6–8 % in rms and
left the others unchanged; their CCFs carry slightly less signal.
Then, zero-phase (forward and backward):

- a Butterworth high-pass of order 4 at
  :confval:`preprocess.preprocess_highpass` (removes long-period drift);
- if the sampling rate differs from ``cc_sampling_rate``: a Butterworth
  low-pass of order 8 at :confval:`preprocess.preprocess_lowpass`
  (anti-alias: keep it below ``cc_sampling_rate``/2), then resampling
  (:confval:`preprocess.resampling_method`): ``Decimate`` keeps every
  :math:`n`-th sample (integer ratio), ``Resample`` uses libsamplerate's
  ``sinc_fastest`` (:footcite:t:`DeCastroLopo2013`), ``Lanczos`` interpolates
  (any ratio);
- the samples are put back on the new grid (same fractional shift).

**Instrument response.** With :confval:`preprocess.remove_response`, the
response (StationXML, :confval:`global.response_path`) is deconvolved in the
frequency domain, :math:`X(f)/I(f)`, within the cosine pre-filter
:confval:`preprocess.response_prefilt` (four corner frequencies) that keeps
the division away from the frequencies where :math:`I(f)` is small. The
output is ground velocity (m/s, ObsPy's default), whatever the sensor.

The days are written as ``float32`` MiniSEED.




.. msnoise-flow:: msnoise.s02_preprocessing.main
   :caption: The worker, drawn from the ``# flow:`` comments in the code
      (:mod:`msnoise.core.flowchart`).

.. msnoise-flow:: msnoise.core.preprocessing.apply_preprocessing_to_stream
   :title: traces of one station
   :caption: What is done to the traces of each station (local and FDSN).

The routine itself is :func:`msnoise.core.preprocessing.preprocess`; plugins
can call it with their own parameters. It returns one Stream with all the
traces of the day.

.. footbibliography::
"""

import time
import traceback
import numpy as np
from .core.db import connect, get_logger
from .core.workflow import resilient_worker, get_next_lineage_batch, is_next_job_for_step, massive_update_job
from .core.signal import preload_instrument_responses, save_preprocessed_streams
from .core.stations import resolve_data_source, get_station
from .core.fdsn import is_remote_source, fetch_and_preprocess, build_client, FDSNConnectionError
from .core.preprocessing import preprocess

CATEGORY = "preprocess"


@resilient_worker
def main(loglevel="INFO"):
    """
    Main preprocessing workflow function.

    Dispatches to the local-archive or FDSN/EIDA fetch path depending on
    the station's DataSource URI scheme, then preprocesses and writes
    per-station output files.
    """
    logger = get_logger(f"msnoise.{CATEGORY}", loglevel, with_pid=True)
    logger.info('*** Starting: Preprocessing Step ***')

    db = connect()

    # Cache FDSN clients keyed by DataSource.ref — built lazily, reused across days.
    # Avoids re-opening HTTP connections for every day's batch.
    _client_cache = {}

    # flow: ? next day with jobs To do
    while is_next_job_for_step(db, step_category=CATEGORY):
        # flow: Claim the day's jobs (one per station), mark them In progress
        batch = get_next_lineage_batch(db, step_category=CATEGORY,
                                       group_by="day_lineage", loglevel=loglevel)
        if batch is None:
            time.sleep(np.random.random())
            continue

        jobs       = batch["jobs"]
        step       = batch["step"]
        params     = batch["params"]
        days       = batch["days"]

        goal_day   = days[0]
        step_name  = step.step_name
        output_dir = params.global_.output_folder

        logger.info(f"Processing {len(jobs)} jobs for step '{step_name}' on {goal_day}")

        # Mark all in-progress atomically before processing
        massive_update_job(db, jobs, "I")

        try:
            raw = params.preprocess.preprocess_components
            components = raw.split(',') if isinstance(raw, str) else (list(raw) if raw else ['Z'])

            # flow: Load the instrument responses (remove_response)
            if params.preprocess.remove_response in ('Y', 'y', True):
                logger.debug('Pre-loading all instrument responses')
                responses = preload_instrument_responses(db, return_format="inventory")
            else:
                responses = None

            # ── Resolve DataSource per station — group by (ds_ref, remote) ──
            # A batch may contain stations from different DataSources (e.g.
            # some from a local SDS archive, others from an FDSN service).
            # Resolving only from the first job was wrong for mixed batches.
            from collections import defaultdict
            _jobs_by_ds = defaultdict(list)
            for _job in jobs:
                _net, _sta, _ = _job.pair.split(".")
                _sta_obj = get_station(db, _net, _sta)
                _ds = resolve_data_source(db, _sta_obj)
                _jobs_by_ds[(_ds.ref, is_remote_source(_ds.uri), _ds)].append(_job)

            from obspy import Stream as _Stream
            stream     = _Stream()
            done_jobs  = []
            failed_jobs = []

            # flow: ? each data source
            for (_ds_ref, _remote, _ds), _ds_jobs in _jobs_by_ds.items():
                # flow: ? remote source (FDSN / EIDA)?
                if _remote:
                    # flow: Fetch and preprocess with get_waveforms_bulk (one retry on connection loss)
                    # ── FDSN / EIDA path ─────────────────────────────────────
                    logger.info(
                        f"DataSource {_ds.name!r} is remote ({_ds.uri}) — "
                        f"fetching {len(_ds_jobs)} station(s) via FDSN/EIDA"
                    )
                    if _ds.ref not in _client_cache:
                        logger.debug(f"Building FDSN client for DataSource {_ds.name!r}")
                        _client_cache[_ds.ref] = build_client(_ds)
                    for _attempt in range(2):
                        try:
                            _st, _done, _failed = fetch_and_preprocess(
                                db, _ds_jobs, goal_day, params,
                                responses=responses, loglevel=loglevel,
                                client=_client_cache[_ds.ref],
                            )
                            break
                        except FDSNConnectionError as _e:
                            if _attempt == 0:
                                logger.warning(
                                    f"FDSN connection lost for {_ds.name!r} "
                                    f"({_e}), rebuilding client and retrying."
                                )
                                _client_cache[_ds.ref] = build_client(_ds)
                            else:
                                logger.error(
                                    f"FDSN connection failed again after rebuild "
                                    f"for {_ds.name!r} on {goal_day} — marking jobs Failed."
                                )
                                _st, _done, _failed = _Stream(), [], _ds_jobs
                    stream      += _st
                    done_jobs   += _done
                    failed_jobs += _failed
                else:
                    # ── Local / SDS path ─────────────────────────────────────
                    _stations = [j.pair for j in _ds_jobs]
                    logger.debug(f"Processing stations (local, DataSource {_ds.name!r}): {_stations}")
                    # flow: > msnoise.core.preprocessing.preprocess
                    _st = preprocess(_stations, components, goal_day, params,
                                     responses=responses, loglevel=loglevel)
                    _ids = {f"{tr.stats.network}.{tr.stats.station}.{tr.stats.location}"
                            for tr in _st}
                    done_jobs   += [j for j in _ds_jobs if j.pair in _ids]
                    failed_jobs += [j for j in _ds_jobs if j.pair not in _ids]
                    stream += _st

            # ── Write per-station output files ───────────────────────────────
            # flow: Write one MiniSEED per station
            if stream:
                saved_files = save_preprocessed_streams(
                    stream, output_dir, step_name, goal_day)
                logger.info(f"Saved {len(saved_files)} preprocessed file(s)")

            # flow: Mark jobs Done (Failed: station missing), create the cc jobs
            if done_jobs:
                massive_update_job(db, done_jobs, "D")
            if failed_jobs:
                logger.warning(
                    f"{len(failed_jobs)} job(s) for {step_name} on {goal_day} "
                    f"marked Failed (station not in stream)"
                )
                massive_update_job(db, failed_jobs, "F")

            if not batch["params"].global_.hpc:
                from .core.workflow import propagate_downstream
                propagate_downstream(db, batch)

        except Exception:
            logger.error(f"Error processing step {step_name} on {goal_day}:")
            logger.error(traceback.format_exc())
            massive_update_job(db, jobs, "F")

    logger.info('*** Finished: Preprocessing Step ***')


if __name__ == "__main__":
    main()
