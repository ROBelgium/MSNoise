r""".. _step_preprocess:

Preprocessing
=============

Reads each station's waveforms for a day, merges them, fills small gaps,
filters, resamples to :confval:`preprocess.cc_sampling_rate` and optionally
removes the instrument response. The cross-correlation step reads the result.

Local or SDS archives are read through the data availability table (filled
by ``msnoise scan-archive``); FDSN/EIDA sources are fetched with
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

**Rerun after a change of these parameters:** ``msnoise reset preprocess -a -d``, then ``msnoise utils run-workflow`` (:ref:`reprocess_data`).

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
  :math:`n`-th sample (integer ratio), ``Lanczos`` interpolates (any
  ratio);
- the samples are put back on the new grid (same fractional shift).

**Instrument response.** With :confval:`preprocess.remove_response`, the
response (StationXML, :confval:`global.response_path`) is deconvolved in the
frequency domain, :math:`X(f)/I(f)`, within the cosine pre-filter
:confval:`preprocess.response_prefilt` (four corner frequencies) that keeps
the division away from the frequencies where :math:`I(f)` is small. The
output is ground velocity (m/s, ObsPy's default), whatever the sensor. Where
:math:`|I(f)|` is more than 60 dB below its maximum it is raised to that
level (ObsPy's water level): far below the corner of a short-period sensor
the velocity is too small (4.5 Hz geophone: 0.5 of it at 0.1 Hz).

**Orientation.** With :confval:`preprocess.rotate_to_zne`, the components
are rotated to Z, N, E with the azimuth and dip of each channel in the
StationXML, for the epoch of the day (ObsPy ``Stream.rotate("->ZNE")``).
This corrects misoriented sensors (fix the azimuths in the StationXML) and
turns channels named 1, 2 (listed in :confval:`preprocess.preprocess_components`)
into N and E. Times where one of the three components is missing are
dropped; a day that cannot be rotated is skipped.

The days are written as ``float32`` MiniSEED (about 7 MB per station-day at
20 Hz). With :confval:`preprocess.preprocess_store` = N nothing is written:
this step only marks its jobs Done and the CC step preprocesses each day in
memory, with the same code (:func:`~msnoise.core.preprocessing.preprocess_day`),
from the local archive or the FDSN/EIDA DataSource. Use it for long or large
projects (or FDSN, day by day, with no local copy); the preprocessing is
redone by each CC step that reads this preprocess set.




.. msnoise-flow:: msnoise.s02_preprocessing.main
   :caption: The worker, drawn from the ``# flow:`` comments in the code
      (:ref:`flow_charts`).

.. msnoise-flow:: msnoise.core.preprocessing.apply_preprocessing_to_stream
   :title: traces of one station
   :caption: What is done to the traces of each station (local and FDSN).

The routine itself is :func:`msnoise.core.preprocessing.preprocess`; plugins
can call it with their own parameters. It returns one Stream with all the
traces of the day.

.. footbibliography::
"""

from .core import log as _log
import traceback
from .core.db import connect, get_logger
from .core.workflow import (resilient_worker, massive_update_job, claimed_batches)
from .core.signal import preload_instrument_responses, save_preprocessed_streams
from .core.preprocessing import preprocess_day

CATEGORY = "preprocess"


def _store(params):
    """False when :confval:`preprocess.preprocess_store` is N: the CC step
    preprocesses each day in memory and nothing is written here."""
    return params.preprocess.preprocess_store


@resilient_worker
def main(loglevel="INFO", chunk_size=0):
    """
    Main preprocessing workflow function.

    :param chunk_size: at most this many stations per batch (0: all the
        stations of a day). With FDSN/EIDA a batch is one bulk request:
        it bounds the request and the memory (large arrays).

    Dispatches to the local-archive or FDSN/EIDA fetch path depending on
    the station's DataSource URI scheme, then preprocesses and writes
    per-station output files.
    """
    logger = get_logger(f"msnoise.{CATEGORY}", loglevel, with_pid=True)
    _log.start(logger, 'preprocess')

    db = connect()

    # Cache FDSN clients keyed by DataSource.ref — built lazily, reused across days.
    # Avoids re-opening HTTP connections for every day's batch.
    _client_cache = {}
    # instrument responses: read once per worker (response_path is global),
    # on the first day that needs them, not again for every day
    _responses = None

    # flow: ? next day with jobs To do
    for batch in claimed_batches(db, CATEGORY, group_by="day_lineage",
                                 chunk_size=chunk_size, loglevel=loglevel):
        # flow: Claim the day's jobs (one per station), mark them In progress
        jobs       = batch["jobs"]
        step       = batch["step"]
        params     = batch["params"]
        days       = batch["days"]

        goal_day   = days[0]
        step_name  = step.step_name
        output_dir = params.global_.output_folder

        logger.debug(f"Processing {len(jobs)} jobs for step '{step_name}' on {goal_day}")

        # Mark all in-progress atomically before processing
        massive_update_job(db, jobs, "I")

        try:
            # flow: ? preprocess_store = N?
            if not _store(params):
                # flow: Nothing to do here: the CC step preprocesses the day in memory
                done_jobs, failed_jobs = jobs, []
            else:
                # flow: Load the instrument responses (remove_response)
                if params.preprocess.remove_response in ('Y', 'y', True) or \
                        params.preprocess.rotate_to_zne:
                    if _responses is None:
                        logger.debug('Pre-loading all instrument responses')
                        _responses = preload_instrument_responses(db, return_format="inventory")
                    responses = _responses
                else:
                    responses = None
                # flow: > msnoise.core.preprocessing.preprocess_day
                stream, done_jobs, failed_jobs = preprocess_day(
                    db, jobs, goal_day, params, responses=responses,
                    client_cache=_client_cache, loglevel=loglevel, logger=logger)
                # flow: Write one MiniSEED per station
                if stream:
                    saved_files = save_preprocessed_streams(
                        stream, output_dir, step_name, goal_day)
                    logger.debug(f"Saved {len(saved_files)} preprocessed file(s)")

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

        except Exception:  # noqa: BLE001 (logged)
            logger.error(f"Error processing step {step_name} on {goal_day}:")
            logger.error(traceback.format_exc())
            massive_update_job(db, jobs, "F")

    _log.end(logger, 'preprocess')


if __name__ == "__main__":
    main()
