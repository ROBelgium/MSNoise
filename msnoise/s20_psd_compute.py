r""".. _step_psd:

PSD: noise spectra per station
==============================

Computes probabilistic power spectral densities (PPSD, :footcite:t:`McNamara2004`,
as implemented in ObsPy, :footcite:t:`Beyreuther2010`) for each station,
channel and day, and keeps every window's PSD. Independent of the
cross-correlation workflow; the reference noise models (NLNM / NHNM) are
those of :footcite:t:`Peterson1993`.

Run
---

.. code-block:: sh

    msnoise stats compute-psd               # msnoise -t 4 stats compute-psd: 4 workers

One job per station and day.

Parameters
----------

.. msnoise-params:: psd

**Rerun after a change of these parameters:** ``msnoise reset psd -a -d``, then ``msnoise utils run-workflow`` (:ref:`reprocess_data`).

Outputs
-------

One NetCDF per station-channel and day::

    <output_folder>/psd_N/_output/daily/<NET.STA.LOC.CHAN>/<YYYY-MM-DD>.nc

Variable ``PSD`` (dB) with dimensions ``times`` (start of each PPSD window)
and ``periods`` (bin centres, s).

and the PPSD figure of each channel-day (ObsPy)::

    <output_folder>/psd_N/_output/png/<SDS path of the channel-day>.png

In Python, with ``r`` an :ref:`MSNoiseResult <msnoise_result>`:

.. code-block:: python

    ds = r.get_psd(seed_id="BE.UCC..HHZ", day="2023-06-15")

Check
-----

- ``msnoise stats plot-psd BE.UCC..HHZ``: percentiles against the noise models
  and the spectrogram (:mod:`msnoise.plots.ppsd`).
- Benchmark on a known spectrum: :doc:`/notebooks/nb_unit_10_psd`.

.. figure:: /.static/benchmarks/unit_10_psd.png
   :width: 85%
   :alt: Acceleration PSD in dB against frequency: the PPSD lies on the
         theoretical white-noise line, with a small bump at 2 Hz.

   What the benchmark shows (Benchmark 10): mean PPSD of a day of white noise
   and a 2-Hz sine, against the theory for the noise. The noise level is
   within 0.3 dB of the theory. The sine is flattened by the 1/8-octave
   smoothing: see :ref:`step_psd_rms` for what that does to a band RMS.

How it works
------------

.. msnoise-flow:: msnoise.s20_psd_compute.main
   :caption: The worker, drawn from the ``# flow:`` comments in the code
      (:ref:`flow_charts`).

**PSD of one window** (Welch's method, as ObsPy's PPSD,
:footcite:t:`McNamara2004`). Each :confval:`psd.psd_ppsd_length` window
(overlap :confval:`psd.psd_ppsd_overlap`; a window with a gap is skipped) is
cut into segments of :math:`n` = ``prev_pow_2(length·fs/4)`` samples (75 %
overlap, :math:`T_{seg} = n/f_s`; 14 segments at 20 Hz, 18 at 100 Hz), each detrended and tapered; their periodograms are
averaged. The instrument response :math:`I(f)` is divided out and the result
converted to acceleration:

.. math::

    P_a(f) = \frac{(2\pi f)^2\, \langle |X(f)|^2 \rangle}{|I(f)|^2}
        \;\;\text{(velocity response)}, \qquad
    \mathrm{dB} = 10 \log_{10} \frac{P_a(f)}{1\ (\mathrm{m/s^2})^2/\mathrm{Hz}}.

with :math:`\langle |X(f)|^2 \rangle` the averaged one-sided periodogram of
the counts (a density, per Hz). The noise models of :footcite:t:`Peterson1993`
(NLNM, NHNM) are in the same unit. The spectrum is then smoothed over
:math:`w` = :confval:`psd.psd_ppsd_period_smoothing_width_octaves` around
periods spaced by :confval:`psd.psd_ppsd_period_step_octaves`. Above

.. math:: P_{max} = (2^{w/2} - 2^{-w/2})\,T_{seg}

the smoothing interval may hold no frequency bin: longer periods in
:confval:`psd.psd_ppsd_period_limits` are clipped to :math:`P_{max}` (logged,
and reported by ``msnoise config check``). With the defaults (3600 s, 1/8
octave) :math:`P_{max}` is about 70 s at 20 Hz and 57 s at 100 Hz
(:func:`~msnoise.core.signal.ppsd_max_period`).

Without an instrument response
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

:confval:`psd.psd_response` says what to do when a channel has no usable
response (none in ``response_path``, or one that cannot be evaluated, e.g. a
StationXML with gain stages only): ``remove`` skips the channel, ``counts``
never removes the response, ``auto`` (default) removes it where it can and
falls back to counts, with a warning. A PSD in counts is the same Welch
estimate of the raw samples (no response, no conversion to acceleration),
in dB relative to 1 count²/Hz; the unit is stored with the file
(``psd_unit``), the noise models are not drawn and ``psd_rms`` integrates
counts.

What a PSD in counts can be used for:

- one channel over time (noise cycles, gain jumps, dead or clipped
  channels): its response does not change;
- the components of one station against each other, when they share the
  same response (one three-component sensor and digitizer): H/V, in which
  the response cancels (:doc:`/notebooks/nb_hvsr_psd`);
- stations against each other relative to their own median spectrum (the
  response cancels in the ratio), not in absolute level.

.. footbibliography::
"""

from .core import log as _log
import os
import traceback

import numpy as np

import matplotlib
matplotlib.use("Agg")
from obspy.core import UTCDateTime
from obspy.signal import PPSD

from .core.db import connect, get_logger
from .core.stations import get_data_availability, get_station, resolve_data_source, read_waveforms_from_availability
from .core.fdsn import is_remote_source, fetch_raw_waveforms
from .core.workflow import (resilient_worker, massive_update_job, propagate_downstream, claimed_batches)
from .core.signal import ppsd_max_period, preload_instrument_responses
from .core.stations import to_sds
from .core.io import psd_ppsd_to_dataset, xr_save_psd
from .core.signal import welch_psd_linear


class _FastMlab:
    """``matplotlib.mlab`` for ObsPy's PPSD, with its ``psd`` call (a
    detrend and an FFT per segment: most of the time of this step) replaced
    by :func:`~msnoise.core.signal.welch_psd_linear` for the arguments PPSD
    uses; anything else goes to matplotlib."""

    def __init__(self, mlab):
        self._mlab = mlab

    def __getattr__(self, name):
        return getattr(self._mlab, name)

    def psd(self, x, NFFT=None, Fs=None, detrend=None, window=None,
            noverlap=None, pad_to=None, sides=None, scale_by_freq=None):
        if (detrend is self._mlab.detrend_linear and sides == "onesided"
                and scale_by_freq and pad_to in (None, NFFT) and NFFT
                and Fs and noverlap is not None and 0 <= noverlap < NFFT
                and np.isrealobj(x)):
            return welch_psd_linear(x, NFFT, Fs, window, noverlap)
        return self._mlab.psd(x, NFFT, Fs, detrend, window, noverlap,
                              pad_to, sides, scale_by_freq)


def _use_fast_psd():
    from obspy.signal import spectral_estimation as _se
    if not isinstance(_se.mlab, _FastMlab):
        _se.mlab = _FastMlab(_se.mlab)

CATEGORY = "psd"

#: dB bins of the PPSD histogram for PSDs in counts (dB re 1 count²/Hz)
COUNTS_DB_BINS = (-50.0, 250.0, 1.0)
UNITS = {"acceleration": "dB re 1 (m/s^2)^2/Hz", "counts": "dB re 1 count^2/Hz"}


def response_usable(responses, stats, cache=None):
    """True if the response of the channel of *stats* can be evaluated.

    Present in *responses* at the trace start and evaluable at 1 Hz (a
    StationXML with only gain stages is read, but evalresp fails on it).
    *cache*: dict of earlier answers by SEED id.
    """
    key = stats.get("network", ""), stats.get("station", ""), stats.get("location", ""), stats.get("channel", "")
    if cache is not None and key in cache:
        return cache[key]
    ok = False
    if responses is not None:
        sel = responses.select(network=key[0], station=key[1], location=key[2],
                               channel=key[3], time=stats.starttime)
        try:
            resp = sel[0][0][0].response
            resp.get_evalresp_response_for_frequencies([1.0], output="VEL")
            ok = True
        except Exception:  # noqa: BLE001 (no channel, or not evaluable)
            ok = False
    if cache is not None:
        cache[key] = ok
    return ok


def is_pressure(responses, stats):
    """True if the response of the channel of *stats* is that of a pressure sensor (Pa)."""
    sel = responses.select(network=stats.get("network", ""), station=stats.get("station", ""),
                           location=stats.get("location", ""),
                           channel=stats.get("channel", ""), time=stats.starttime)
    try:
        resp = sel[0][0][0].response
        units = (resp.instrument_sensitivity.input_units if resp.instrument_sensitivity
                 else resp.response_stages[0].input_units)
    except (IndexError, AttributeError):
        return False
    return str(units or "").strip().upper() in ("PA", "HPA", "KPA", "MBAR", "PASCAL", "PASCALS")


def make_ppsd(stats, mode, responses, **kw):
    """PPSD of one channel and the unit of its PSDs.

    :param mode: ``psd.psd_response``: ``remove``, ``counts`` or ``auto``.
    :returns: ``(ppsd, unit)`` with *unit* ``"acceleration"`` or ``"counts"``,
        or ``(None, None)`` when ``remove`` and no usable response.

    A pressure channel (hydrophone, infrasound) has no ground acceleration:
    counts with ``auto``, nothing with ``remove``.

    Counts: ObsPy's ``special_handling="ringlaser"`` with a sensitivity of 1,
    i.e. the Welch PSD of the raw samples, no response and no differentiation.
    """
    mode = str(mode or "auto").lower()
    if mode not in ("remove", "counts", "auto"):
        raise ValueError(f"psd_response must be remove, counts or auto, not {mode!r}")
    cache = kw.pop("cache", None)
    usable = (mode != "counts" and response_usable(responses, stats, cache)
              and not is_pressure(responses, stats))
    if usable:
        return PPSD(stats, metadata=responses, **kw), "acceleration"
    if mode == "remove":
        return None, None
    kw["db_bins"] = COUNTS_DB_BINS
    return PPSD(stats, metadata={"poles": [], "zeros": [], "gain": 1.0, "sensitivity": 1.0},
                special_handling="ringlaser",
                **kw), "counts"


def whole_windows(stream, day, length, overlap):
    """The PSD windows that start on *day*, without the ones that touch a gap.

    On a fixed grid from 00:00, the same for every channel (H/V compares
    windows). ObsPy's PPSD fills gaps with zeros, or restarts its grid after
    each gap.

    :param stream: traces of one channel, split at the gaps.
    :returns: list of :class:`~obspy.core.trace.Trace` views.
    """
    step = length * (1 - overlap)
    out = []
    for k in range(int(np.ceil(86400 / step - 1e-9))):
        t = day + k * step
        for tr in stream:
            win = tr.slice(t, t + length)
            if win.stats.npts >= int(length * win.stats.sampling_rate):
                out.append(win)
                break
    return out


@resilient_worker
def main(loglevel="INFO", chunk_size=0):
    """Worker of ``msnoise stats compute-psd``: probabilistic PSDs (ObsPy PPSD) per station, channel and day, written as NetCDF.

    :param chunk_size: split a day's stations into batches of this size (0: no split).

    Runs until no job of the category is To do. Wrapped by
    :func:`~msnoise.core.workflow.resilient_worker`: a batch that raises is
    marked Failed and the worker continues.
    """
    _use_fast_psd()
    logger = get_logger(f"msnoise.{CATEGORY}", loglevel, with_pid=True)
    _log.start(logger, 'psd')

    db = connect()
    responses = preload_instrument_responses(db, return_format="inventory")
    _no_resp = set()     # channels warned about (no instrument response)
    _resp_ok = {}        # usable response per channel

    if chunk_size > 0:
        logger.info(f"PSD chunk_size={chunk_size}: each worker claims up to {chunk_size} stations per day")

    # flow: ? next batch To do (one station, some days)
    for batch in claimed_batches(db, CATEGORY,
                                 group_by="day_lineage", chunk_size=chunk_size, loglevel=loglevel):
        # flow: Claim the batch, mark it In progress
        jobs          = batch["jobs"]
        step          = batch["step"]
        params        = batch["params"]

        step_name     = step.step_name
        output_folder = params.global_.output_folder

        psd_components = params.psd.psd_components
        ppsd_length    = params.psd.psd_ppsd_length
        ppsd_overlap   = params.psd.psd_ppsd_overlap
        period_smooth  = params.psd.psd_ppsd_period_smoothing_width_octaves
        period_step    = params.psd.psd_ppsd_period_step_octaves
        period_limits  = params.psd.psd_ppsd_period_limits
        db_bins        = params.psd.psd_ppsd_db_bins
        psd_mode       = str(params.psd.get("psd_response", "auto") or "auto").lower()

        # PSD is a root step (global → psd); there is no upstream lineage.
        lineage = []

        # ── Detect DataSource from the first job's station (all jobs in a
        # day_lineage batch share the same station/datasource) ────────────────
        first_net, first_sta, _ = jobs[0].pair.split(".")
        first_station = get_station(db, first_net, first_sta)
        ds = resolve_data_source(db, first_station)
        remote = is_remote_source(ds.uri)

        done_jobs   = []
        failed_jobs = []

        # flow: ? each day
        for job in jobs:
            # DataAvailability stores an empty location as "--", as in the pair
            net, sta, loc = job.pair.split(".")
            logger.debug(f"Processing {job.pair} {job.day}")

            # the windows that start this day, on a grid from 00:00; with an
            # overlap the last ones end the next day
            t_start = UTCDateTime(job.day)
            t_end   = t_start + 86400 + ppsd_overlap * ppsd_length

            # Acquire raw waveforms
            # flow: ? remote source (FDSN / EIDA)?
            if remote:
                # flow: Fetch the day (and the end of its last window)
                st = fetch_raw_waveforms(
                    db, [job], job.day, params,
                    t_start=t_start, t_end=t_end,
                    components=params.psd.psd_components,
                )
                if not st:
                    logger.warning(
                        f"No FDSN data for {job.pair} {job.day} — marking Failed"
                    )
                    failed_jobs.append(job)
                    continue
                # empty location kept as "" (SEED id NET.STA..CHA), as for
                # local archives: psd_rms reads the files with that id
            else:
                # flow: Read the day (and the end of its last window) from the archive
                da_records = get_data_availability(
                    db,
                    net=net, sta=sta, loc=loc,
                    starttime=t_start.datetime,
                    endtime=(t_end - 1).datetime,
                )
                if not da_records:
                    logger.warning(
                        f"No files in DataAvailability for {job.pair} {job.day} "
                        f"— marking Failed"
                    )
                    failed_jobs.append(job)
                    continue
                st = read_waveforms_from_availability(
                    db, da_records, t_start, t_end, logger=logger
                )
                if not st:
                    logger.warning(
                        f"Could not read any waveforms for {job.pair} {job.day} "
                        f"— marking Failed"
                    )
                    failed_jobs.append(job)
                    continue

            # Normalise and merge
            try:
                st.merge()
            except Exception:  # noqa: BLE001 (logged)
                logger.warning(f"Stream merge failed for {job.pair} {job.day}:")
                traceback.print_exc()
                failed_jobs.append(job)
                continue

            st = st.split()
            for tr in st:
                tr.stats.network = tr.stats.network.upper()
                tr.stats.station = tr.stats.station.upper()
                tr.stats.channel = tr.stats.channel.upper()

            # Per-component PPSD
            job_failed = False
            # every channel of the component: HHZ and HNZ are two PSDs
            firsts = {}
            for comp in psd_components:
                for tr in st.select(component=comp):
                    firsts.setdefault(tr.id, tr)
            # flow: ? each channel of psd_components
            for tr in firsts.values():
                # periods beyond what the segment length resolves at this
                # smoothing width would be NaN: clip the upper limit
                # flow: Clip psd_ppsd_period_limits to the longest usable period
                pmax = ppsd_max_period(ppsd_length, tr.stats.sampling_rate,
                                       period_smooth)
                limits = tuple(period_limits)
                if limits[1] > pmax:
                    logger.info(
                        f"{tr.id}: psd_ppsd_period_limits upper end "
                        f"{limits[1]:g} s > {pmax:.1f} s, the longest period "
                        f"psd_ppsd_length={ppsd_length:g} s resolves with "
                        f"{period_smooth:g}-octave smoothing; using {pmax:.1f} s.")
                    limits = (limits[0], pmax)

                # flow: PPSD of windows without gaps (ObsPy), by psd_response
                ppsd, unit = make_ppsd(
                    tr.stats, psd_mode, responses, cache=_resp_ok,
                    ppsd_length=ppsd_length,
                    overlap=ppsd_overlap,
                    period_smoothing_width_octaves=period_smooth,
                    period_step_octaves=period_step,
                    period_limits=limits,
                    db_bins=db_bins,
                )
                # warn once per channel (``config check`` warns before the run)
                # flow: ? no usable response?
                if ppsd is None or (unit == "counts" and psd_mode == "auto"):
                    if tr.id not in _no_resp:
                        _no_resp.add(tr.id)
                        logger.warning(
                            f"{tr.id}: " + ("pressure channel, not a ground motion, " if responses
                                            and is_pressure(responses, tr.stats)
                                            else "no usable instrument response, ")
                            + ("no PSD (psd_response = remove)" if ppsd is None
                               else "PSD in counts (psd_response = auto)"))
                    if ppsd is None:
                        continue
                try:
                    for win in whole_windows(st.select(id=tr.id), t_start,
                                             ppsd_length, ppsd_overlap):
                        ppsd.add(win)
                except Exception:  # noqa: BLE001 (logged)
                    logger.warning(f"PPSD.add failed for {tr.id}")
                    traceback.print_exc()
                    continue

                if not ppsd.times_processed:
                    logger.debug(f"No PPSD windows for {tr.id} {job.day}")
                    del ppsd
                    continue

                ds_nc = psd_ppsd_to_dataset(ppsd)
                ds_nc.attrs["psd_unit"] = unit
                ds_nc.attrs["sampling_rate"] = float(tr.stats.sampling_rate)
                ds_nc["PSD"].attrs["units"] = UNITS[unit]
                seed_id = (f"{tr.stats.network}.{tr.stats.station}"
                           f".{tr.stats.location}.{tr.stats.channel}")

                try:
                    # flow: Write the PSDs of the day (times × periods)
                    xr_save_psd(output_folder, lineage, step_name,
                                seed_id, job.day, ds_nc)
                    logger.debug(f"Saved PSD NC for {seed_id} {job.day}")
                except Exception:  # noqa: BLE001 (logged)
                    logger.error(f"Failed saving PSD NC for {seed_id} {job.day}")
                    traceback.print_exc()
                    job_failed = True

                try:
                    out = to_sds(tr.stats, gd.year, int(gd.strftime("%j")))
                    pngout = os.path.join(output_folder, step_name, "_output", "png", out)
                    os.makedirs(os.path.dirname(pngout), exist_ok=True)
                    ppsd.plot(pngout + ".png", show_noise_models=unit != "counts")
                except Exception:  # noqa: BLE001 (logged)
                    logger.debug("Error saving PNG image")

                del ppsd

            del st  # release stream for this station/day before moving to next job
            if job_failed:
                failed_jobs.append(job)
            else:
                done_jobs.append(job)

        # flow: Mark days Done (Failed if no PSD), create the psd_rms jobs
        if done_jobs:
            massive_update_job(db, done_jobs, "D")
            logger.debug(f"Marked {len(done_jobs)} PSD job(s) Done")
        if failed_jobs:
            massive_update_job(db, failed_jobs, "F")
            logger.debug(f"Marked {len(failed_jobs)} PSD job(s) Failed")
        if done_jobs and not params.global_.hpc:
            propagate_downstream(db, batch)

    _log.end(logger, 'psd')
