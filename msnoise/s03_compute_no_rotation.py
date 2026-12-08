r""".. _step_cc:

Cross-correlation: daily CCFs
=============================

Correlates the preprocessed traces of every station pair (and, for single
stations, components with each other or a trace with itself) in sliding
windows, for each :term:`filter`, and stacks the windows into one
:term:`CCF` per day.
Inter-station: :footcite:t:`ShapiroCampillo2004`, :footcite:t:`Bensen2007`;
phase cross-correlation (PCC2), which is less sensitive to transients.

Run
---

.. code-block:: sh

    msnoise cc compute_cc               # msnoise -t 4 cc compute_cc: 4 workers

One job per day (all pairs of that day). Done jobs create the ``stack``
jobs.

Parameters
----------

.. msnoise-params:: cc

Also used: the ``filter`` bands (:confval:`filter.freqmin`,
:confval:`filter.freqmax`, :confval:`filter.CC`, :confval:`filter.SC`,
:confval:`filter.AC`).

Outputs
-------

Daily CCF per pair, component and filter (``keep_days = Y``)::

    <output_folder>/preprocess_N/cc_N/filter_M/_output/daily/<comp>/<sta1>_<sta2>/<YYYY-MM-DD>.nc

and each window's CCF with ``keep_all = Y`` (``_output/all/``). The stack step
reads these.

In Python, with ``r`` an :ref:`MSNoiseResult <msnoise_result>`:

.. code-block:: python

    ds = r.get_ccf_raw(pair="BE.UCC.00:BE.MEM.00", components="ZZ",
                       date="2023-06-15", kind="daily")

Check
-----

- ``msnoise cc plot ccftime STA1 STA2``, ``msnoise cc plot interferogram
  STA1 STA2`` (after the stack step): the CCFs against time
  (:mod:`msnoise.plots.ccftime`, :mod:`msnoise.plots.interferogram`).
- Benchmark on a known Green's function: :doc:`/notebooks/nb_unit_02_cross_correlation`.
- Tutorials on real records: normalisation and whitening
  (:doc:`/notebooks/nb_tutorial_preprocessing`), CC against PCC
  (:doc:`/notebooks/nb_tutorial_cc_pcc`).

.. figure:: /.static/benchmarks/unit_02_ccf_vs_truth.png
   :width: 100%
   :alt: Four panels, one per cc set-up, each with the CCF of S1:S2 in red over
         the true Green's function in grey; the panel without normalisation does
         not match the truth.

   What the benchmark shows (Benchmark 02): the CCF of a station pair 20 km apart
   (red) against the Green's function the records were built from (grey), for
   four set-ups. Correlation with the truth: 0.825 with the defaults, 0.017
   without temporal normalisation, 0.892 with one-bit normalisation, 0.832
   with PCC.

How it works
------------

.. msnoise-flow:: msnoise.s03_compute_no_rotation.main
   :caption: The worker, drawn from the ``# flow:`` comments in the code
      (:mod:`msnoise.core.flowchart`).

Why the correlation of noise gives the waves between two stations, and what
that assumes: :ref:`physics`.

Each time window holds all the traces of the day, one row per trace. For
each filter, we compute the correlations of all the requested pairs. Two
algorithms are available, set separately for station pairs
(:confval:`cc.cc_type`), autocorrelations
(:confval:`cc.cc_type_single_station_AC`) and cross-components of one
station (:confval:`cc.cc_type_single_station_SC`): the classic
cross-correlation (CC) and the phase cross-correlation (PCC).

Cross-correlation (CC)
~~~~~~~~~~~~~~~~~~~~~~

The classic ambient-noise cross-correlation (:footcite:t:`ShapiroCampillo2004`;
:footcite:t:`Bensen2007`), computed in the frequency domain
(:func:`~msnoise.core.compute.myCorr2`).

First, for station pairs and cross-components, each window is normalised
in time to keep earthquakes and glitches from dominating
(:footcite:t:`Bensen2007`): once on the broadband trace before the
whitening, or, with :confval:`cc.clip_after_whiten`, per filter on the
trace whitened in that band, that is after the band-pass.
:confval:`cc.winsorizing` sets how:

:math:`k > 0`
    clipping at :math:`\pm k\,\sigma_x`, :math:`\sigma_x` the standard
    deviation of the window;
:math:`-1`
    one-bit, :math:`\tilde{x} = \operatorname{sign}(x)`;
:math:`-2`
    running absolute mean normalisation (RAMN),

    .. math::

        \tilde{x}_n = \frac{x_n}{w_n}, \qquad
        w_n = \frac{1}{2N+1} \sum_{j=n-N}^{n+N} |d_j|,

    with :math:`N` samples in :confval:`cc.ramn_window` and :math:`d` the
    trace, or its copy band-passed in the earthquake band
    :confval:`cc.ramn_eqfilt` (Bensen et al. 2007, eq. 2);
0
    none.

One-bit and RAMN act on the broadband trace, before the band-pass: if the
microseism dominates the record, they shape the window after it, and a
higher band loses signal-to-noise ratio. This is the order of
:footcite:t:`Bensen2007` and NoisePy (a broad band-pass, the normalisation,
then the whitening) and of MSNoise 1.x, with one normalisation for all the
filters. On synthetics (a coherent 1–5 Hz signal, whitened in that band, 24
windows of 30 min), with a microseism 3, 10 and 30 times stronger than the
signal, one-bit gave a stacked SNR 2, 7 and 24 times lower than one-bit
after a 1–5 Hz band-pass; RAMN 1.1–1.2 times lower. Clipping at 3σ (the
default) lost nothing, and one-bit with :confval:`cc.clip_after_whiten` did
as well as one-bit after the band-pass. For bands far
above the microseism, use one of these, or raise
:confval:`preprocess.preprocess_highpass` (``msnoise config check`` flags
the case).

Strong normalisations also *ring*. For Gaussian noise, the correlation of
two one-bit records is :math:`\frac{2}{\pi}\arcsin\rho(\tau)`, with
:math:`\rho` the correlation of the records that were normalised
(:footcite:t:`VanVleckMiddleton1966`; :footcite:t:`HanasogeBranicki2013`).
Where :math:`|\rho|` is small (most station pairs) this is
:math:`\frac{2}{\pi}\rho`: one-bit changes nothing but the cost in data.
Where :math:`|\rho|` is large, the odd powers of the series
(:math:`\rho^3/6`, …) copy the strongest band :math:`f_0` to
:math:`3f_0, 5f_0, \dots` *with its lags*: a coherent microseism (same
station, close stations) puts its own arrivals into a band above it. The
whitening, the filters and the stacks that follow are linear and cannot
remove them. On Ridgecrest records (CI.JRC2, 0.5–2 Hz), the one-bit
autocorrelation of the broadband trace was, at lags 5–10 s, mostly the
harmonics of the microseism (4–5 times the true autocorrelation); with the
normalisation after the band-pass, nothing. Clipping at 3σ creates no
measurable harmonics (:math:`10^{-4}` of the power; 3 % at
:math:`1\sigma`). Rule: frequency-local operations (whitening, band-pass)
first, amplitude operations (one-bit, RAMN, clipping, PCC) after, never on
a record that one band dominates. Then the window is tapered
(cosine, :confval:`cc.cc_taper_fraction` of its length at each end) and
band-passed once per filter (Butterworth, order 4). With
:confval:`cc.clip_after_whiten`, the normalisation acts on the whitened
trace instead, and the result is limited to the band again (one-bit spreads
about a quarter of the power into odd harmonics outside the band).

Order of the steps, per filter, for each kind of pair:

.. list-table::
   :header-rows: 1

   * - pairs
     - ``clip_after_whiten = N`` (default)
     - ``clip_after_whiten = Y``
   * - CC and SC, ``cc_type`` CC
     - normalise (broadband), whiten, correlate
     - whiten, normalise, band-limit, correlate
   * - CC and SC, ``cc_type`` PCC
     - normalise (broadband), band-pass, whiten if asked, PCC
     - band-pass, whiten if asked, normalise, PCC
   * - AC (never whitened)
     - normalise (broadband), band-pass, CC or PCC
     - band-pass, normalise, CC or PCC

Without whitening, "whiten" is the band-pass. Band-pass, then one-bit,
then whiten, in that order, is not available: whiten then one-bit did as
well in
the test above (stacked SNR 140 against 115 with a microseism 30 times
stronger than the signal).

The correlation in the frequency domain is circular: lags near
``±maxlag`` also correlate the start of each window with its end. With
30-min windows and a 120-s ``maxlag``, zero padding changed the
signal-to-noise ratio of a stacked arrival at 100 s by less than 1.5 %, so
the FFTs are not padded (as in MSNoise 1.x).

Without whitening (:confval:`cc.whitening` = ``N``), the cross-spectrum is
:math:`C_{ij}[k] = X_i^*[k]\, X_j[k]` with :math:`X_i` the spectrum of the
band-passed trace. With whitening, the spectrum of the unfiltered trace is
divided by its amplitude, so only the phase (which carries the travel times)
is kept (:func:`~msnoise.core.compute.whiten2`):

.. math::

    \tilde{X}_i[k] = T[k]\; \frac{X_i[k]}{|X_i[k]|},

with :math:`T[k]` = 1 in the filter band, a :math:`\cos^2` taper over 10 %
of the band width on each side (at least 3 bins), 0 outside. The taper is
narrow for narrow bands at low frequency: its side lobes then last a few
periods (0.1–0.2 Hz: 5 % of the peak 5–10 periods after it, so the direct
waves leak into a coda window starting 20–50 s later; use ``HANN`` or a
band of more than an octave). :confval:`cc.whitening_type` sets the shape:

``B`` (default)
    as above, :math:`|\tilde{X}| = T`;
``HANN``
    a Hann window across the band instead of :math:`T`: shorter side lobes;
``PSD``
    :math:`\tilde{X}[k] = T[k]\, X[k]/\bar{P}[k]`, with :math:`\bar{P}` the
    amplitude spectrum of the window smoothed over ±10 % of the band width;
    bins above the RMS of the 5th–95th percentile bins are then scaled down
    to it. This flattens the overall shape of the spectrum and removes narrow
    peaks, but keeps the finer variations.

Whitening each trace makes the correlation depend on the phase only
(:footcite:t:`Bensen2007`): a monochromatic source or the microseism peak no
longer dominates the band. ``B`` and ``HANN`` change the relative
amplitudes of Z, E and N, so they cannot be used with rotation
(:mod:`msnoise.s04_rotate`).

Finally, :math:`c_{ij}[\tau] = \mathcal{F}^{-1}\{C_{ij}[k]\} / N`, optionally
normalised (:confval:`cc.cc_normalisation`): ``POW`` divides by the product
of the RMS energies, ``MAX`` by the maximum, ``ABSMAX`` by the absolute
maximum.

Phase cross-correlation (PCC)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The phase cross-correlation (:footcite:t:`Schimmel1999`;
:footcite:t:`Schimmel2011`) correlates the instantaneous phase of the
traces, not their amplitude: each sample of a transient weighs as much as a
sample of noise, so no clipping is needed. It is less sensitive to
transients than CC, not insensitive: during an earthquake, its phase still
enters the correlation. We use the FFT formulation PCC2 of
:footcite:t:`Ventosa2019` and :footcite:t:`Ventosa2023` (FastPCC),
implemented in :func:`~msnoise.core.compute.pcc_xcorr`; FastPCC does not
need to be installed. Our lag convention is that of CC (conjugate on the
first trace), the mirror of FastPCC's.

1. The band-passed trace is optionally whitened (:confval:`cc.whitening`),
   so that the phase reflects the whole band, not its most energetic part.
2. The phase signal is the analytic signal divided by its amplitude,

   .. math::

       \varphi_i[n] = \frac{x_i^{(a)}[n]}{|x_i^{(a)}[n]| + \varepsilon},
       \qquad \varepsilon = 10^{-6} \max_n |x_i^{(a)}[n]|.

3. The phase signals are zero-padded (linear correlation), and

   .. math::

       \text{PCC}_{ij}[\tau] = \mathcal{F}^{-1}\{\Phi_i^*[k]\, \Phi_j[k]\} / N,

   which is close to 1 at the maximum for identical signals.

``MAX`` and ``ABSMAX`` normalisation work as for CC; ``POW`` is ignored (the
amplitudes are gone).

Cross-components of one station (SC)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With cross-component pairs in
:confval:`cc.components_to_compute_single_station` (``ZN``, ``ZE``,
``NE`` …), we correlate two components of the same sensor
(:footcite:t:`DePlaen2016`). This is useful when a single station is
available. The algorithm is set by
:confval:`cc.cc_type_single_station_SC`.

Autocorrelations (AC)
~~~~~~~~~~~~~~~~~~~~~

With same-component pairs (``ZZ`` …) in
:confval:`cc.components_to_compute_single_station`, we compute the
autocorrelation of each trace, the inverse Fourier transform of its power
spectrum. Its coda is the zero-offset reflection response under the
station (:footcite:t:`Romero2018`); see :footcite:t:`DePlaen2016` and,
with PCC, :footcite:t:`DePlaen2019` for volcano monitoring.

We use PCC by default (:confval:`cc.cc_type_single_station_AC`): on the
1-day stacks of our real test dataset (:ref:`test data <test_data>`), its
coda was far more stable from day to day than the classic one (correlation
with the reference 0.89 against 0.2–0.3). Both have a peak of 1 at zero lag.

Autocorrelations are not whitened: whitening sets the amplitude spectrum,
and the autocorrelation is the transform of that spectrum, so its coda would
be the same every day by construction. They use the band-passed data; the
temporal normalisation still applies. Two artefacts make a stable coda
that does not come from the medium:

- filter ringing: an order-8 Butterworth gives a stable noise coda, order 4
  (used here) does not;
- the source spectrum: noise with a narrow peak gives a stable coda too,
  and a shift of that peak looks like a dv/v.

:doc:`/notebooks/nb_unit_11_autocorrelation` shows both.

.. figure:: /.static/benchmarks/unit_11_ac_ringing.png
   :width: 100%
   :alt: Autocorrelations of two independent days of noise. With an order-8
         filter the two days share wiggles up to 8 s of lag; with order 4 they
         do not.

   Autocorrelations of two independent days of white noise, band-passed
   0.5 to 2 Hz. Order 8 (left): the days share a coda, X = 0.47. Order 4
   (right): X = 0.06 (Benchmark 11).

To keep the relative amplitudes of the Z, E, N autocorrelations (e.g. for
diffuse-field H/V ratios), use ``cc_type_single_station_AC = CC``,
``cc_normalisation = NO`` and ``winsorizing = 0``.

Stacking the windows of a day
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With :confval:`cc.keep_all` = ``Y`` each window's correlation is written.
With :confval:`cc.keep_days` = ``Y`` the windows of a day are also stacked,
with :confval:`stack.stack_method`: ``linear``, ``pws``
(:footcite:t:`Schimmel1997`) or ``tfpws`` (:footcite:t:`Schimmel2007`).
PWS and tf-PWS have not been validated for daily stacks: use them with care.

.. footbibliography::
"""

from .core import log as _log
import itertools
import logging
import os
import time

import numpy as np

from .core.db import connect, get_logger
from .core.config import get_config_set_details
from .core.workflow import (resilient_worker, get_filter_steps_for_cc_step, get_next_lineage_batch, get_t_axis, is_next_job_for_step, massive_update_job, propagate_downstream)
from .core.signal import stack, winsorizing, get_preprocessed_stream
from .core.io import save_daily_ccf, xr_save_ccf_all
from .core.compute import myCorr2
from .core.compute import whiten2, band_window
from .core.compute import pcc_xcorr



import scipy.signal
import scipy.fft as sf
from scipy.fft import next_fast_len
from obspy.signal.filter import bandpass
from .core.signal import day_windows
from scipy.signal import iirfilter as _iirfilter, zpk2sos as _zpk2sos, sosfilt as _sosfilt


@resilient_worker
def main(loglevel="INFO", chunk_size=0):
    """Worker of ``msnoise cc compute_cc``: claims CC batches (one day, all pairs), correlates every window for every filter of the CC step, writes daily (and, with ``keep_all``, per-window) CCFs, then creates the stack and reference jobs of that day.

    :param chunk_size: split a day's pairs into batches of this size (0: no split).

    Runs until no job of the category is To do. Wrapped by
    :func:`~msnoise.core.workflow.resilient_worker`: a batch that raises is
    marked Failed and the worker continues.
    """
    global logger
    logger = get_logger('msnoise.cc', loglevel, with_pid=True)
    _log.start(logger, 'cc')

    # Connection to the DB
    db = connect()

    logger.debug("Checking if there are jobs to do")
    if chunk_size > 0:
        logger.info(f"CC chunk_size={chunk_size}: each worker claims up to {chunk_size} pairs per day")

    # flow: ? next day with jobs To do
    while is_next_job_for_step(db, step_category="cc"):
        # flow: Claim the day's jobs (all pairs), mark them In progress
        batch = get_next_lineage_batch(db, step_category="cc", group_by="day_lineage",
                                       chunk_size=chunk_size, loglevel=loglevel)
        if batch is None:
            time.sleep(np.random.random())
            continue

        jobs = batch["jobs"]
        pair = batch["pair"]
        params = batch["params"]
        lineage_names_upstream = batch["lineage_names_upstream"]
        lineage_names = batch["lineage_names"]  # full: e.g. [preprocess_1, cc_1]
        step = batch["step"]

        stations = []
        pairs = []
        refs = []

        for job in jobs:
            refs.append(job.ref)
            pairs.append(job.pair)
            netsta1, netsta2 = job.pair.split(':')
            stations.append(netsta1)
            stations.append(netsta2)
            goal_day = job.day

        stations = np.unique(stations)
        t_axis = get_t_axis(params)

        # Filters:
        filter_steps = get_filter_steps_for_cc_step(db, step.step_id)
        filters = []
        for filter in filter_steps:
            filters.append([filter.step_name, get_config_set_details(db, filter.category, filter.set_number, format='AttribDict')])
        # Lookup dict for tfpws: filter_name -> (freqmin, freqmax)
        filter_freq = {name: (float(f.freqmin), float(f.freqmax)) for name, f in filters}
        # Pre-compute bandpass SOS coefficients once per filter — avoids
        # repeated iirfilter+zpk2sos design (constant per day) inside the
        # window loop.  sosfilt(sos, data, axis=1) then vectorises across
        # all stations in one C-level call instead of N Python calls.
        _fs = params.cc.cc_sampling_rate
        _filter_sos = {
            # order 4: the order-8 band-pass rang for ~10 s at the band
            # edges, a deterministic "coda" in autocorrelations (day-to-day
            # correlation 0.47 in 5-35 s on pure noise at 0.5-2 Hz; 0.06
            # with order 4: nb_unit_11_autocorrelation)
            fn: _zpk2sos(*_iirfilter(
                4,
                [2.0 * float(fcfg.freqmin) / _fs,
                 2.0 * float(fcfg.freqmax) / _fs],
                btype='band', ftype='butter', output='zpk'
            ))
            for fn, fcfg in filters
        }
        logger.debug("New CC Job: %s (%i pairs with %i stations)" %
                     (goal_day, len(pairs), len(stations)))
        jt = time.time()

        # Read per-station preprocessed files — one file per NET.STA.LOC
        # under _output/<goal_day>/<NET.STA.LOC>.mseed (v2 layout).
        _preprocess_step = lineage_names_upstream[-1] if lineage_names_upstream else ""
        _preprocess_out  = os.path.join(params.global_.output_folder,
                                        *lineage_names_upstream[:-1])
        # flow: Read the preprocessed traces of the day
        stream = get_preprocessed_stream(
            _preprocess_out, _preprocess_step, goal_day, stations
        )
        # TODO PREPROCESS IF THE "PREPROCESS_ON_THE_FLY" config?
        # comps = np.unique(comps)
        # with concurrent.futures.ProcessPoolExecutor(max_workers=1) as executor:
        #     stream = executor.submit(preprocess, stations, comps, goal_day, params, responses, loglevel).result()
        # logger.info("Received preprocessed traces")


        # stream = preprocess(db, stations, comps, goal_day, params, responses)
        # flow: ? no data?
        if not len(stream):
            logger.debug("Not enough data for this day !")
            logger.debug("Marking jobs 'Fail' and continuing with next !")
            # flow: Mark the jobs Failed
            massive_update_job(db, jobs, "F")
            continue
        # print '##### STREAMS ARE ALL PREPARED AT goal Hz #####'
        dt = 1. / params.cc.cc_sampling_rate
        logger.debug("Starting slides")
        start_processing = time.time()
        allcorr = {}
        # windows of exactly corr_duration * fs samples (a window ending at
        # t0 + corr_duration had one sample more than the data period, and
        # the last window of the day was lost for every station without the
        # next day's 00:00:00 sample; traces of unequal length are dropped)
        # flow: ? each corr_duration window (overlap), on a grid from 00:00
        for tmp in day_windows(stream, goal_day, params.cc.corr_duration,
                               params.cc.overlap, dt):
            logger.log(_log.TRACE, "Processing %s - %s", tmp[0].stats.starttime,
                                                 tmp[0].stats.endtime)
            tmp = tmp.copy().sort()

            channels_to_remove = []
            # flow: Drop traces with gaps, too short or constant
            for gap in tmp.get_gaps(min_gap=0):
                if gap[-2] > 0:
                    channels_to_remove.append(
                        ".".join([gap[0], gap[1], gap[2], gap[3]]))

            for chan in np.unique(channels_to_remove):
                logger.debug("%s contains gap(s), removing it" % chan)
                net, sta, loc, chan = chan.split(".")
                for tr in tmp.select(network=net,
                                     station=sta,
                                     location=loc,
                                     channel=chan):
                    tmp.remove(tr)
            if len(tmp) == 0:
                logger.debug("No traces without gaps")
                continue

            base = np.amax([tr.stats.npts for tr in tmp])
            if base <= (params.cc.maxlag*params.cc.cc_sampling_rate*2+1):
                logger.debug("All traces shorter are too short to export"
                              " +-maxlag")
                continue

            for tr in tmp:
                if tr.stats.npts != base:
                    tmp.remove(tr)
                    logger.debug("%s trace is too short, removing it" % tr.id)

            if len(tmp) == 0:
                logger.debug("No traces left in slice")
                continue

            # no zero padding: the FFT correlation is circular (lags near
            # +-maxlag also correlate the start of the window with its end),
            # but padding by maxlag changed the SNR of a stacked arrival at
            # 100 s by < 1.5 % (30-min windows, maxlag 120 s): not worth the
            # change of the CCF amplitudes. As MSNoise 1.x.
            nfft = next_fast_len(tmp[0].stats.npts)
            tmp.detrend("demean")
            # a constant (dead) trace has no signal: whitening it would turn
            # it into a flat spectrum, and its energy is 0 (POW normalisation)
            for tr in [tr for tr in tmp if not np.any(tr.data)]:
                tmp.remove(tr)
                logger.debug("%s is constant in this window, removing it" % tr.id)
            if len(tmp) == 0:
                continue

            # Width of the cos² taper on each side of the whitening band:
            # 10 % of the band width (set per filter below). It used to be
            # max(50, nfft // 200) bins, i.e. sampling_rate / 200 Hz: 0.1 Hz
            # at 20 Hz but 0.5 Hz at 100 Hz, wider than a 0.1-1 Hz band.

            data = np.asarray([tr.data for tr in tmp])
            names = [tr.id.split(".") for tr in tmp]

            # flow: Winsorize (winsorizing, unless clip_after_whiten), taper, FFT
            if not params.cc.clip_after_whiten:
                # logger.debug("Winsorizing (clipping) data before whiten")
                data = winsorizing(data, params) #inplace

            # Time-domain cosine taper fraction (config: cc_taper_fraction, default 4%).
            # Applied symmetrically to both ends of each trace before CC.
            wlen = int(params.cc.cc_taper_fraction * data.shape[1])
            taper_sides = scipy.signal.windows.hann(2 * wlen + 1)
            taper = np.hstack(
                (taper_sides[:wlen], np.ones(data.shape[1] - 2 * wlen),
                 taper_sides[len(taper_sides) - wlen:]))
            data *= taper   # broadcast: (n_stations, N) * (N,)
            # index net.sta comps for energy later
            channel_index = {}
            # flow: Spectra for PSD whitening (whitening_type), shared between components (whitening_psd_share)
            if params.cc.whitening != "N" and params.cc.whitening_type == "PSD":
                psds = []
                for i, name in enumerate(names):
                    n1, s1, l1, c1 = name
                    netsta = "%s.%s.%s" % (n1, s1, l1)
                    if netsta not in channel_index:
                        channel_index[netsta] = {}
                    channel_index[netsta][c1[-1]] = i

                    # Welch on the SAME array that is about to be whitened
                    # (``data`` is already winsorized and cosine-tapered),
                    # not on the untouched ObsPy trace.  ``nfft=nfft`` with
                    # ``nperseg=npts`` zero-pads instead of letting welch
                    # silently clamp nperseg, which would return
                    # ``npts//2+1`` bins and no longer line up with
                    # ``fft[i][:nfft//2+1]`` inside whiten2().
                    freqs, pxx = scipy.signal.welch(data[i],
                                               fs=tmp[i].stats.sampling_rate,
                                               nperseg=data.shape[1],
                                               nfft=nfft,
                                               detrend='constant')
                    psds.append(np.sqrt(pxx))
                psds = np.asarray(psds)
            else:
                psds = np.zeros(1)

            # Share one mean PSD across the components listed in
            # cc.whitening_psd_share (default ZEN): dividing all of them by
            # the same spectrum preserves their relative amplitudes, which
            # is required for CCF-tensor rotation (msnoise cc rotate).
            share = [c for c in str(getattr(params.cc, "whitening_psd_share", "ZEN") or "ZEN").upper()
                     if c in "ZEN"]
            for chan in channel_index:
                comps = channel_index[chan].keys()
                idx = [channel_index[chan][c] for c in share if c in comps]
                if len(idx) >= 2:
                    mm = psds[idx].mean(axis=0)
                    for i in idx:
                        psds[i] = mm

            # define pairwise CCs
            # Pairwise CC index: for each (sta1, sta2) combination we build
            # a list of (i, j, component_pair) tuples so the inner FFT/IFFT
            # loop can be fully vectorised across all pairs in one batch
            # (see myCorr2 in core/compute.py — replaces the old per-pair loop).

            tmptime = tmp[0].stats.starttime.datetime
            thisdate = tmptime.strftime("%Y-%m-%d")
            # window label = its nominal END (start + corr_duration): the
            # stack step bins labels with closed="right", so a stack
            # labelled L holds the windows ending in (L - step, L]. (The
            # trimmed endtime was used: 00:30:00 or 00:29:59.95 depending
            # on whether slide kept the boundary sample.)
            thistime = (tmp[0].stats.starttime + params.cc.corr_duration
                        ).datetime.isoformat(sep=" ")

            # freq_vec depends only on nfft/dt — constant across filters.
            freq_vec = sf.fftfreq(nfft, d=dt)[:nfft // 2]
            # O(1) station index lookup — replaces O(n_stations) names.index()
            names_idx = {tuple(n): i for i, n in enumerate(names)}

            # flow: ? each filter
            for filter_name, filter in filters:
                # Standard operator for CC
                cc_index = []
                # flow: List the pairs: inter-station (CC), single-station cross-component (SC), autocorrelation (AC)
                if filter.CC:
                    if len(params.cc.components_to_compute):
                        for sta1, sta2 in itertools.combinations(names, 2):
                            n1, s1, l1, c1 = sta1
                            n2, s2, l2, c2 = sta2
                            if n1 == n2 and s1 == s2 and l1 == l2:
                                continue
                            pair = "%s.%s.%s:%s.%s.%s" % (n1, s1, l1, n2, s2, l2)
                            if pair not in pairs:
                                continue
                            comp = "%s%s" % (c1[-1], c2[-1])
                            if comp in params.cc.components_to_compute:
                                cc_index.append(
                                    ["%s.%s.%s_%s.%s.%s_%s" % (n1, s1, l1, n2, s2, l2, comp),
                                    names_idx[tuple(sta1)], names_idx[tuple(sta2)]])

                # Different iterator func for single station AC or SC:
                single_station_pair_index_sc = []
                single_station_pair_index_ac = []

                if len(params.cc.components_to_compute_single_station):
                    for sta1, sta2 in itertools.combinations_with_replacement(names, 2):
                        n1, s1, l1, c1 = sta1
                        n2, s2, l2, c2 = sta2
                        if n1 != n2 or s1 != s2:
                            continue
                        pair = "%s.%s.%s:%s.%s.%s" % (n1, s1, l1, n2, s2, l2)
                        if pair not in pairs:
                            continue
                        comp = "%s%s" % (c1[-1], c2[-1])
                        if comp in params.cc.components_to_compute_single_station:
                            if filter.AC and c1[-1] == c2[-1]:
                                single_station_pair_index_ac.append(
                                    ["%s.%s.%s_%s.%s.%s_%s" % (n1, s1, l1, n2, s2, l2, comp),
                                    names_idx[tuple(sta1)], names_idx[tuple(sta2)]])
                            elif filter.SC:
                            # If the components are different, we can just
                            # process them using the default CC code (should warn)
                                single_station_pair_index_sc.append(
                                    ["%s.%s.%s_%s.%s.%s_%s" % (n1, s1, l1, n2, s2, l2, comp),
                                    names_idx[tuple(sta1)], names_idx[tuple(sta2)]])
                        if comp[::-1] in params.cc.components_to_compute_single_station:
                            if filter.SC and c1[-1] != c2[-1]:
                                # If the components are different, we can just
                                # process them using the default CC code (should warn)
                                single_station_pair_index_sc.append(
                                    ["%s.%s.%s_%s.%s.%s_%s" % (n1, s1, l1, n2, s2, l2, comp[::-1]),
                                    names_idx[tuple(sta2)], names_idx[tuple(sta1)]])

                # logger.debug("CC index: %s" % cc_index)
                # logger.debug("single station AC: ", single_station_pair_index_ac)
                # logger.debug("single station SC: ", single_station_pair_index_sc)

                filterlow = float(filter.freqmin)
                filterhigh = float(filter.freqmax)
                # logger.debug("Filter: %s - %s Hz" % (filterlow, filterhigh))
                freq_sel = np.where((freq_vec >= filterlow) & (freq_vec <= filterhigh))[0]
                napod = max(3, int(round(0.1 * (filterhigh - filterlow)
                                         / (freq_vec[1] - freq_vec[0]))))
                # PSD whitening: the amplitude spectrum of the window
                # (one periodogram) smoothed over 10 % of the band width,
                # as whiten_ccf; unsmoothed, X/sqrt(P) was X/|X| (brutal)
                if params.cc.whitening != "N" and params.cc.whitening_type == "PSD":
                    from scipy.ndimage import uniform_filter1d as _uf1d
                    psds_f = _uf1d(psds, max(1, 2 * napod + 1), axis=1,
                                   mode="nearest")
                else:
                    psds_f = psds
                low = freq_sel[0] - napod
                if low <= 0:
                    low = 0
                p1 = freq_sel[0]
                p2 = freq_sel[-1]
                high = freq_sel[-1] + napod
                if high > nfft / 2:
                    high = int(nfft // 2)

                # Bandpassed copy of data for this filter band.
                # Computed once here and reused by all modes (AC, CC, SC) and
                # algorithms (CC, PCC) to avoid redundant bandpass calls.
                # For CC+whiten: _data_raw feeds FFT→whiten2 (whiten2 applies
                # the spectral window itself, so no prior bandpass is needed).
                # For PCC and AC: _data_bp is the starting point.
                # For CC+no-whiten: _data_bp is used directly.
                # No copy needed — data is never modified in the filter loop
                # (whiten2 and winsorizing operate on ffts, not on data/_data_raw).
                _data_raw = data
                # Vectorized bandpass: one sosfilt call on (n_stations, N)
                # instead of N individual bandpass() calls, each of which
                # re-runs iirfilter+zpk2sos. SOS coefficients pre-computed above.
                # flow: Band-pass copy of the data
                _data_bp = _sosfilt(_filter_sos[filter_name], data, axis=1)

                # ── Auto-Correlation (AC) ─────────────────────────────────
                # Whitening must NOT be applied before AC: spectral whitening
                # forces |X[k]| = 1, so X[k]*conj(X[k]) = 1 for all k and the
                # IFFT gives a perfect sinc — the CCF is then identical to the
                # reference and dv/v ≡ 0 by construction.  Always use the
                # bandpassed (non-whitened) copy for AC.
                # flow: ? AC pairs?
                if len(single_station_pair_index_ac):
                    # flow: Autocorrelations: band-passed, never whitened; CC or PCC (cc_type_single_station_AC)
                    tmp = _data_bp.copy()
                    if not params.cc.clip_after_whiten:
                        # Pre-whitening clipping path: winsorise on raw timeseries
                        pass  # already applied above if clip_after_whiten=N
                    else:
                        tmp = winsorizing(tmp, params, input="timeseries")

                    if params.cc.cc_type_single_station_AC == "CC":
                        ffts = sf.fftn(tmp, [nfft, ], axes=[1, ])
                        energy = np.real(np.sqrt(np.mean(
                            sf.ifft(ffts, n=nfft, axis=1) ** 2,
                            axis=1)))
                        corr = myCorr2(ffts,
                                       np.round(params.cc.maxlag / dt),
                                       energy,
                                       single_station_pair_index_ac,
                                       plot=False,
                                       nfft=nfft,
                                       normalized=params.cc.cc_normalisation)
                        del energy, ffts

                    elif params.cc.cc_type_single_station_AC == "PCC":
                        # No whitening for AC — PCC on bandpassed timeseries
                        corr = pcc_xcorr(tmp,
                                         np.round(params.cc.maxlag / dt),
                                         None,
                                         single_station_pair_index_ac,
                                         normalized=params.cc.cc_normalisation)
                    else:
                        logging.error("cc_type_single_station_AC = %s not implemented, "
                              "exiting")
                        exit(1)

                    for key in corr:
                        ccfid = key.replace("_","+") + "+" + filter_name + "+" + thisdate
                        logger.log(_log.TRACE, "CCF ID: %s", ccfid)
                        if ccfid not in allcorr:
                            allcorr[ccfid] = {}
                        allcorr[ccfid][thistime] = corr[key]
                    del corr, tmp
                    # tmp_pcc is either an alias of tmp or a whitened copy;
                    # both are released above (tmp) or go out of scope here.

                # ── Cross-Correlation (CC) ────────────────────────────────
                # whitening = A (all pairs), N (none) or C (only pairs of
                # different components, e.g. ZE; ZZ/EE/NN are not whitened)
                _w = params.cc.whitening
                if _w == "C":
                    _cc_groups = [
                        ([p for p in cc_index if p[0][-2] != p[0][-1]], True),
                        ([p for p in cc_index if p[0][-2] == p[0][-1]], False)]
                else:
                    _cc_groups = [(cc_index, _w != "N")]
                # flow: ? each group of inter-station pairs (whitening = C: same and cross components apart)
                for cc_index, _do_whiten in _cc_groups:
                    if not len(cc_index):
                        continue
                    # flow: ? cc_type = CC (else PCC)?
                    if params.cc.cc_type == "CC":
                        # CC+whiten: whiten2 applies the spectral window, so
                        # feed raw data into FFT (no prior bandpass needed).
                        # CC+no-whiten: use the pre-bandpassed copy.
                        # flow: FFT of the raw data (to be whitened) or of the band-passed copy
                        _cc_src = _data_raw if _do_whiten else _data_bp
                        ffts = sf.fftn(_cc_src, [nfft, ], axes=[1, ])
                        # flow: ? whiten this group (whitening = A, or C and different components)?
                        if _do_whiten:
                            # flow: Whiten in the filter band (whitening_type: B, PSD or HANN)
                            whiten2(ffts, nfft, low, high, p1, p2, psds_f,
                                    params.cc.whitening_type)  # inplace
                        # flow: ? clip_after_whiten?
                        if params.cc.clip_after_whiten:
                            # flow: Winsorize the whitened traces, band-limit again
                            ffts = winsorizing(ffts, params, input="fft", nfft=nfft)
                            ffts *= band_window(nfft, low, high, p1, p2)[None, :]
                        # flow: Correlate in the frequency domain, normalise (cc_normalisation) (myCorr2)
                        energy = np.real(np.sqrt(np.mean(
                            sf.ifft(ffts, n=nfft, axis=1) ** 2, axis=1)))
                        corr = myCorr2(ffts,
                                       np.round(params.cc.maxlag / dt),
                                       energy,
                                       cc_index,
                                       plot=False,
                                       nfft=nfft,
                                       normalized=params.cc.cc_normalisation)
                        for key in corr:
                            ccfid = key.replace("_","+") + "+" + filter_name + "+" + thisdate
                            if ccfid not in allcorr:
                                allcorr[ccfid] = {}
                            allcorr[ccfid][thistime] = corr[key]
                        del corr, energy, ffts

                    elif params.cc.cc_type == "PCC":
                        # PCC: bandpass is already done (_data_bp). If whitening
                        # is requested, whiten2 adds spectral shaping on top.
                        # flow: Phase cross-correlation of the band-passed data, whitened if asked (pcc_xcorr)
                        _data_pcc = _data_bp.copy()
                        if _do_whiten:
                            ffts_pcc = sf.fftn(_data_pcc, [nfft, ], axes=[1, ])
                            whiten2(ffts_pcc, nfft, low, high, p1, p2, psds_f,
                                    params.cc.whitening_type)  # inplace
                            _data_pcc = np.real(sf.ifft(ffts_pcc, n=nfft, axis=1)[:, :_data_pcc.shape[1]])
                            del ffts_pcc
                        if params.cc.clip_after_whiten:
                            # as for CC: normalise per filter, after the
                            # band-pass (and whitening); it was skipped
                            _data_pcc = winsorizing(_data_pcc, params, input="timeseries")
                        corr = pcc_xcorr(_data_pcc,
                                         np.round(params.cc.maxlag / dt),
                                         None,
                                         cc_index,
                                         normalized=params.cc.cc_normalisation)
                        for key in corr:
                            ccfid = key.replace("_","+") + "+" + filter_name + "+" + thisdate
                            if ccfid not in allcorr:
                                allcorr[ccfid] = {}
                            allcorr[ccfid][thistime] = corr[key]
                        del corr, _data_pcc

                    else:
                        logging.error("cc_type = %s not implemented, "
                              "exiting")
                        exit(1)

                # ── Same-station Cross-Component (SC) ─────────────────────
                # flow: ? SC pairs?
                if len(single_station_pair_index_sc):
                    # flow: Same-station cross-components: as inter-station, CC or PCC (cc_type_single_station_SC)
                    if params.cc.cc_type_single_station_SC == "CC":
                        # Same logic as CC/CC above: raw → whiten2, or bp → no-whiten.
                        _sc_src = _data_raw if params.cc.whitening in ("A", "C") else _data_bp
                        ffts = sf.fftn(_sc_src, [nfft, ], axes=[1, ])
                        if params.cc.whitening in ("A", "C"):
                            whiten2(ffts, nfft, low, high, p1, p2, psds_f,
                                    params.cc.whitening_type)  # inplace
                        if params.cc.clip_after_whiten:
                            ffts = winsorizing(ffts, params, input="fft", nfft=nfft)
                            ffts *= band_window(nfft, low, high, p1, p2)[None, :]
                        energy = np.real(np.sqrt(np.mean(
                            sf.ifft(ffts, n=nfft, axis=1) ** 2, axis=1)))
                        corr = myCorr2(ffts,
                                       np.round(params.cc.maxlag / dt),
                                       energy,
                                       single_station_pair_index_sc,
                                       plot=False,
                                       nfft=nfft,
                                       normalized=params.cc.cc_normalisation)
                        for key in corr:
                            ccfid = key.replace("_","+") + "+" + filter_name + "+" + thisdate
                            logger.log(_log.TRACE, "CCF ID - SC: %s", ccfid)
                            if ccfid not in allcorr:
                                allcorr[ccfid] = {}
                            allcorr[ccfid][thistime] = corr[key]
                        del corr, energy, ffts

                    elif params.cc.cc_type_single_station_SC == "PCC":
                        # Same as CC/PCC: start from _data_bp, optionally whiten.
                        _data_sc_pcc = _data_bp.copy()
                        if params.cc.whitening in ("A", "C"):
                            ffts_sc_pcc = sf.fftn(_data_sc_pcc, [nfft, ], axes=[1, ])
                            whiten2(ffts_sc_pcc, nfft, low, high, p1, p2, psds_f,
                                    params.cc.whitening_type)  # inplace
                            _data_sc_pcc = np.real(sf.ifft(ffts_sc_pcc, n=nfft, axis=1)[:, :_data_sc_pcc.shape[1]])
                            del ffts_sc_pcc
                        if params.cc.clip_after_whiten:
                            _data_sc_pcc = winsorizing(_data_sc_pcc, params, input="timeseries")
                        corr = pcc_xcorr(_data_sc_pcc,
                                         np.round(params.cc.maxlag / dt),
                                         None,
                                         single_station_pair_index_sc,
                                         normalized=params.cc.cc_normalisation)
                        for key in corr:
                            ccfid = key.replace("_","+") + "+" + filter_name + "+" + thisdate
                            logger.log(_log.TRACE, "CCF ID - SC PCC: %s", ccfid)
                            if ccfid not in allcorr:
                                allcorr[ccfid] = {}
                            allcorr[ccfid][thistime] = corr[key]
                        del corr, _data_sc_pcc

                    else:
                        logging.error("cc_type_single_station_SC = %s not implemented, "
                              "exiting")
                        exit(1)
                del _data_raw, _data_bp
            del psds

        # flow: ? keep_all?
        if params.cc.keep_all:
            # flow: Write every window's CCF
            for ccfid, windows in allcorr.items():
                station1, station2, components, filterid, date = ccfid.split('+')
                window_times = list(windows.keys())
                corrs = np.asarray(list(windows.values()))
                xr_save_ccf_all(
                    root=params.global_.output_folder,
                    lineage=lineage_names,
                    step_name=filterid,  # filterid from ccfid = filter step name e.g. 'filter_1'
                    station1=station1,
                    station2=station2,
                    components=components,
                    date=date,
                    window_times=window_times,
                    taxis=t_axis,
                    corrs=corrs,
                )

        # flow: ? keep_days?
        if params.cc.keep_days:
            # flow: Stack the windows of the day (stack_method) and write the daily CCFs
            for ccfid in allcorr.keys():
                logging.debug("Exporting %s" % ccfid)
                station1, station2, components, filter_name, date = \
                    ccfid.split('+')

                corrs = np.asarray(list(allcorr[ccfid].values()))
                if not len(corrs):
                    logger.debug("No data to stack.")
                    continue
                fmin, fmax = filter_freq.get(filter_name, (1.0, params.cc.cc_sampling_rate / 2))
                corr = stack(corrs, params.cc.stack_method, params.cc.pws_timegate,
                             params.cc.pws_power, params.cc.cc_sampling_rate,
                             freqmin=fmin, freqmax=fmax,
                             tfpws_nscales=params.cc.tfpws_nscales)
                if not len(corr):
                    logger.debug("No data to save.")
                    continue
                thisdate = goal_day
                thistime = "0_0"
                save_daily_ccf(
                    root=params.global_.output_folder,
                    lineage=lineage_names,
                    step_name=filter_name,  # filter_name from ccfid = filter step name e.g. 'filter_1'
                    station1=station1,
                    station2=station2,
                    components=components,
                    date=thisdate,
                    corr=corr,
                    taxis=t_axis,
                )

        # THIS SHOULD BE IN THE API
        # flow: Mark Done, create the stack jobs
        massive_update_job(db, jobs, "D")
        if not batch["params"].global_.hpc:
            propagate_downstream(db, batch)

        logger.debug("Job Finished. It took %.2f seconds (preprocess: %.2f s & "
                     "process %.2f s)" % ((time.time() - jt),
                                          start_processing - jt,
                                          time.time() - start_processing))
        del stream, allcorr
    _log.end(logger, 'cc')
