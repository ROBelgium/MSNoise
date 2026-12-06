r""".. _step_cc:

Cross-correlation: daily CCFs
=============================

Correlates the preprocessed traces of every station pair (and, for single
stations, components with each other or a trace with itself) in sliding
windows, for each :term:`filter`, and stacks the windows into one
:term:`CCF` per day.
Inter-station: :footcite:t:`ShapiroCampillo2004`, :footcite:t:`Bensen2007`;
phase cross-correlation (PCC2) as a transient-robust alternative.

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

How it works
------------

.. msnoise-flow:: msnoise.s03_compute_no_rotation.main
   :caption: The worker, drawn from the ``# flow:`` comments in the code
      (:mod:`msnoise.core.flowchart`).

Why the correlation of noise gives the waves between two stations, and what
that assumes: :ref:`physics`.

The worker operates on 2-D arrays of shape ``(n_stations, N)`` — one row per
pre-processed trace, one column per sample — and processes all station pairs
simultaneously for each time window.  Two independent correlation algorithms
are available:

* **CC** — classic Generalised Normalised Cross-Correlation (GNCC), computed
  in the frequency domain via FFT (see `Cross-Correlation (CC)`_ below).
* **PCC** — Phase Cross-Correlation v2 (PCC2), a transient-robust
  alternative that operates in the time domain before taking any FFT (see
  `Phase Cross-Correlation (PCC2)`_ below).

The algorithm is selected per correlation mode through three independent
configuration parameters: ``cc_type`` (inter-station CC),
``cc_type_single_station_AC`` (auto-correlation) and
``cc_type_single_station_SC`` (same-station cross-component).


Cross-Correlation (CC)
~~~~~~~~~~~~~~~~~~~~~~

The classic ambient-noise cross-correlation (:footcite:t:`ShapiroCampillo2004`;
:footcite:t:`Bensen2007`) is computed using the tiled-batch implementation
:func:`~msnoise.core.compute.myCorr2`.

**Shared pre-processing per time window** (CC and SC modes — NOT AC):

1. **Temporal normalisation** (:footcite:t:`Bensen2007`), to keep
   earthquakes and glitches from dominating the correlation, *before*
   whitening (default) or *after* (``clip_after_whiten = Y``); set by
   :confval:`cc.winsorizing`:

   - :math:`k > 0` — clipping at :math:`\pm k\,\sigma_x` (:math:`\sigma_x`
     the standard deviation of the window);
   - :math:`-1` — one-bit: :math:`\tilde{x} = \operatorname{sign}(x)`;
   - :math:`-2` — running absolute mean normalisation (RAMN):

     .. math::

         \tilde{x}_n = \frac{x_n}{w_n}, \qquad
         w_n = \frac{1}{2N+1} \sum_{j=n-N}^{n+N} |d_j|,

     with :math:`N` samples in :confval:`cc.ramn_window` and :math:`d` the
     trace, or its copy band-passed in the earthquake band
     :confval:`cc.ramn_eqfilt` (Bensen et al. 2007, eq. 2);
   - 0 — none.

2. **Time-domain taper** — a cosine (Hann) taper of width
   ``cc_taper_fraction × N`` is applied symmetrically to both ends to
   suppress spectral leakage.

3. **Single bandpass per filter band** — one bandpassed copy ``_data_bp``
   is computed from the raw tapered data at the start of each filter
   iteration and reused by CC and SC modes. AC always uses _data_bp
   algorithms (CC, PCC).  No mode bandpasses the data a second time.

**Processing chain — CC algorithm:**

For each requested pair :math:`(i, j)` in each filter band:

- ``whitening = N`` — ``_data_bp`` fed directly into the cross-spectrum:

  .. math::

      C_{ij}[k] = X_i^*[k] \cdot X_j[k], \quad
      X_i = \mathcal{F}\{x_i^\text{bp}[n]\}

- ``whitening ≠ N`` — raw (non-bandpassed) data fed into FFT, then
  spectral whitening applied in-place by
  :func:`~msnoise.core.compute.whiten2` (which itself bandlimits to
  ``[f_\text{low}, f_\text{high}]``, making a prior bandpass redundant):

  .. math::

      \tilde{X}_i[k] = T[k]\; \frac{X_i[k]}{|X_i[k]|}, \qquad
      X_i = \mathcal{F}\{x_i[n]\},

  with :math:`T[k]` the spectral window: 1 in the filter band
  (``filter.freqmin``–``freqmax``), a :math:`\cos^2` taper on each side
  over 10 % of the band width (at least 3 bins), 0 outside. The amplitude spectrum is flattened, the phase (which carries the
  travel times) is kept. The ``whitening_type`` sets the shape:

  - ``B`` (brutal, default) — as above, :math:`|\tilde{X}| = T`;
  - ``HANN`` — :math:`\tilde{X}[k] = w_\text{Hann}[k]\, X[k]/|X[k]|` across
    the band: smoother in frequency, so the CCF has shorter side lobes;
  - ``PSD`` — :math:`\tilde{X}[k] = T[k]\, X[k]/\bar{P}[k]` with
    :math:`\bar{P}` the amplitude spectrum of the same window smoothed over
    ±10 % of the band width (boxcar; before 2.0 it was not smoothed, so
    PSD whitening was the brutal one), then bins whose
    amplitude exceeds the RMS :math:`A` of the 5th–95th percentile bins are
    scaled down to :math:`A` (phase kept): flattens the smooth spectral shape,
    keeps the finer variations, removes narrow peaks.

  Whitening each trace separately makes the CCF depend on the phase only
  (:footcite:t:`Bensen2007`): monochromatic sources and the microseism peak
  no longer dominate the band. ``B`` and ``HANN`` change the relative
  amplitudes of Z, E and N, so they are not compatible with rotation
  (:mod:`msnoise.s04_rotate`).

The IFFT, folding and optional normalisation follow in all cases:

.. math::

    c_{ij}[\tau] = \mathcal{F}^{-1}\{C_{ij}[k]\} / N

**Normalisation** (``cc_normalisation``): ``POW`` — divide by the
product of RMS energies :math:`(e_i \cdot e_j)`; ``MAX`` — divide by
the CCF maximum; ``ABSMAX`` — divide by the absolute maximum.

.. rubric:: References

.. footcite:p:`ShapiroCampillo2004,Bensen2007`


Phase Cross-Correlation (PCC2)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Phase Cross-Correlation (:footcite:t:`Schimmel1999`; :footcite:t:`Schimmel2011`) is an
alternative to the classic GNCC that discards amplitude information entirely
at every sample, making it intrinsically robust against transient noise
(earthquakes, instrumental glitches) *without* requiring explicit temporal
normalisation such as one-bit or clipping.  MSNoise implements PCC version 2
(PCC2), the FFT-accelerated formulation introduced by :footcite:t:`Ventosa2019` and
:footcite:t:`Ventosa2023` as part of the FastPCC package.  The implementation is self-contained
in :func:`~msnoise.core.compute.pcc_xcorr` and does **not** depend on the
``phasecorr`` or ``fastpcc`` external packages.

**Processing chain — PCC2 algorithm:**

For each trace the shared ``_data_bp`` (already bandpassed to
:math:`[f_\text{low}, f_\text{high}]`) is used directly:

1. **Optional spectral whitening** — if ``whitening ≠ N``, ``_data_bp``
   is FFT-whitened within the band and transformed back to the time domain.
   This distributes energy evenly across the passband *before* the per-sample
   amplitude normalisation, so the resulting phase signal reflects broadband
   coherence rather than being dominated by the most energetic frequency.

2. **Analytic signal and amplitude normalisation** — the complex analytic
   signal :math:`x_i^{(a)}[n]` is computed via the Hilbert transform
   (:func:`scipy.signal.hilbert`).  Each sample is divided by its own
   amplitude to produce the *phase signal* :math:`\varphi_i`:

   .. math::

       \varphi_i[n] = \frac{x_i^{(a)}[n]}{|x_i^{(a)}[n]| + \varepsilon}

   where :math:`\varepsilon = 10^{-6} \max_n |x_i^{(a)}[n]|` is a numerical
   stability floor (matching FastPCC's ``AmpNormf`` convention).
   By construction :math:`|\varphi_i[n]| \leq 1`, and amplitude transients
   (earthquakes, glitches) are reduced to exactly the same per-sample weight
   as the ambient noise — no explicit temporal normalisation is needed.

3. **Zero-padding** — each phase signal is zero-padded to
   :math:`N_z = \text{next\_fast\_len}(N + \tau_\text{max})` to compute a
   linear (non-circular) cross-correlation.

4. **FFT cross-spectrum and IFFT** — all phase signals are pre-transformed
   once, then for each pair :math:`(i, j)`:

   .. math::

       \text{PCC2}_{ij}[\tau] = \mathcal{F}^{-1}\!\left\{
           \Phi_i^*[k] \cdot \Phi_j[k]
       \right\} \Big/ N

   Division by :math:`N` (not :math:`N_z`) gives a peak amplitude of
   approximately 1 for identical signals.

5. **Lag unwrapping** — positive lags :math:`0 \ldots \tau_\text{max}`
   come from ``full[0:\tau_\text{max}+1]``, negative lags
   :math:`-\tau_\text{max} \ldots -1` from ``full[N_z-\tau_\text{max}:N_z]``.

6. **Normalisation** — ``MAX`` or ``ABSMAX`` as for CC; ``POW`` is silently
   ignored because amplitudes are discarded in step 2.

.. rubric:: References

.. footcite:p:`Schimmel1999,Schimmel2011,Ventosa2019,Ventosa2023`


Same-Station Cross-Component (SC)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

When ``components_to_compute_single_station`` contains cross-component pairs
(e.g. ``ZN``, ``ZE``, ``NE``) with station indices :math:`i = j` but different
component indices, MSNoise computes the cross-correlation between two components
of the same sensor.  SC was introduced for seismic monitoring by
:footcite:t:`DePlaen2016`, who showed it outperforms inter-station CC when only
a single broadband station is available:

.. math::

    C_{i\alpha, i\beta}(\tau) = \int_{-\infty}^{\infty}
        d_{i\alpha}(t)\, d_{i\beta}(t + \tau)\, dt,
        \qquad \alpha \neq \beta

where :math:`\alpha, \beta \in \{Z, N, E\}` are distinct component labels at
the same station :math:`i`.  The SC function reconstructs an approximation to
the Green's function between two virtual sensors co-located at the same site
but oriented differently, making it sensitive to surface-wave velocity changes
in the shallow crust.

The algorithm (CC or PCC2) is selected independently via
``cc_type_single_station_SC``.

.. rubric:: References

.. footcite:p:`DePlaen2016`



Auto-Correlation (AC)
~~~~~~~~~~~~~~~~~~~~~

When ``components_to_compute_single_station`` includes same-component pairs
(e.g. ``ZZ``) and station indices satisfy :math:`i = j`, MSNoise computes
the zero-offset autocorrelation function (ACF).  The ACF is the
zero-lag cross-correlation of a trace with a time-delayed copy of itself:

.. math::

    C_{ii}(\tau) = \int_{-\infty}^{\infty}
        d_i(t)\, d_i(t + \tau)\, dt

which is equivalent to the inverse Fourier transform of the power spectrum
:math:`|X_i(\nu)|^2`.  The ACF provides a *zero-offset reflection response*
beneath the station — the same signal that would be recorded if the station
were both source and receiver (:footcite:t:`Romero2018`).  AC was used for
volcano monitoring alongside SC by :footcite:t:`DePlaen2016`, and the
combination of AC with PCC was demonstrated at Mt. Etna by
:footcite:t:`DePlaen2019`.

The algorithm (CC or PCC2) is selected independently for AC via
``cc_type_single_station_AC``.  PCC2 is strongly recommended for AC because
it suppresses the zero-lag spike inherent to the classical autocorrelogram
and is insensitive to amplitude transients without requiring explicit
temporal normalisation.

.. note::

    The ``whitening`` setting does not apply to AC: brutal whitening forces
    :math:`|X_i(\nu)| = 1`, so the ACF would collapse to a sinc and carry no
    structural information. AC use the band-passed data (``_data_bp``);
    temporal normalisation (``winsorizing``) still applies. For CC
    autocorrelations, ``whitening_ac = Y`` divides each window's spectrum by
    its amplitude spectrum smoothed over ±10 % of the band, which removes the
    spectral shape and keeps the fine structure. PCC (default for AC) needs no
    whitening: it ignores amplitudes.

    To keep the relative amplitudes of the Z, E, N autocorrelations (needed
    e.g. for diffuse-field H/V ratios), use ``cc_type_single_station_AC =
    CC``, ``cc_normalisation = NO`` and ``winsorizing = 0``: PCC and
    per-component normalisation discard amplitude, and per-component
    clipping distorts the spectral ratios.

.. rubric:: References

.. footcite:p:`DePlaen2016,DePlaen2019,Romero2018`


Stacking daily windows
~~~~~~~~~~~~~~~~~~~~~~

For each ``corr_duration``-long window, and for each configured filter, the
CCF (CC or PCC2) is computed and accumulated.  If ``keep_all = Y`` the
individual window CCFs are written to disk.  By default (``keep_days = Y``),
all windows for the day are stacked into a single daily CCF using
``linear``, ``pws`` (:footcite:t:`Schimmel1997`), or ``tfpws``
(:footcite:t:`Schimmel2007`) — controlled by ``stack_method``.

.. note::

    PWS and tf-PWS are provided as experimental options.  They have not been
    systematically cross-validated for CC/PCC daily stacking.  Use with caution.

.. footbibliography::
"""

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
from .core.compute import whiten2
from .core.compute import pcc_xcorr



import scipy.signal
import scipy.fft as sf
from scipy.fft import next_fast_len
from obspy.signal.filter import bandpass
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
    logger.info('*** Starting: Compute CC ***')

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
            # correlation 0.40 in 5-35 s on pure noise at 0.5-2 Hz; 0.12
            # with order 4)
            fn: _zpk2sos(*_iirfilter(
                4,
                [2.0 * float(fcfg.freqmin) / _fs,
                 2.0 * float(fcfg.freqmax) / _fs],
                btype='band', ftype='butter', output='zpk'
            ))
            for fn, fcfg in filters
        }
        logger.info("New CC Job: %s (%i pairs with %i stations)" %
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
        # windows of exactly corr_duration * fs samples: slide() keeps both
        # ends, so a corr_duration-long window had one sample more than
        # the data period (shared with the next window), and the last
        # window of the day was lost for every station without the next
        # day's 00:00:00 sample (traces of unequal length are dropped below)
        # flow: ? each corr_duration window (overlap)
        for tmp in stream.slide(params.cc.corr_duration - dt,
                                params.cc.corr_duration * (1 - params.cc.overlap)):
            logger.debug("Processing %s - %s" % (tmp[0].stats.starttime,
                                                 tmp[0].stats.endtime))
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
                        # flow: Whiten the autocorrelations by their smoothed spectrum (whitening_ac)
                        if getattr(params.cc, "whitening_ac", False):
                            # divide by the amplitude spectrum smoothed over
                            # +-10 % of the band: removes the spectral shape,
                            # keeps the fine structure (brutal whitening
                            # would leave |X|^2 = 1, a sinc)
                            from scipy.ndimage import uniform_filter1d as _uf1d
                            _amp = _uf1d(np.abs(ffts[:, :nfft // 2 + 1]),
                                         max(1, 2 * napod + 1), axis=1, mode="nearest")
                            whiten2(ffts, nfft, low, high, p1, p2, _amp, "PSD")
                        energy = np.real(np.sqrt(np.mean(
                            sf.ifft(ffts, n=nfft, axis=1) ** 2,
                            axis=1)))
                        corr = myCorr2(ffts,
                                       np.ceil(params.cc.maxlag / dt),
                                       energy,
                                       single_station_pair_index_ac,
                                       plot=False,
                                       nfft=nfft,
                                       normalized=params.cc.cc_normalisation)
                        del energy, ffts

                    elif params.cc.cc_type_single_station_AC == "PCC":
                        # No whitening for AC — PCC on bandpassed timeseries
                        corr = pcc_xcorr(tmp,
                                         np.ceil(params.cc.maxlag / dt),
                                         None,
                                         single_station_pair_index_ac,
                                         normalized=params.cc.cc_normalisation)
                    else:
                        logging.error("cc_type_single_station_AC = %s not implemented, "
                              "exiting")
                        exit(1)

                    for key in corr:
                        ccfid = key.replace("_","+") + "+" + filter_name + "+" + thisdate
                        logger.debug("CCF ID: %s" % ccfid)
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
                            # flow: Winsorize the whitened traces
                            ffts = winsorizing(ffts, params, input="fft", nfft=nfft)
                        # flow: Correlate in the frequency domain, normalise (cc_normalisation) (myCorr2)
                        energy = np.real(np.sqrt(np.mean(
                            sf.ifft(ffts, n=nfft, axis=1) ** 2, axis=1)))
                        corr = myCorr2(ffts,
                                       np.ceil(params.cc.maxlag / dt),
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
                        corr = pcc_xcorr(_data_pcc,
                                         np.ceil(params.cc.maxlag / dt),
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
                        energy = np.real(np.sqrt(np.mean(
                            sf.ifft(ffts, n=nfft, axis=1) ** 2, axis=1)))
                        corr = myCorr2(ffts,
                                       np.ceil(params.cc.maxlag / dt),
                                       energy,
                                       single_station_pair_index_sc,
                                       plot=False,
                                       nfft=nfft,
                                       normalized=params.cc.cc_normalisation)
                        for key in corr:
                            ccfid = key.replace("_","+") + "+" + filter_name + "+" + thisdate
                            logger.debug("CCF ID - SC: %s" % ccfid)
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
                        corr = pcc_xcorr(_data_sc_pcc,
                                         np.ceil(params.cc.maxlag / dt),
                                         None,
                                         single_station_pair_index_sc,
                                         normalized=params.cc.cc_normalisation)
                        for key in corr:
                            ccfid = key.replace("_","+") + "+" + filter_name + "+" + thisdate
                            logger.debug("CCF ID - SC PCC: %s" % ccfid)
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

        logger.info("Job Finished. It took %.2f seconds (preprocess: %.2f s & "
                     "process %.2f s)" % ((time.time() - jt),
                                          start_processing - jt,
                                          time.time() - start_processing))
        del stream, allcorr
    logger.info('*** Finished: Compute CC ***')
