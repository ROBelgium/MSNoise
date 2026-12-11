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

    msnoise cc compute-cc               # msnoise -t 4 cc compute-cc: 4 workers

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

With :confval:`cc.output_layout` = ``tile`` (large arrays) the stations are
hashed into :confval:`cc.tile_blocks` blocks and a batch is one tile (all
pairs between two blocks) of a day, written as one file per tile::

    <output_folder>/preprocess_N/cc_N/filter_M/_output/tiles/<daily|all>/<comp>/T<bi>_<bj>/<YYYY-MM-DD>__<part>.nc

Each station is read in ``tile_blocks`` batches per day: use it with stored
preprocessed days (:confval:`preprocess.preprocess_store` = Y).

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

Each window is normalised in time to keep earthquakes and glitches from
dominating (:footcite:t:`Bensen2007`), at two stages, each optional:
:confval:`cc.time_norm_before_whiten` once on the broadband trace, before
the whitening and the band-pass (default: clip at 3σ), and
:confval:`cc.time_norm_after_whiten` per filter, on the trace whitened in
that band, or band-passed when there is no whitening (autocorrelations,
``whitening = N``), then limited to the band again (default: RAMN). Both
take the same values:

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

    with :math:`N` samples in :confval:`cc.ramn_window` (0, the default:
    :math:`1/(4 f_{min})`, a full window of half the longest period, with
    :math:`f_{min}` the filter's ``freqmin`` after the whitening and
    :confval:`preprocess.preprocess_highpass` before it) and :math:`d` the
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
default) lost nothing, and one-bit as :confval:`cc.time_norm_after_whiten`
did as well as one-bit after the band-pass. For bands far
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
band-passed once per filter (Butterworth, order 4). After the whitening,
:confval:`cc.time_norm_after_whiten` normalises the trace of each band and
the result is limited to the band again (one-bit spreads about a quarter of
the power into odd harmonics outside the band).

Doing both is the default: a light clip before (3σ) keeps a transient from
setting the whitening of its window (the whitening is a long filter in
time: it spreads a spike over the window, where no later clip can find it),
and RAMN after equalises the amplitudes in the band. On Ridgecrest (0.5–2 Hz,
before and after the M7.1), Axial Seamount (1–2 Hz, 2015 eruption) and
Ridgecrest records with injected spikes and bursts, this pair gave the
daily CCFs closest to the reference, the most MWCS measurements, and lost
the least to the glitches; one-bit on the broadband trace was the worst
(CCF similarity halved). The RAMN window (0.5–5 s at 0.5–2 Hz) changed
little; ``ramn_window = 0`` takes a quarter of the longest period of each
band.
One-bit or RAMN at both stages is redundant (``msnoise config check`` warns).

Order of the steps, per filter, for each kind of pair:

.. list-table::
   :header-rows: 1

   * - pairs
     - order (*before*: ``time_norm_before_whiten``, *after*:
       ``time_norm_after_whiten``; each skipped when 0)
   * - CC and SC, ``cc_type`` CC
     - *before* (broadband), whiten, *after* (then band-limit), correlate
   * - CC and SC, ``cc_type`` PCC
     - *before* (broadband), band-pass, whiten if asked, *after*, PCC
   * - AC, ``cc_type_single_station_AC`` CC (never whitened)
     - *before* (broadband), band-pass, *after* (then band-limit), correlate
   * - AC, PCC
     - *before* (broadband), band-pass, *after*, PCC

Band-pass, then one-bit, then whiten, in that order, is not available:
whiten then one-bit did as well in the test above (stacked SNR 140 against 115 with a microseism 30 times
stronger than the signal).

The correlation in the frequency domain is circular: lags near
``±maxlag`` also correlate the start of each window with its end. With
30-min windows and a 120-s ``maxlag``, zero padding changed the
signal-to-noise ratio of a stacked arrival at 100 s by less than 1.5 %, so
the FFTs are not padded (as in MSNoise 1.x).

The windows sit on a grid from 00:00 (``corr_duration`` long, every
``corr_duration · (1 - overlap)``) and are labelled by the end of their grid
slot. A window cut by the start or the end of the data is correlated only if
it holds at least 90 % of its samples; it then weighs as one window.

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
``cc_normalisation = NO`` and both ``time_norm_*`` = 0.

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
from .core.workflow import (resilient_worker, get_filter_steps_for_cc_step, get_t_axis, massive_update_job, claimed_batches, finish_batch)
from .core.signal import stack, winsorizing, ramn_seconds, get_preprocessed_stream
from .core.io import save_daily_ccf, xr_save_ccf_all, xr_save_ccf_tile, pair_tile
from .core.compute import myCorr2, cross_spectra, ccf_from_cross
from .core.compute import whiten2, _whiten_taper
from .core.compute import pcc_xcorr



import scipy.signal
import scipy.fft as sf
from scipy.fft import next_fast_len
from .core.signal import day_windows
from scipy.signal import iirfilter as _iirfilter, zpk2sos as _zpk2sos, sosfilt as _sosfilt


#: Fraction of a window's samples needed to correlate it (the rest of a
#: window cut by the start or end of the data is lost; above it, the window is
#: labelled by its grid slot and weighs as one window).
WINDOW_MIN_COVERAGE = 0.9


def _rms_from_rfft(F, n):
    """RMS of the real series whose ``rfft`` (length *n*) is *F* (Parseval:
    no inverse FFT): sqrt(sum |x|² / n)."""
    p = np.abs(F) ** 2
    s = p[:, 0] + 2 * p[:, 1:].sum(axis=1)
    if n % 2 == 0:
        s -= p[:, -1]       # the Nyquist bin is not doubled
    return np.sqrt(s) / n


def _correlate(data_raw, data_bp, index, cc_type, do_whiten, params, dt,
               nfft, band, ramn_s=None, ffts=None, fkey=None, as_cross=False):
    """Correlate the pairs of *index* in one window and filter band.

    ``CC``: FFT of the raw data (whitened) or of the band-passed copy, then,
    with ``time_norm_after_whiten``, normalise in time and band-limit again
    (the clip spreads energy out of the band), :func:`myCorr2`. ``PCC``:
    band-passed copy, whitened if asked, clipped, :func:`pcc_xcorr`.

    :param band: ``(low, high, p1, p2, psds)`` of :func:`whiten2`.
    :param ramn_s: RAMN half-window (s) for this band (:func:`ramn_seconds`).
    :param ffts: cache of the window's FFTs (``"raw"``; band-passed by
        *fkey*), shared by the filters and pair groups of a window.
    :param as_cross: ``CC`` with ``cc_normalisation`` NO or POW only: return
        ``(cross_spectra, b0)`` (:func:`cross_spectra`, rows in *index*
        order, half-spectrum bins from *b0*) instead of the CCFs, for a
        linear daily stack summed in the frequency domain.
    """
    low, high, p1, p2, psds = band
    after = params.cc.time_norm_after_whiten
    maxlag = np.round(params.cc.maxlag / dt)
    norm = params.cc.cc_normalisation
    if cc_type == "CC":
        key = "raw" if do_whiten else ("bp", fkey)
        F = None if ffts is None else ffts.get(key)
        if F is None:
            # half spectra of the real windows (rfft): half the work and
            # memory of the full FFT, all the information
            F = sf.rfft(data_raw if do_whiten else data_bp, n=nfft, axis=1)
            if ffts is not None:
                ffts[key] = F
        # whiten2 works in place: on a copy of the shared FFTs
        ffts = F.copy() if do_whiten else F
        if do_whiten:
            whiten2(ffts, nfft, low, high, p1, p2, psds, params.cc.whitening_type)
        if after:
            ffts = winsorizing(ffts, after, params, input="fft", nfft=nfft,
                               eqfilt=False, ramn_s=ramn_s)
            ffts *= _whiten_taper(nfft, low, high, p1, p2)[None, :]
        energy = _rms_from_rfft(ffts, nfft) if norm == "POW" else None
        if as_cross:
            # whitened (and band-limited again): zero outside low:high
            b0, b1 = (low, high) if do_whiten else (0, nfft // 2 + 1)
            return cross_spectra(ffts, energy, index, nfft, b0, b1), b0
        return myCorr2(ffts, maxlag, energy, index, nfft=nfft, normalized=norm)
    if cc_type == "PCC":
        d = data_bp.copy()
        if do_whiten:
            f = sf.rfft(d, n=nfft, axis=1)
            whiten2(f, nfft, low, high, p1, p2, psds, params.cc.whitening_type)
            d = sf.irfft(f, n=nfft, axis=1)[:, :d.shape[1]]
        if after:
            d = winsorizing(d, after, params, eqfilt=False, ramn_s=ramn_s)
        return pcc_xcorr(d, maxlag, None, index, normalized=norm)
    raise ValueError(f"cc_type {cc_type!r} is not implemented (CC or PCC)")


def _pair_indexes(names, pairs, params, filt):
    """``(cc_index, ac_index, sc_index)`` of the window's channels *names*
    (``(net, sta, loc, chan)`` rows of the data array) for the batch's
    *pairs* (a set of ``"N.S.L:N.S.L"``) and the filter's CC/AC/SC flags:
    ``[[ccf_id, i, j], ...]``. Depends only on the channel set, so the CC
    step caches it per set (usually once per batch, not per window and
    filter: at N = 1000 that is 0.5 M pairs each time)."""
    names_idx = {tuple(n): i for i, n in enumerate(names)}
    cc_index, ac_index, sc_index = [], [], []
    if filt.CC and len(params.cc.components_to_compute):
        for sta1, sta2 in itertools.combinations(names, 2):
            n1, s1, l1, c1 = sta1
            n2, s2, l2, c2 = sta2
            if n1 == n2 and s1 == s2 and l1 == l2:
                continue
            if "%s.%s.%s:%s.%s.%s" % (n1, s1, l1, n2, s2, l2) not in pairs:
                continue
            comp = "%s%s" % (c1[-1], c2[-1])
            if comp in params.cc.components_to_compute:
                cc_index.append(
                    ["%s.%s.%s_%s.%s.%s_%s" % (n1, s1, l1, n2, s2, l2, comp),
                     names_idx[tuple(sta1)], names_idx[tuple(sta2)]])
    if len(params.cc.components_to_compute_single_station):
        for sta1, sta2 in itertools.combinations_with_replacement(names, 2):
            n1, s1, l1, c1 = sta1
            n2, s2, l2, c2 = sta2
            if n1 != n2 or s1 != s2:
                continue
            if "%s.%s.%s:%s.%s.%s" % (n1, s1, l1, n2, s2, l2) not in pairs:
                continue
            comp = "%s%s" % (c1[-1], c2[-1])
            if comp in params.cc.components_to_compute_single_station:
                if filt.AC and c1[-1] == c2[-1]:
                    ac_index.append(
                        ["%s.%s.%s_%s.%s.%s_%s" % (n1, s1, l1, n2, s2, l2, comp),
                         names_idx[tuple(sta1)], names_idx[tuple(sta2)]])
                elif filt.SC and c1[-1] != c2[-1]:
                    # an autocorrelation component with filter.AC off is
                    # skipped, not computed as SC (whitened, SC cc_type)
                    sc_index.append(
                        ["%s.%s.%s_%s.%s.%s_%s" % (n1, s1, l1, n2, s2, l2, comp),
                         names_idx[tuple(sta1)], names_idx[tuple(sta2)]])
            if comp[::-1] in params.cc.components_to_compute_single_station:
                if filt.SC and c1[-1] != c2[-1]:
                    sc_index.append(
                        ["%s.%s.%s_%s.%s.%s_%s" % (n1, s1, l1, n2, s2, l2, comp[::-1]),
                         names_idx[tuple(sta2)], names_idx[tuple(sta1)]])
    return cc_index, ac_index, sc_index


def _preprocess_stored(params):
    """False when :confval:`preprocess.preprocess_store` is N: the day is
    preprocessed here, in memory, instead of read from the preprocess step's
    files."""
    return str(getattr(params.preprocess, "preprocess_store", "Y")).upper() not in ("N", "FALSE", "0")


def _write_tiles(params, lineage_names, day, t_axis, out, blocks, windows=False):
    """Write *out* ``{(filter, comp): {"STA1_STA2": ccf}}`` (with *windows*:
    ``{time: ccf}`` per pair) as one file per tile (``output_layout = tile``)."""
    for (filter_name, comp), per_pair in out.items():
        tiles = {}
        for key in per_pair:
            tiles.setdefault(pair_tile(key, blocks), []).append(key)
        for tile, keys in tiles.items():
            keys.sort()
            if not windows:
                data, times, valid = np.array([per_pair[k] for k in keys]), None, None
            else:
                times = sorted({t for k in keys for t in per_pair[k]})
                pos = {t: i for i, t in enumerate(times)}
                data = np.full((len(keys), len(times), len(t_axis)), np.nan, np.float32)
                valid = np.zeros((len(keys), len(times)), np.uint8)
                for i, k in enumerate(keys):
                    for t, ccf in per_pair[k].items():
                        data[i, pos[t]] = ccf
                        valid[i, pos[t]] = 1
            xr_save_ccf_tile(params.global_.output_folder, lineage_names,
                             filter_name, comp, tile, day, keys, t_axis, data,
                             window_times=times, valid=valid, blocks=blocks)


@resilient_worker
def main(loglevel="INFO", chunk_size=0):
    """Worker of ``msnoise cc compute-cc``: claims CC batches (one day, all pairs), correlates every window for every filter of the CC step, writes daily (and, with ``keep_all``, per-window) CCFs, then creates the stack and reference jobs of that day.

    :param chunk_size: split a day into station tiles of about this many pairs (0: no split): the pairs between two blocks of ~sqrt(chunk_size) stations, so a batch reads and FFTs only those stations.

    Runs until no job of the category is To do. Wrapped by
    :func:`~msnoise.core.workflow.resilient_worker`: a batch that raises is
    marked Failed and the worker continues.
    """
    global logger
    logger = get_logger('msnoise.cc', loglevel, with_pid=True)
    _log.start(logger, 'cc')

    # Connection to the DB
    db = connect()

    # preprocess_store = N: each day is preprocessed here, in memory
    _client_cache = {}      # FDSN clients, reused across days
    _responses = None       # instrument responses, read once

    logger.debug("Checking if there are jobs to do")
    if chunk_size > 0:
        logger.info(f"CC chunk_size={chunk_size}: each worker claims up to {chunk_size} pairs per day")

    # flow: ? next day with jobs To do
    for batch in claimed_batches(db, "cc",
                                 group_by="day_lineage", chunk_size=chunk_size, loglevel=loglevel):
        # flow: Claim the day's jobs (all pairs), mark them In progress
        jobs = batch["jobs"]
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

        # flow: ? preprocess_store = N?
        if not _preprocess_stored(params):
            # flow: Preprocess the day in memory (local archive or FDSN), nothing written
            from types import SimpleNamespace
            from .core.preprocessing import preprocess_day
            if _responses is None and str(params.preprocess.remove_response).upper() in ("Y", "TRUE"):
                from .core.signal import preload_instrument_responses
                _responses = preload_instrument_responses(db, return_format="inventory")
            stream, _, _missing = preprocess_day(
                db, [SimpleNamespace(pair=s) for s in stations], goal_day, params,
                responses=_responses, client_cache=_client_cache,
                loglevel=loglevel, logger=logger)
            if _missing:
                logger.debug(f"{goal_day}: no data for {[m.pair for m in _missing]}")
        else:
            # Read per-station preprocessed files — one file per NET.STA.LOC
            # under _output/<goal_day>/<NET.STA.LOC>.mseed (v2 layout).
            _preprocess_step = lineage_names_upstream[-1] if lineage_names_upstream else ""
            _preprocess_out  = os.path.join(params.global_.output_folder,
                                            *lineage_names_upstream[:-1])
            # flow: Read the preprocessed traces of the day
            stream = get_preprocessed_stream(
                _preprocess_out, _preprocess_step, goal_day, stations
            )


        # flow: ? no data?
        if not len(stream):
            logger.debug("Not enough data for this day !")
            logger.debug("Marking jobs 'Fail' and continuing with next !")
            # flow: Mark the jobs Failed
            massive_update_job(db, jobs, "F")
            continue
        # print '##### STREAMS ARE ALL PREPARED AT goal Hz #####'
        dt = 1. / params.cc.cc_sampling_rate
        _tapers = {}    # cosine taper per window length
        logger.debug("Starting slides")
        start_processing = time.time()
        _full_n = int(round(params.cc.corr_duration / dt))
        allcorr = {}     # per-window CCFs: pws/tfpws stacks or keep_all only
        acc = {}         # linear daily stack: {ccfid: [sum, n] or None}
        accx = {}        # same, as summed cross-spectra: {(ccfid, nfft): [sum, n, b0, nfft]}
        _xnorm = str(params.cc.cc_normalisation).upper() in ("NO", "POW", "FALSE", "")
        _running = (params.cc.stack_method == "linear" and not params.cc.keep_all)
        _index_cache = {}
        pairs_set = set(pairs)
        # windows of exactly corr_duration * fs samples (a window ending at
        # t0 + corr_duration had one sample more than the data period, and
        # the last window of the day was lost for every station without the
        # next day's 00:00:00 sample; traces of unequal length are dropped)
        # flow: ? each corr_duration window (overlap), on a grid from 00:00
        for win_t0, tmp in day_windows(stream, goal_day, params.cc.corr_duration,
                                       params.cc.overlap, dt, with_start=True):
            logger.log(_log.TRACE, "Processing %s - %s", tmp[0].stats.starttime,
                                                 tmp[0].stats.endtime)
            # the slice's traces are views on the day: read-only below (the
            # window is copied once into ``data``)
            tmp = tmp.sort()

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
            # a window with less than WINDOW_MIN_COVERAGE of its samples
            # (data starting or ending inside it) is skipped: it would count
            # as a full window in the daily stack
            if base < WINDOW_MIN_COVERAGE * _full_n:
                logger.log(_log.TRACE, "Window %s: %i of %i samples, skipped",
                           win_t0, base, _full_n)
                continue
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
            # one copy of the window (dtype of the preprocessed data, as
            # obspy's demean kept it), demeaned (obspy's detrend logged
            # every call into the trace history: 10 s per 1,500 windows)
            data = np.array([tr.data for tr in tmp])
            data -= data.mean(axis=1, keepdims=True)
            # a constant (dead) trace has no signal: whitening it would turn
            # it into a flat spectrum, and its energy is 0 (POW normalisation)
            live = data.any(axis=1)
            if not live.all():
                for tr in [tr for tr, ok in zip(tmp, live) if not ok]:
                    logger.debug("%s is constant in this window, removing it" % tr.id)
                    tmp.remove(tr)
                data = data[live]
            if len(tmp) == 0:
                continue

            # Width of the cos² taper on each side of the whitening band:
            # 10 % of the band width (set per filter below). It used to be
            # max(50, nfft // 200) bins, i.e. sampling_rate / 200 Hz: 0.1 Hz
            # at 20 Hz but 0.5 Hz at 100 Hz, wider than a 0.1-1 Hz band.

            names = [tr.id.split(".") for tr in tmp]

            # flow: Normalise in time (time_norm_before_whiten), taper, FFT
            _before = params.cc.time_norm_before_whiten
            data = winsorizing(data, _before, params, ramn_s=ramn_seconds(
                params, params.preprocess.preprocess_highpass)
                if _before == -2 else None)

            # Time-domain cosine taper fraction (config: cc_taper_fraction, default 4%).
            # Applied symmetrically to both ends of each trace before CC.
            taper = _tapers.get(data.shape[1])
            if taper is None:
                wlen = int(params.cc.cc_taper_fraction * data.shape[1])
                taper_sides = scipy.signal.windows.hann(2 * wlen + 1)
                taper = _tapers[data.shape[1]] = np.hstack(
                    (taper_sides[:wlen], np.ones(data.shape[1] - 2 * wlen),
                     taper_sides[len(taper_sides) - wlen:]))
            data *= taper   # broadcast: (n_stations, N) * (N,)
            _ffts = {}      # FFTs of this window, shared by filters / groups
            # index net.sta comps for energy later
            channel_index = {}
            # flow: Spectra for PSD whitening, shared between components (whitening_psd_share)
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
            thistime = (win_t0 + params.cc.corr_duration
                        ).datetime.isoformat(sep=" ")

            # freq_vec depends only on nfft/dt — constant across filters.
            freq_vec = sf.fftfreq(nfft, d=dt)[:nfft // 2]

            # flow: ? each filter
            for filter_name, filter in filters:
                # flow: List the pairs: between stations (CC), cross-component (SC), auto (AC)
                _key = (tuple(map(tuple, names)), filter_name)
                if _key not in _index_cache:
                    _index_cache.clear()        # channel set changed (gap)
                if _key not in _index_cache:
                    _index_cache[_key] = _pair_indexes(names, pairs_set, params, filter)
                (cc_index, single_station_pair_index_ac,
                 single_station_pair_index_sc) = _index_cache[_key]

                filterlow = float(filter.freqmin)
                filterhigh = float(filter.freqmax)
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

                # Pair groups: autocorrelations are never whitened
                # (|X|=1 makes X·X* flat: dv/v = 0 by construction);
                # whitening = C whitens only the pairs of different components.
                _w = params.cc.whitening
                if _w == "C":
                    groups = [
                        ([p for p in cc_index if p[0][-2] != p[0][-1]], params.cc.cc_type, True),
                        ([p for p in cc_index if p[0][-2] == p[0][-1]], params.cc.cc_type, False)]
                else:
                    groups = [(cc_index, params.cc.cc_type, _w != "N")]
                groups += [
                    (single_station_pair_index_ac, params.cc.cc_type_single_station_AC, False),
                    (single_station_pair_index_sc, params.cc.cc_type_single_station_SC, _w != "N")]
                band = (low, high, p1, p2, psds_f)
                # flow: ? each group of pairs (CC by whitening; AC, never whitened; SC)
                for index, cc_type, do_whiten in groups:
                    if not len(index):
                        continue
                    _ramn_s = (ramn_seconds(params, filterlow)
                               if params.cc.time_norm_after_whiten == -2 else None)
                    # flow: ? linear CC with NO/POW normalisation (no keep_all)?
                    if _running and cc_type == "CC" and _xnorm:
                        # flow: Sum the cross-spectra of the day (one inverse FFT per pair at the end)
                        cross, b0 = _correlate(_data_raw, _data_bp, index, cc_type,
                                               do_whiten, params, dt, nfft, band,
                                               ffts=_ffts, fkey=filter_name,
                                               ramn_s=_ramn_s, as_cross=True)
                        bad = np.isnan(cross).any(axis=1)
                        for k, item in enumerate(index):
                            ccfid = item[0].replace("_", "+") + "+" + filter_name + "+" + thisdate
                            if bad[k]:
                                continue
                            # a shorter window (gap, end of data) has another
                            # nfft: its cross-spectra are summed apart
                            key = (ccfid, nfft)
                            a = accx.get(key)
                            if a is None:
                                accx[key] = [cross[k].copy(), 1, b0, nfft]
                            else:
                                a[0] += cross[k]
                                a[1] += 1
                        del cross
                        continue
                    # flow: Correlate: CC (whiten, clip, band-limit, myCorr2) or PCC (pcc_xcorr)
                    corr = _correlate(_data_raw, _data_bp, index, cc_type,
                                      do_whiten, params, dt, nfft, band,
                                      ffts=_ffts, fkey=filter_name,
                                      ramn_s=_ramn_s)
                    for key, ccf in corr.items():
                        ccfid = key.replace("_", "+") + "+" + filter_name + "+" + thisdate
                        if _running:
                            # linear daily stack without keep_all: running
                            # sum (windows with NaN skipped, as stack())
                            if np.isnan(ccf).any():
                                acc.setdefault(ccfid, None)
                                continue
                            a = acc.get(ccfid)
                            if a is None:
                                acc[ccfid] = [ccf.astype(np.float64), 1]
                            else:
                                a[0] += ccf
                                a[1] += 1
                        else:
                            allcorr.setdefault(ccfid, {})[thistime] = ccf
                    del corr
                del _data_raw, _data_bp
            del psds

        _tiles = (str(params.cc.get("output_layout", "pair")).lower() == "tile")
        _blocks = int(params.cc.get("tile_blocks", 16))
        daily_out = {}   # tile layout: {(filter, comp): {pair: daily ccf}}
        # flow: ? keep_all?
        if params.cc.keep_all and _tiles:
            # flow: Write every window's CCF, one file per tile
            win_out = {}
            for ccfid, windows in allcorr.items():
                station1, station2, components, filterid, date = ccfid.split('+')
                win_out.setdefault((filterid, components), {})[f"{station1}_{station2}"] = windows
            _write_tiles(params, lineage_names, goal_day, t_axis, win_out,
                         _blocks, windows=True)
            del win_out
        elif params.cc.keep_all:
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

        # flow: ? keep_days? (linear: running means)
        if params.cc.keep_days and _running:
            # summed cross-spectra -> CCFs, one inverse FFT per pair
            maxlag_s = np.round(params.cc.maxlag / dt)
            groups_x = {}
            for key, a in accx.items():
                groups_x.setdefault((a[2], a[3], a[0].size), []).append(key)
            for (b0, nfft_x, _nb), ids_x in groups_x.items():
                for c0 in range(0, len(ids_x), 1024):
                    chunk = ids_x[c0:c0 + 1024]
                    n_x = [accx[c][1] for c in chunk]
                    mean_x = np.array([accx[c][0] / accx[c][1] for c in chunk])
                    for c in chunk:
                        accx[c] = None
                    ccfs = ccf_from_cross(mean_x, b0, nfft_x, maxlag_s)
                    del mean_x
                    # windows of different lengths: mean of the CCFs,
                    # weighted by their number of windows
                    for (c, _nf), n, ccf in zip(chunk, n_x, ccfs):
                        prev = acc.get(c)
                        if prev is None:
                            acc[c] = [ccf * n, n]
                        else:
                            prev[0] = prev[0] + ccf * n
                            prev[1] += n
                    del ccfs
            for ccfid, a in acc.items():
                if a is None:
                    logger.debug("No data to stack.")
                    continue
                station1, station2, components, filter_name, date = ccfid.split('+')
                if _tiles:
                    daily_out.setdefault((filter_name, components), {})[
                        f"{station1}_{station2}"] = (a[0] / a[1]).astype(np.float32)
                    continue
                save_daily_ccf(
                    root=params.global_.output_folder,
                    lineage=lineage_names,
                    step_name=filter_name,
                    station1=station1,
                    station2=station2,
                    components=components,
                    date=goal_day,
                    corr=(a[0] / a[1]).astype(np.float32),
                    taxis=t_axis,
                )
        # pws, tfpws, or keep_all
        elif params.cc.keep_days:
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
                if _tiles:
                    daily_out.setdefault((filter_name, components), {})[
                        f"{station1}_{station2}"] = corr
                    continue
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

        # flow: ? tile layout?
        if daily_out:
            # flow: Write the daily CCFs, one file per tile
            _write_tiles(params, lineage_names, goal_day, t_axis, daily_out, _blocks)
        del daily_out

        # THIS SHOULD BE IN THE API
        # flow: Mark Done, create the stack jobs
        finish_batch(db, batch)

        logger.debug("Job Finished. It took %.2f seconds (preprocess: %.2f s & "
                     "process %.2f s)" % ((time.time() - jt),
                                          start_processing - jt,
                                          time.time() - start_processing))
        del stream, allcorr, acc, accx
    _log.end(logger, 'cc')
