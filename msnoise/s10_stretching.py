r""".. _step_stretching:

Stretching: dv/v from the dilation of the coda
==============================================

Finds, for each moving stack, the uniform dilation of the reference :term:`coda` that
best matches the stack (:footcite:t:`LobkisWeaver2003`;
:footcite:t:`SensSchoenfelder2006`). One dv/v, a correlation coefficient and
an error per stack and pair, no separate dt/t step.

Use it when the coherence is low or the waveforms change shape: it is more
stable than the doublet (MWCS) method (:footcite:t:`Hadziioannou2009`;
comparison of the three methods in :footcite:t:`Yuan2021`). Alternatives:
:mod:`MWCS <msnoise.s05_compute_mwcs>`, :mod:`wavelet coherence
<msnoise.s08_compute_wct>`.

Run
---

.. code-block:: sh

    msnoise cc dtt compute_stretching    # msnoise -t 4 ...: 4 workers

Parameters
----------

.. msnoise-params:: stretching

Also used: :confval:`stack.mov_stack`, :confval:`refstack.ref_begin`,
:confval:`refstack.ref_end`, :confval:`cc.maxlag`,
:confval:`cc.components_to_compute`.

Outputs
-------

One NetCDF per pair, component and moving stack::

    <output_folder>/<lineage>/stretching_N/_output/<mov_stack>/<comp>/<sta1>_<sta2>.nc

Variable ``STR`` with dimensions ``(times, keys)``, keys ``Delta`` (best
stretch factor; ``Delta − 1`` = dv/v, fraction), ``Coeff`` (correlation at
the best stretch) and ``Error`` (dv/v units, see below). With a rolling
reference the first stacks (no reference yet) are not written.

In Python, with ``r`` an :ref:`MSNoiseResult <msnoise_result>`:

.. code-block:: python

    ds = r.get_stretching(pair="BE.UCC.00:BE.MEM.00", components="ZZ",
                          mov_stack=("1D", "1D"))

Check
-----

- ``msnoise cc dtt dvv plot stretching_dvv`` after the
  :ref:`aggregate step <step_dvv>` (:mod:`msnoise.plots.stretching_dvv`).
- Benchmark on a known dv/v: :doc:`/notebooks/nb_unit_06_stretching`.

.. figure:: /.static/benchmarks/unit_06_stretching.png
   :width: 100%
   :alt: Left: reference and current CCF, zero outside the coda window.
         Right: correlation against trial dv/v, a broad peak near 0.2 %.

   What the benchmark shows (Benchmark 06): reference and current CCF after the
   coda mask (left), and their correlation against the trial dv/v (right).
   Truth +0.2 %; measured +0.190 ± 0.030 %, ``Coeff`` 0.972. The peak is about
   1 % wide: a resolution of the grid search, not the uncertainty.

How it works
------------

.. msnoise-flow:: msnoise.s10_stretching.main
   :caption: The worker, drawn from the ``# flow:`` comments in the code
      (:mod:`msnoise.core.flowchart`).

The reference is resampled on dilated time axes,

.. math::

    s_\varepsilon(\tau) = s_\text{ref}\!\left(\frac{\tau}{1+\varepsilon}\right),

for :confval:`stretching.stretching_nsteps` values of :math:`\varepsilon` in
:math:`\pm` :confval:`stretching.stretching_max`
(:func:`~msnoise.s10_stretching.stretch_mat_creation`). In the lag window (start
:confval:`stretching.stretching_minlag`, after the direct wave when
:confval:`stretching.stretching_lag` is ``dynamic``; single-station pairs
start at :confval:`stretching.stretching_ac_minlag`; width
:confval:`stretching.stretching_width`; sides
:confval:`stretching.stretching_sides`), each stretched reference is
correlated with the stack:

.. math::

    CC(\varepsilon) = \frac{\int s_\text{cur}(\tau)\, s_\varepsilon(\tau)\, d\tau}
        {\sqrt{\int s_\text{cur}^2\, d\tau \int s_\varepsilon^2\, d\tau}}

The best :math:`\varepsilon` is kept and stored so that ``Delta − 1`` is the
signed dv/v (kernel :func:`~msnoise.s10_stretching.stretching_measure`).

**Error.** ``Error`` is the standard error of :math:`\varepsilon` (dv/v
units, fraction), from the correlation coefficient :math:`X` (``Coeff``),
the band of the CCFs (:confval:`filter.freqmin`–:confval:`filter.freqmax`)
and the lag window (:footcite:t:`Weaver2011`, eq. 20):

.. math::

    \sigma_\varepsilon = \frac{\sqrt{1 - X^2}}{2X}
        \sqrt{\frac{6\sqrt{\pi/2}\; T}{\omega_c^2\, I}}, \qquad
    I = 3 \int_\text{window} t^2\, \frac{e(t)}{\bar e}\, dt,

with :math:`\omega_c` the central angular frequency, :math:`T` the inverse
of the bandwidth and :math:`e(t)` the energy envelope of the reference
(:math:`\bar e` its mean in the window). For a single window
:math:`[t_1, t_2]` of constant energy :math:`I = t_2^3 - t_1^3`, Weaver's
formula; the envelope weighting accounts for a decaying coda and the sum for
the two sides (:func:`~msnoise.s10_stretching.weaver_error`). The error
falls with a later, longer window, a higher frequency and a higher
correlation. On synthetic coda the reported error is 0.8–1.7 times the
actual scatter (about 1.2: slightly conservative). It is the weight of each
pair in :confval:`stretching_dvv.dvv_weighted_mean`.

On synthetic codas (dv/v 0.1 %, 0.1–8 Hz, SNR 0.5–5, the same noise for
+dv/v and −dv/v) stretching recovered 1.00 of the dv/v, also with a noisy
reference (SNR 2–10). The error includes the reference noise, but that
noise shifts the whole dv/v curve of the pair (:ref:`step_refstack`,
*Noise in the reference*).

Before 2.0, ``Error`` was the half-width at half-maximum of the
:math:`CC(\varepsilon)` peak: a resolution of the grid search, 10–300 times
the scatter, not an uncertainty.

**Sign and physics.** A velocity decrease delays the coda in proportion to
lag (:math:`\delta t / t = -dv/v`): the current CCF is a dilated reference.
The stretch factor is reported so that ``Delta - 1`` is the signed dv/v.
Stretching assumes the same relative change at every lag of the window; it
is robust to decorrelation (shape changes) but biased if the frequency
content of the noise changes between reference and current. Whitening
(:confval:`stretching.stretching_whiten`) reduces that bias.

With :confval:`stretching.stretching_whiten` the stack and reference are first
divided by their smoothed amplitude spectra (:ref:`whitening_dvv`).

.. footbibliography::
"""

from .core.db import connect, get_logger
from .core.stations import get_interstation_distance, get_station
from .core.workflow import (resilient_worker, compute_rolling_ref, drop_rows_without_ref, extend_days, labels_for_days, get_next_lineage_batch, get_t_axis, is_next_job_for_step, massive_update_job, propagate_downstream, refstack_is_rolling)
from .core.io import xr_get_ccf, xr_get_ref, xr_save_stretching
from .core.compute import coda_lag_start, lag_sides
from .core.signal import whiten_ccf
from .core.rotation import components_with_rotated, is_rotated_only

import sys
import time

import numpy as np
import xarray as xr
from scipy.ndimage import map_coordinates


def _hwhm_errors(corr_coeffs):
    """Sub-sample HWHM error estimate for the stretching correlation curve.

    Replaces ``scipy.optimize.curve_fit`` Gaussian fitting (~600x faster,
    6x more accurate on benchmarks).  For each day:

    1. Shift the correlation curve to all-positive values.
    2. Walk left and right from the peak to find the integer half-max bracket.
    3. Linear interpolation within each bracket gives sub-sample crossing positions.
    4. HWHM = (right_crossing - left_crossing) / 2.

    The result is in stretch-index units (same as the original curve_fit error).
    Convert to dv/v: ``hwhm * 2 * str_range / (nstr - 1)``.

    :param corr_coeffs: 2-D array ``(nstr, n_days)`` — correlation coefficients
        of each stretched reference against each current CCF.
    :returns: 1-D array ``(n_days,)`` of HWHM estimates; ``np.nan`` where the
        peak touches the array boundary or the curve is flat.
    """
    nstr, n_days = corr_coeffs.shape
    allerrs = np.empty(n_days)
    for day_idx in range(n_days):
        c = corr_coeffs[:, day_idx]
        c_pos = c - c.min()            # shift to all-positive
        peak = int(np.argmax(c_pos))
        if c_pos[peak] == 0.0 or peak == 0 or peak == nstr - 1:
            allerrs[day_idx] = np.nan
            continue
        half = c_pos[peak] * 0.5
        # Walk left to find the bracket [left, left+1] that straddles half
        left = peak
        while left > 0 and c_pos[left] > half:
            left -= 1
        if c_pos[left] > half:
            # Walk hit index 0 without ever dropping to half-max: the curve
            # does not decay inside the search range, so interpolating here
            # would extrapolate to a negative index and fabricate a width.
            allerrs[day_idx] = np.nan
            continue
        # Sub-sample left crossing via linear interpolation
        denom_l = c_pos[left + 1] - c_pos[left]
        left_sub = left + (half - c_pos[left]) / denom_l if denom_l != 0.0 else left
        # Walk right to find the bracket [right-1, right] that straddles half
        right = peak
        while right < nstr - 1 and c_pos[right] > half:
            right += 1
        if c_pos[right] > half:
            allerrs[day_idx] = np.nan
            continue
        # Sub-sample right crossing via linear interpolation
        denom_r = c_pos[right - 1] - c_pos[right]
        right_sub = (right - 1 + (c_pos[right - 1] - half) / denom_r
                     if denom_r != 0.0 else right)
        allerrs[day_idx] = (right_sub - left_sub) / 2.0
    return allerrs


def apply_coda_mask(data, mid, minlag, maxlag2, sampling_rate, sides="both"):
    """Zero everything outside the two-sided coda window, in place.

    Keeps only ``minlag <= |lag| <= maxlag2`` on both sides of zero lag.
    The reference and the current CCFs MUST be masked identically, otherwise
    the correlation coefficient is diluted and the z-scoring of the current
    trace is skewed — the negative-lag branch used to zero a single column
    instead of the whole tail, which is exactly what this helper prevents.

    :param data: 1-D ``(n_samples,)`` or 2-D ``(n_days, n_samples)`` array;
        modified in place and also returned.
    :param mid: Index of the zero-lag sample.
    :param minlag: Inner edge of the coda window, in seconds.
    :param maxlag2: Outer edge of the coda window, in seconds.
    :param sampling_rate: CCF sampling rate in Hz.
    :param sides: ``"both"``, ``"left"`` (negative lags only) or ``"right"``
        (positive lags only), from ``stretching_sides``.
    :returns: *data*, masked.
    """
    sr   = float(sampling_rate)   # not int(): 12.5 Hz -> 12 shifted the window
    m    = int(round(minlag * sr))
    M    = int(round(maxlag2 * sr))
    # lag index of every sample; keep m <= |k| <= M (mirror-symmetric, both
    # edges included, like the MWCS and WCT windows). Slicing with
    # mid - M < 0 (window past maxlag) used to wrap around and zero the
    # whole trace.
    k    = np.arange(data.shape[-1]) - mid
    keep = (np.abs(k) >= m) & (np.abs(k) <= M)
    sides = str(sides).lower()
    if sides == "left":
        keep &= k < 0
    elif sides == "right":
        keep &= k > 0
    elif sides != "both":
        raise ValueError(f"stretching_sides must be both/left/right, not {sides!r}")
    data[..., ~keep] = 0.0
    return data


def hwhm_to_dvv(hwhm, str_range, nstr):
    """Convert a HWHM from stretch-index units to dv/v units.

    ``_hwhm_errors`` measures the half-width of the correlation peak in
    row indices of the stretch matrix (0 .. ``nstr-1``).  The Delta column is
    a stretch factor and :func:`~msnoise.core.io.aggregate_dvv_pairs` reads
    Error as the uncertainty on ``Delta - 1``, so the two must share a unit.

    :param hwhm: Half-width in stretch-index units (scalar or array).
    :param str_range: ``stretching_max`` — the one-sided stretch range.
    :param nstr: ``stretching_nsteps`` — number of stretch steps.
    :returns: The same value expressed in dv/v units.
    """
    return hwhm * (2.0 * float(str_range) / (nstr - 1))


def stretch_mat_creation(refcc, str_range=0.01, nstr=1001, keep=None):
    r"""Matrix of stretched instances of a reference trace.

    Implements the core of the stretching method (:footcite:t:`SensSchoenfelder2006`).

    For each stretch factor :math:`\varepsilon_k` sampled in
    :math:`[-\varepsilon_\text{max}, \varepsilon_\text{max}]`, the dilated
    trace is computed via cubic spline resampling on the compressed/expanded
    time grid:

    .. math::

        s_k[n] = s_\text{ref}\!\left(\frac{n}{1+\varepsilon_k}\right)

    Interpolation is performed with ``scipy.ndimage.map_coordinates`` (cubic
    spline, ``order=3``) in a single vectorised batch over all ``nstr`` rows.

    :type refcc: :class:`~numpy.ndarray`
    :param refcc: 1-D ndarray — the reference trace to stretch.
    :type str_range: float
    :param str_range: Maximum stretch amount (one side).
    :type nstr: int
    :param nstr: Number of stretching steps (total).
    :param keep: Boolean mask of the samples to compute (the coda window,
        :func:`coda_keep`); the others are 0, as :func:`apply_coda_mask`
        would leave them. ``None``: all samples.
    :returns: ``(strrefmat, strvec)`` where ``strrefmat`` is ``(nstr, len(refcc))``
        and ``strvec`` holds the stretch factors.

    .. note::

        ``strvec`` is deliberately **reversed** relative to the time grid used
        to build the rows: row *k* resamples on ``samples_idx / strvec[-1-k]``
        while the caller reports ``strvec[k]``.  Since ``strvec`` is symmetric
        about 1, that is equivalent to reporting ``2 - eps_k``, which turns
        the best-matching dilation ``eps = 1 - dv/v`` into a reported value of
        ``1 + dv/v``.  This is what makes ``Delta - 1`` a correctly signed
        dv/v downstream: verified numerically to give exactly -0.010, -0.003,
        0.000, +0.003 and +0.010 for those true dv/v values.  Do not "tidy"
        the reversal away without also flipping the sign in
        :func:`~msnoise.core.io.aggregate_dvv_pairs`.
    """
    n = len(refcc)
    samples_idx = np.arange(n) - n // 2
    strvec = 1 + np.linspace(-str_range, str_range, nstr)
    idx = np.arange(n) if keep is None else np.flatnonzero(keep)
    # Build all (nstr, n_kept) time-index rows at once — no Python loop
    str_timemat = samples_idx[None, idx] / strvec[::-1, None]   # (nstr, n_kept)
    # Single batch map_coordinates call replaces the per-row loop
    rows = (str_timemat + n // 2).ravel()
    cols = np.zeros(rows.size)
    vals = map_coordinates(
        refcc.reshape(n, 1), [rows, cols], order=3
    ).reshape(nstr, idx.size)
    if keep is None:
        return vals, strvec
    strrefmat = np.zeros((nstr, n), dtype=vals.dtype)
    strrefmat[:, idx] = vals
    return strrefmat, strvec


def coda_keep(n, mid, minlag, maxlag2, sampling_rate, sides="both"):
    """Boolean mask of the samples :func:`apply_coda_mask` keeps."""
    return apply_coda_mask(np.ones(n), mid, minlag, maxlag2, sampling_rate,
                           sides=sides) != 0

def weaver_error(coeff, ref_masked, sampling_rate, band, mid=None):
    r"""Standard error of a stretching dv/v (:footcite:t:`Weaver2011`, eq. 20).

    .. math::

        \sigma_\varepsilon = \frac{\sqrt{1 - X^2}}{2X}
            \sqrt{\frac{6\sqrt{\pi/2}\; T}{\omega_c^2\, I}}, \qquad
        I = 3 \int_\text{window} t^2\, \frac{e(t)}{\bar e}\, dt,

    with :math:`X` the correlation coefficient, :math:`\omega_c = \pi(f_1 +
    f_2)` and :math:`T = 1/(f_2 - f_1)` for the band :math:`[f_1, f_2]`.
    For one window :math:`[t_1, t_2]` of constant energy,
    :math:`I = t_2^3 - t_1^3` (Weaver's formula). Here :math:`I` sums both
    sides of the lag window and weights each lag by the energy envelope
    :math:`e(t)` of the reference (squared trace smoothed over one period of
    :math:`f_1`, :math:`\bar e` its mean in the window): late lags, where a
    decaying coda holds little energy, carry little information. Monte Carlo
    (synthetic coda, 0.1–4 Hz, SNR 0.5–10, windows 30–80 s, one or both
    sides): reported / actual scatter 0.8–1.7, about 1.2 for a flat band;
    without the envelope weighting the error was 2× too small on long
    windows.

    :param coeff: correlation coefficient(s) :math:`X` (``Coeff``).
    :param ref_masked: the reference, masked to the lag window (zeros
        outside, :func:`apply_coda_mask`).
    :param sampling_rate: Hz.
    :param band: ``(f1, f2)`` (Hz): the band of the CCFs (filter band).
    :param mid: index of zero lag (default ``len(ref_masked) // 2``).
    :returns: error(s) in dv/v units (fraction), NaN where :math:`X \le 0`.
    """
    from scipy.ndimage import uniform_filter1d
    ref = np.asarray(ref_masked, dtype=float)
    f1, f2 = float(band[0]), float(band[1])
    mid = ref.size // 2 if mid is None else int(mid)
    sel = ref != 0
    X = np.asarray(coeff, dtype=float)
    if not sel.any() or f2 <= f1 or f1 <= 0:
        return np.full(X.shape, np.nan)
    sr = float(sampling_rate)
    e = uniform_filter1d(ref ** 2, max(1, int(round(sr / f1))))
    w = e[sel] / e[sel].mean()
    t = (np.flatnonzero(sel) - mid) / sr
    integral = 3.0 * np.sum(t ** 2 * w) / sr
    wc = np.pi * (f1 + f2)
    T = 1.0 / (f2 - f1)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = (np.sqrt(np.clip(1 - X ** 2, 0, None)) / (2 * X)
               * np.sqrt(6 * np.sqrt(np.pi / 2) * T / (wc ** 2 * integral)))
    return np.where(X > 0, out, np.nan)


def stretching_measure(ref_stretched, deltas, current, str_range, nstr,
                       band=None, sampling_rate=None):
    """dv/v of each current trace against a matrix of stretched references.

    The kernel of the stretching step: normalise each stretched reference and
    each current trace (zero mean, unit variance), correlate them, keep the
    best stretch per trace, and estimate the error: with *band* and
    *sampling_rate*, the standard error of :func:`weaver_error` (the step
    does this); without, the half width of the correlation peak
    (``_hwhm_errors``, converted by ``hwhm_to_dvv``: a resolution, 10–300×
    the actual scatter). Both inputs must already be masked to the coda
    window (``apply_coda_mask``).

    :param ref_stretched: ``(nstr, n)`` from :func:`stretch_mat_creation`.
    :param deltas: ``(nstr,)`` stretch factors from the same call.
    :param current: ``(n,)`` or ``(n_traces, n)``.
    :param band: ``(f1, f2)`` Hz, band of the CCFs, for the error.
    :param sampling_rate: Hz, for the error.
    :returns: ``(delta, coeff, error, corr)``: best stretch factor
        (``delta - 1`` = dv/v, fraction), its correlation coefficient, the
        error (dv/v units), per trace; and the ``(nstr, n_traces)``
        correlation matrix. A maximum on the first or last stretch (edge of
        the search: dv/v beyond ``str_range``, or a peak wider than it) gives
        NaN delta and error.
    """
    cur = np.atleast_2d(np.asarray(current, dtype=float))
    c_std = cur.std(axis=1, keepdims=True)
    c_std = np.where(c_std != 0, c_std, 1.0)
    cur_n = (cur - cur.mean(axis=1, keepdims=True)) / c_std
    r_std = ref_stretched.std(axis=1, keepdims=True)
    r_std = np.where(r_std != 0, r_std, 1.0)
    ref_n = (ref_stretched - ref_stretched.mean(axis=1, keepdims=True)) / r_std
    # On Windows, the multi-threaded OpenBLAS of conda-forge (0.3.34,
    # pthreads) crashed here intermittently with an access violation in CI
    # (Python 3.13 and 3.14). einsum does the same sum without BLAS: same
    # result, about 6x slower on a year of stacks (well under a second).
    if sys.platform == "win32":
        corr = np.einsum("ij,kj->ik", ref_n, cur_n) / ref_stretched.shape[1]
    else:
        corr = ref_n @ cur_n.T / ref_stretched.shape[1]
    best = np.argmax(corr, axis=0)
    coeff = corr[best, np.arange(cur.shape[0])]
    if band is not None and sampling_rate is not None:
        ref0 = ref_stretched[int(np.argmin(np.abs(np.asarray(deltas) - 1.0)))]
        err = weaver_error(coeff, ref0, sampling_rate, band)
    else:
        err = hwhm_to_dvv(_hwhm_errors(corr), str_range, nstr)
    delta = np.asarray(deltas, dtype=float)[best]
    # a maximum on the first or last stretch is the edge of the search, not
    # a peak: the dv/v is beyond ±str_range or the peak is unresolved (wider
    # than the range). Not a measurement: NaN.
    edge = (best == 0) | (best == len(deltas) - 1)
    if edge.any():
        delta = np.where(edge, np.nan, delta)
        err = np.where(edge, np.nan, np.asarray(err, dtype=float))
    return delta, coeff, err, corr


@resilient_worker
def main(loglevel="INFO"):
    """Worker of ``msnoise cc dtt compute_stretching``: finds, for each moving stack, the stretching factor that best matches the reference in the coda windows; writes dv/v, its error and the correlation coefficient.

    Runs until no job of the category is To do. Wrapped by
    :func:`~msnoise.core.workflow.resilient_worker`: a batch that raises is
    marked Failed and the worker continues.
    """
    logger = get_logger('msnoise.stretching', loglevel, with_pid=True)
    logger.info('*** Starting: Compute Stretching ***')

    db = connect()
    time.sleep(np.random.random() * 5)

    # flow: ? next batch To do (one pair, a set of days)
    while is_next_job_for_step(db, step_category="stretching"):
        logger.debug("Getting the next batch")
        # flow: Claim the batch, mark it In progress
        batch = get_next_lineage_batch(db, step_category="stretching", group_by="pair_lineage", loglevel=loglevel)
        if batch is None:
            time.sleep(np.random.random())
            continue

        jobs = batch["jobs"]
        pair = batch["pair"]
        days = batch["days"]
        params = batch["params"]
        lineage_names = batch["lineage_names_upstream"]
        lineage_names_ref = batch["lineage_names_ref"]
        lineage_names_mov = batch["lineage_names_mov"]
        lineage_str = batch["lineage_str"]
        step = batch["step"]
        missing_ref = False

        taxis = get_t_axis(params)

        logger.info(f"New Stretching Job: pair={pair} n_days={len(days)} lineage={lineage_str}")

        root = params.global_.output_folder
        mov_stacks = params.stack.mov_stack
        goal_sampling_rate = params.cc.cc_sampling_rate

        netsta1, netsta2 = pair.split(':')
        station1, station2 = pair.split(":")
        # Respect filter CC/SC/AC flags — skip pair types never computed
        if station1 == station2:
            if not (params.filter.SC or params.filter.AC):
                continue
            components_to_compute = components_with_rotated(params, params.cc.components_to_compute_single_station)
        else:
            if not params.filter.CC:
                continue
            components_to_compute = components_with_rotated(params, params.cc.components_to_compute)
        
        # flow: ? each component
        for components in components_to_compute:
            # Skip component types not enabled in filter config
            if station1 == station2:
                _is_ac = len(components) >= 2 and components[0] == components[-1]
                if _is_ac and not params.filter.AC:
                    continue
                if not _is_ac and not params.filter.SC:
                    continue
            station1, station2 = pair.split(":")
            rolling_mode = refstack_is_rolling(params)

            # ── Lag window parameters (same for Mode A and Mode B) ───────────
            dist = 0.0
            # flow: Lag window: stretching_minlag (after the direct wave if dynamic), width stretching_width
            if (params.stretching.stretching_lag == "dynamic"
                    and station1 != station2):
                SS1 = station1.split(".")
                SS2 = station2.split(".")
                SS1 = get_station(db, SS1[0], SS1[1])
                SS2 = get_station(db, SS2[0], SS2[1])
                dist = get_interstation_distance(SS1, SS2, SS1.coordinates)
            # dynamic: stretching_minlag after the direct wave
            minlag = coda_lag_start(params.stretching.stretching_lag,
                                    params.stretching.stretching_minlag,
                                    params.stretching.stretching_v, dist,
                                    single=station1 == station2,
                                    ac_minlag=params.stretching.stretching_ac_minlag)
            maxlag2 = minlag + params.stretching.stretching_width
            mid = int(round(params.cc.cc_sampling_rate * params.cc.maxlag))
            str_range = params.stretching.stretching_max
            sides = params.stretching.stretching_sides  # per component below
            # whitening (stretching_whiten) in the filter band; single-station
            # pairs: mute the lags before the window (zero-lag peak)
            _whiten = (dict(taxis=taxis, fs=params.cc.cc_sampling_rate,
                            freqmin=params.filter.freqmin,
                            freqmax=params.filter.freqmax,
                            smooth=params.stretching.stretching_whiten_smooth,
                            mute=minlag if station1 == station2 else None)
                       if params.stretching.stretching_whiten else None)
            nstr = params.stretching.stretching_nsteps
            # band of the CCFs, for the error (weaver_error)
            _band = (params.filter.freqmin, params.filter.freqmax)

            # flow: ? fixed reference?
            if not rolling_mode:
                # ── Mode A: load fixed REF from disk (skip if no refstack) ───
                # flow: Read the REF
                if lineage_names_ref is None:
                    ref = None
                else:
                    try:
                        ref = xr_get_ref(root, lineage_names_ref,
                                         station1, station2, components, taxis)
                        ref = ref.values.copy()
                    except FileNotFoundError as fullpath:
                        if is_rotated_only(params, components):
                            logger.warning("%s:%s %s: no rotated reference (run "
                                           "'msnoise cc rotate'; it needs the full "
                                           "Z/E/N tensor of the pair); skipped."
                                           % (station1, station2, components))
                            continue
                        logger.error("No reference stack %s: run 'msnoise cc "
                                     "stack_refstack' (after 'msnoise cc stack') "
                                     "before stretching; these jobs are marked "
                                     "Failed." % fullpath)
                        missing_ref = True
                        continue

                # Stretch the FULL reference, then keep the lag window on
                # every stretched row (as on the current CCFs).  Masking
                # first stretched the window edges too and pulled dv/v
                # towards 0 (about 40 % of the true value recovered).
                # flow: Whiten it if stretching_whiten; stretch it stretching_nsteps times within ±stretching_max; keep the lag window
                if _whiten is not None:
                    ref = whiten_ccf(ref, **_whiten)
                ref_stretched, deltas = stretch_mat_creation(ref, str_range=str_range, nstr=nstr)
                apply_coda_mask(ref_stretched, mid, minlag, maxlag2,
                                goal_sampling_rate, sides=lag_sides(sides, station1, station2, components))

            # flow: ? each moving stack
            for mov_stack in mov_stacks:
                # flow: Read the stacks of the batch's days; keep the lag window (whitened if stretching_whiten)
                try:
                    data = xr_get_ccf(root, lineage_names_mov,
                                      station1, station2, components, mov_stack, taxis)
                except FileNotFoundError as fullpath:
                    if is_rotated_only(params, components):
                        logger.warning("%s:%s %s %s: no rotated stack (run 'msnoise cc rotate' for this moving stack); skipped." % (station1, station2, components, mov_stack))
                    else:
                        logger.error("FILE DOES NOT EXIST: %s, skipping" % fullpath)
                    continue
                logger.debug("Processing %s:%s m%s %s" % (station1, station2, mov_stack, components))

                # Drop all-NaN time steps; the rolling reference (Mode B) is
                # computed on the FULL series before keeping this batch's days
                data = data.dropna('times', how='all')
                _keep = labels_for_days(data.times.values, days, mov_stack)
                ref_rolling_full = (compute_rolling_ref(
                    data, params.refstack.ref_begin, params.refstack.ref_end)[_keep]
                    if rolling_mode else None)
                data = data.isel(times=_keep)
                if rolling_mode:
                    data, ref_rolling_full = drop_rows_without_ref(
                        data, ref_rolling_full, f"{station1}:{station2} {components}")

                if not data.sizes['times']:
                    continue

                # Materialise to numpy (whitened if stretching_whiten), then
                # apply zero-lag windowing in-place
                data_values = data.values.copy()
                if _whiten is not None:
                    data_values = whiten_ccf(data_values, **_whiten)
                    if rolling_mode:
                        ref_rolling_full = whiten_ccf(ref_rolling_full, **_whiten)
                # Same mask as the reference above.  This used to be written
                # out inline and zeroed a SINGLE column instead of the whole
                # negative-lag tail, so the current CCFs kept every sample
                # between -maxlag and -maxlag2 while the reference had zeros
                # there — an asymmetric coda window.
                apply_coda_mask(data_values, mid, minlag, maxlag2,
                                params.cc.cc_sampling_rate, sides=lag_sides(sides, station1, station2, components))
                num_days = data_values.shape[0]

                # flow: ? rolling reference?
                if rolling_mode:
                    # flow: Reference of each stack: mean of earlier stacks (stacks without one are dropped)
                    # ── Mode B: per-row rolling reference ────────────────────
                    # compute_rolling_ref returns shape (n_times, n_samples)
                    ref_rolling = ref_rolling_full

                    # ── Mode B: vectorise masking + normalisation, keep
                    # per-row stretch call (each row has a different rolling ref)

                    alldeltas_list = []
                    allcoefs_list  = []
                    allerrs_list   = []

                    # flow: Stretch each stack's own reference, correlate (stretching_measure)
                    _keep = coda_keep(ref_rolling.shape[1], mid, minlag, maxlag2,
                                      goal_sampling_rate,
                                      sides=lag_sides(sides, station1, station2, components))
                    for i_row in range(num_days):
                        # stretch the full rolling reference, then mask
                        # only the coda window is computed (the rest is
                        # masked anyway): 4-5x faster for a 30-s window
                        ref_str_row, deltas_row = stretch_mat_creation(
                            ref_rolling[i_row], str_range=str_range, nstr=nstr,
                            keep=_keep)
                        apply_coda_mask(ref_str_row, mid, minlag, maxlag2,
                                        goal_sampling_rate, sides=lag_sides(sides, station1, station2, components))
                        d_, c_, e_, _ = stretching_measure(
                            ref_str_row, deltas_row, data_values[i_row],
                            str_range, nstr, band=_band,
                            sampling_rate=goal_sampling_rate)
                        alldeltas_list.append(d_[0])
                        allcoefs_list.append(c_[0])
                        allerrs_list.append(e_[0])

                    alldays   = data.coords["times"].values
                    alldeltas = np.array(alldeltas_list)
                    allcoefs  = np.array(allcoefs_list)
                    allerrs   = np.array(allerrs_list)

                else:
                    # ── Mode A: one matrix product for all traces ─────────
                    alldays = data.coords["times"].values
                    # flow: Correlate each stack with the stretched REF: best stretch, coefficient, error (stretching_measure)
                    alldeltas, allcoefs, allerrs, _ = stretching_measure(
                        ref_stretched, deltas, data_values, str_range, nstr,
                        band=_band, sampling_rate=goal_sampling_rate)

                # errors are in dv/v units (weaver_error in stretching_measure):
                # aggregate_dvv_pairs reads Error as the error on Delta - 1

                # Build xarray Dataset directly — no DataFrame round-trip
                ds_out = xr.Dataset(
                    {
                        "STR": xr.DataArray(
                            np.column_stack([alldeltas, allcoefs, allerrs]),
                            dims=["times", "keys"],
                            coords={
                                "times": alldays,
                                "keys":  ["Delta", "Coeff", "Error"],
                            },
                        )
                    }
                )
                # flow: Write Delta, Coeff, Error
                xr_save_stretching(
                    root, lineage_names, step.step_name,
                    station1, station2, components, mov_stack, ds_out,
                )
                del data_values, ds_out  # free materialised CCF + output Dataset

        # flow: ? fixed REF missing?
        if missing_ref:
            # flow: Mark the batch Failed
            massive_update_job(db, jobs, "F")
            continue
        # flow: Mark Done, create the dv/v aggregate jobs
        massive_update_job(db, jobs, "D")
        if not batch["params"].global_.hpc:
            propagate_downstream(db, batch)
   #        for job in jobs:
     #           update_job(db, job.day, job.pair, 'DTT', 'T')
    logger.info('*** Finished: Compute Stretching ***')
