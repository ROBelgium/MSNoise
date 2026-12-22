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

    msnoise cc dtt compute-stretching    # msnoise -t 4 ...: 4 workers

Parameters
----------

.. msnoise-params:: stretching

Also used: :confval:`stack.mov_stack`, :confval:`refstack.ref_begin`,
:confval:`refstack.ref_end`, :confval:`cc.maxlag`,
:confval:`cc.components_to_compute`.

**Rerun after a change of these parameters:** ``msnoise reset stretching -a -d``, then ``msnoise utils run-workflow`` (:ref:`reprocess_data`).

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

- ``msnoise cc dtt dvv plot stretching-dvv`` after the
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
      (:ref:`flow_charts`).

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
A best :math:`\varepsilon` on the first or last value tested is not a
measurement (dv/v beyond the range, or a peak wider than it): ``Delta`` and
``Error`` are NaN, and a pair with more than 10 % of such days logs a
warning. Large changes need a larger
:confval:`stretching.stretching_max`: at Axial Seamount (2015 eruption,
1–2 Hz) dv/v reached +6 %, all NaN with the default 2 %.

**Error.** ``Error`` is the standard error of :math:`\varepsilon` (dv/v
units, fraction). A small noise :math:`n(t)` on the stack moves the best
stretch by

.. math::

    \delta\varepsilon = \frac{\sum h\,n}{X \sum h^2}, \qquad
    \sigma_\varepsilon^2 = \frac{\sum_f |H(f)|^2\, S_n(f)}{X^2 \left(\sum h^2\right)^2},

with :math:`h(t) = \partial\,\mathrm{ref}/\partial\varepsilon` in the lag
window (its part along the reference removed: an amplitude change is not a
stretch), :math:`X` the ``Coeff``, reference and stack normalised.
:math:`S_n` is the power spectrum of what the best stretch leaves,
:math:`\mathrm{cur} - X\,\mathrm{ref}`: the noise needs no assumed spectrum
(:func:`~msnoise.s10_stretching.stretching_error`). The error falls with a
later, longer window, a higher frequency and a higher correlation, as in
:footcite:t:`Weaver2011`, whose eq. 20 supposes a flat spectrum over the
filter band: with a peaked one it gave 0.1–0.4 of the scatter. On synthetic
coda (0.1–1, 0.5–2 and 2–8 Hz, flat and peaked spectra of the coda and of the
noise, SNR 1 and 4, one side or both) the rms error is 0.76–1.35 of the
scatter at 0.1–1 Hz, 0.89–1.09 above (:ref:`methods_errors`). The step of the
grid of :math:`\varepsilon` is included (step/√12: 0.0012 % with the
defaults); it is the floor of the error at high SNR. The noise is
taken as constant over the lag window: if it decays like the coda, with a decay
time half the window or less, the error is 0.55–0.8 of the scatter. It fails,
0.3 of the scatter, when the window holds a few periods and the SNR is 1: the
best stretch then skips cycles; :confval:`stretching_dvv.dvv_quality_min`
leaves out the low ``Coeff``. It is the weight of each pair in
:confval:`stretching_dvv.dvv_weighted_mean`.

``Delta − 1`` is dv/v to first order, like :math:`-dt/t` of MWCS and WCT:
for a true change :math:`x` it is :math:`x/(1+x)`, so
:math:`dv/v = \varepsilon/(1-\varepsilon)` with
:math:`\varepsilon` = ``Delta − 1``. A true 2 % reads 1.96 %, a true 6 %
reads 5.66 %.

On synthetic codas (dv/v 0.1 %, 0.1–8 Hz, SNR 0.5–5, the same noise for
+dv/v and −dv/v) stretching recovered 1.00 of the dv/v, also with a noisy
reference (SNR 2–10). The error includes the reference noise, but that
noise shifts the whole dv/v curve of the pair (:ref:`methods_errors_reference`).

**Sign and physics.** A velocity decrease delays the coda in proportion to
lag (:math:`\delta t / t = -dv/v`): the current CCF is a dilated reference.
The stretch factor is reported so that ``Delta - 1`` is the signed dv/v.
Stretching assumes the same relative change at every lag of the window; it
is robust to decorrelation (shape changes) but biased if the frequency
content of the noise changes between reference and current. Whitening
(:confval:`stretching.stretching_whiten`) reduces that bias.

A clock error shifts the whole CCF, and stretching has no intercept to
absorb it: with one side of the CCF (``stretching_sides`` = left or right) a
0.05 s shift gives a false dv/v of 0.24 %, 0.2 s 0.96 % (lags 10–40 s), with
a ``Coeff`` still near 1. With both sides the two errors cancel (0.02 % at
0.2 s) as long as the shift stays below half a period.

With :confval:`stretching.stretching_whiten` the stack and reference are first
divided by their smoothed amplitude spectra (:ref:`whitening_dvv`).

.. footbibliography::
"""

from .core import log as _log
from .core.db import connect, get_logger
from .core.stations import get_interstation_distance, get_station
from .core.workflow import (resilient_worker, read_fixed_ref, read_batch_stacks, MissingReference, get_t_axis, massive_update_job, refstack_is_rolling, claimed_batches, finish_batch)
from .core.io import xr_save_stretching
from .core.compute import coda_lag_start, lag_sides
from .core.signal import whiten_ccf
from .core.rotation import pair_components

import sys

import numpy as np
import xarray as xr
from scipy.ndimage import map_coordinates


def apply_coda_mask(data, mid, minlag, maxlag2, sampling_rate, sides="both"):
    """Zero everything outside ``minlag <= |lag| <= maxlag2``, in place. The
    reference and the current CCFs must be masked the same way.

    :param data: ``(n_samples,)`` or ``(n_days, n_samples)``; also returned.
    :param mid: index of zero lag.
    :param minlag: inner edge of the window (s).
    :param maxlag2: outer edge of the window (s).
    :param sampling_rate: Hz.
    :param sides: ``"both"``, ``"left"`` or ``"right"`` (``stretching_sides``).
    """
    sr   = float(sampling_rate)   # not int(): 12.5 Hz -> 12 shifted the window
    m    = int(round(minlag * sr))
    M    = int(round(maxlag2 * sr))
    # lag index of every sample; keep m <= |k| <= M (mirror-symmetric, both
    # edges included, like the MWCS and WCT windows); a mask, not a slice,
    # so a window past maxlag cannot wrap around.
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


def stretch_mat_creation(refcc, str_range=0.01, nstr=1001, keep=None):
    r"""Reference stretched by each factor in :math:`1 \pm \varepsilon_\text{max}`.

    Cubic spline; formula on the :mod:`stretching <msnoise.s10_stretching>` page.

    :param refcc: the reference trace.
    :param str_range: :math:`\varepsilon_\text{max}` (one side).
    :param nstr: number of stretch factors (the step passes
        :confval:`stretching.stretching_nsteps`; defaults for direct calls).
    :param keep: mask of the samples to compute (:func:`coda_keep`), the others
        are 0; ``None``: all.
    :returns: ``(strrefmat, strvec)``: ``(nstr, len(refcc))`` and the factors;
        ``strvec[k] - 1`` is the signed dv/v of row *k*.
    """
    n = len(refcc)
    samples_idx = np.arange(n) - n // 2
    strvec = 1 + np.linspace(-str_range, str_range, nstr)
    # Row k resamples on samples_idx / strvec[-1-k] while strvec[k] is
    # reported: strvec is symmetric about 1, so the best dilation
    # 1 - dv/v is reported as 1 + dv/v and Delta - 1 is a correctly signed
    # dv/v (checked: -0.010, -0.003, 0, +0.003, +0.010). Do not "tidy" the
    # reversal without flipping the sign in core.io.aggregate_dvv_pairs.
    idx = np.arange(n) if keep is None else np.flatnonzero(keep)
    # Build all (nstr, n_kept) time-index rows at once — no Python loop
    str_timemat = samples_idx[None, idx] / strvec[::-1, None]   # (nstr, n_kept)
    # One 1-D map_coordinates call (a 2-D (n, 1) input costs 4x the taps)
    vals = map_coordinates(
        np.asarray(refcc), [(str_timemat + n // 2).ravel()], order=3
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

def stretching_error(ref_n, deltas, cur_n, on, best, coeff):
    """Standard error of a stretching dv/v (formula and calibration on the
    :mod:`stretching <msnoise.s10_stretching>` page).

    Small noise *n* on the current trace moves the best stretch by
    ``h·n / h·h``, with *h* the change of the reference per unit of stretch.
    The noise is what the best stretch leaves, ``cur - X ref``; its power
    spectrum gives the variance of ``h·n``.

    :param ref_n: ``(nstr, n)`` stretched references, normalised (mean 0,
        variance 1).
    :param deltas: ``(nstr,)`` stretch factors.
    :param cur_n: ``(n_traces, n)`` current traces, normalised alike.
    :param on: mask of the samples in the lag window.
    :param best: index of the best stretch of each trace.
    :param coeff: its correlation coefficient *X*.
    :returns: error(s) in dv/v units (fraction), NaN where ``Coeff <= 0``.
    """
    from scipy.fft import next_fast_len, rfft
    from scipy.ndimage import uniform_filter1d
    out = np.full(len(coeff), np.nan)
    mid = int(np.argmin(np.abs(np.asarray(deltas) - 1.0)))
    lo, hi = max(mid - 2, 0), min(mid + 2, len(deltas) - 1)
    if hi <= lo or not on.any():
        return out
    ref = ref_n[mid]
    h = (ref_n[hi] - ref_n[lo]) / (deltas[hi] - deltas[lo])
    h = (h - ref * (h @ ref) / (ref @ ref)) * on     # an amplitude change is no stretch
    n = ref.size
    n_on = int(on.sum())
    # samples of the longer side: the spectra vary over about 1 / its length
    n_side = max(int(on[:n // 2].sum()), int(on[n // 2:].sum()))
    nfft = next_fast_len(2 * n, real=True)
    two = np.full(nfft // 2 + 1, 2.0)                # one-sided to two-sided sums
    two[0] = 1.0
    if nfft % 2 == 0:
        two[-1] = 1.0
    H = uniform_filter1d(np.abs(rfft(h, nfft)) ** 2, max(1, int(round(nfft / n_side))),
                         mode="nearest")
    ok = np.flatnonzero(coeff > 0)
    for k in range(0, ok.size, 256):                 # a few MB at a time
        i = ok[k:k + 256]
        X = coeff[i][:, None]
        P = np.abs(rfft((cur_n[i] - X * ref_n[best[i]]) * on, nfft, axis=1)) ** 2
        var = np.sum(two * H * P, axis=1) / nfft / n_on       # of h·n
        # independent values in the residual: 2 x duration x bandwidth; two of
        # them (amplitude, stretch) were fitted
        full = np.sum(two * P, axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            dof = 2 * full ** 2 / np.sum(two * P ** 2, axis=1) * n_on / nfft
            dof = np.maximum(np.nan_to_num(dof, nan=np.inf), 3.0)
            out[i] = np.sqrt(var / (1 - 2 / dof)) / (h @ h) / coeff[i]
    # the best stretch is a value of the grid: uniform error over one step
    step = (deltas[-1] - deltas[0]) / (len(deltas) - 1)
    return np.sqrt(out ** 2 + step ** 2 / 12)


def stretching_measure(ref_stretched, deltas, current):
    """dv/v of each current trace against the stretched references: normalise,
    correlate, keep the best stretch, and its error (:func:`stretching_error`).
    Inputs masked to the coda window (:func:`apply_coda_mask`).

    :param ref_stretched: ``(nstr, n)`` and *deltas* ``(nstr,)``, from
        :func:`stretch_mat_creation`.
    :param current: ``(n,)`` or ``(n_traces, n)``.
    :returns: ``(delta, coeff, error, corr)`` per trace (``delta - 1`` = dv/v)
        and the ``(nstr, n_traces)`` correlations. A best stretch on the edge of
        the search gives NaN delta and error.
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
    on = np.any(ref_stretched != 0, axis=0)          # the lag window
    err = stretching_error(ref_n, deltas, cur_n, on, best, coeff)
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
    """Worker of ``msnoise cc dtt compute-stretching``: finds, for each moving stack, the stretching factor that best matches the reference in the coda windows; writes dv/v, its error and the correlation coefficient.

    Runs until no job of the category is To do. Wrapped by
    :func:`~msnoise.core.workflow.resilient_worker`: a batch that raises is
    marked Failed and the worker continues.
    """
    logger = get_logger('msnoise.stretching', loglevel, with_pid=True)
    _log.start(logger, 'stretching')

    db = connect()

    # flow: ? next batch To do (one pair, a set of days)
    for batch in claimed_batches(db, "stretching",
                                 group_by="pair_lineage", loglevel=loglevel):
        # flow: Claim the batch, mark it In progress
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

        logger.debug(f"New Stretching Job: pair={pair} n_days={len(days)} lineage={lineage_str}")

        root = params.global_.output_folder
        mov_stacks = params.stack.mov_stack
        goal_sampling_rate = params.cc.cc_sampling_rate

        netsta1, netsta2 = pair.split(':')
        station1, station2 = pair.split(":")
        components_to_compute = pair_components(params, station1, station2)
        if not components_to_compute:  # pair type off in the filter
            massive_update_job(db, jobs, "D")
            continue
        # flow: ? each component
        for components in components_to_compute:
            station1, station2 = pair.split(":")
            rolling_mode = refstack_is_rolling(params)

            # Lag window parameters (same for Mode A and Mode B)
            dist = 0.0
            # flow: Lag window: stretching_minlag (or after the direct wave), stretching_width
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

            # flow: ? fixed reference?
            if not rolling_mode:
                # Mode A: load fixed REF from disk
                # flow: Read the REF
                try:
                    ref = read_fixed_ref(root, lineage_names_ref, station1,
                                         station2, components, taxis, params,
                                         "stretching", logger)
                except MissingReference:
                    missing_ref = True
                    continue
                if ref is None:
                    continue
                ref = ref.copy()

                # Stretch the FULL reference, then keep the lag window on
                # every stretched row (as on the current CCFs).  Masking
                # first stretched the window edges too and pulled dv/v
                # towards 0 (about 40 % of the true value recovered).
                # flow: Whiten it (stretching_whiten); stretch it within ±stretching_max; lag window
                if _whiten is not None:
                    ref = whiten_ccf(ref, **_whiten)
                # only the samples in the lag window are interpolated
                ref_stretched, deltas = stretch_mat_creation(
                    ref, str_range=str_range, nstr=nstr,
                    keep=coda_keep(len(ref), mid, minlag, maxlag2,
                                   goal_sampling_rate,
                                   sides=lag_sides(sides, station1, station2, components)))
                apply_coda_mask(ref_stretched, mid, minlag, maxlag2,
                                goal_sampling_rate, sides=lag_sides(sides, station1, station2, components))

            # flow: ? each moving stack
            for mov_stack in mov_stacks:
                # flow: Read the batch's stacks; keep the lag window (stretching_whiten)
                got = read_batch_stacks(root, lineage_names_mov, station1,
                                        station2, components, mov_stack, taxis,
                                        days, params, rolling_mode, logger)
                if got is None:
                    continue
                data, ref_rolling_full = got

                # Materialise to numpy (whitened if stretching_whiten), then
                # apply zero-lag windowing in-place
                data_values = data.values.copy()
                if _whiten is not None:
                    data_values = whiten_ccf(data_values, **_whiten)
                    if rolling_mode:
                        ref_rolling_full = whiten_ccf(ref_rolling_full, **_whiten)
                # Same mask as the reference above.
                apply_coda_mask(data_values, mid, minlag, maxlag2,
                                params.cc.cc_sampling_rate, sides=lag_sides(sides, station1, station2, components))
                num_days = data_values.shape[0]

                # flow: ? rolling reference?
                if rolling_mode:
                    # flow: Reference of each stack: mean of earlier stacks (stacks without one are dropped)
                    # Mode B: per-row rolling reference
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
                            ref_str_row, deltas_row, data_values[i_row])
                        alldeltas_list.append(d_[0])
                        allcoefs_list.append(c_[0])
                        allerrs_list.append(e_[0])

                    alldays   = data.coords["times"].values
                    alldeltas = np.array(alldeltas_list)
                    allcoefs  = np.array(allcoefs_list)
                    allerrs   = np.array(allerrs_list)

                else:
                    # Mode A: one matrix product for all traces
                    alldays = data.coords["times"].values
                    # flow: Correlate each stack with the stretched REF: best stretch, coefficient, error
                    alldeltas, allcoefs, allerrs, _ = stretching_measure(
                        ref_stretched, deltas, data_values)

                # a best stretch on the edge of the search is NaN: say so when
                # it is frequent (a dv/v beyond the range is otherwise silent)
                n_edge = int(np.sum(np.isnan(alldeltas) & np.isfinite(allcoefs)))
                if minlag >= params.cc.maxlag:
                    logger.warning(
                        f"{pair} {components} {mov_stack[0]}_{mov_stack[1]}: the lag window "
                        f"starts beyond maxlag: no dv/v. Lower stretching_minlag, raise "
                        f"stretching_v or maxlag.")
                elif n_edge > 0.1 * len(alldeltas):
                    logger.warning(
                        f"{pair} {components} {mov_stack[0]}_{mov_stack[1]}: "
                        f"{n_edge} of {len(alldeltas)} stretches at the edge "
                        f"of ±{str_range:.1%} (NaN): dv/v beyond the range, or "
                        f"decorrelated stacks. Raise stretching_max to tell.")

                # errors are in dv/v units (stretching_error):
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
        finish_batch(db, batch)
    _log.end(logger, 'stretching')
