r"""Compute seismic velocity changes via the stretching method.

The stretching technique (:footcite:t:`LobkisWeaver2003`;
:footcite:t:`SensSchoenfelder2006`; see :footcite:t:`Hadziioannou2009` for
its stability compared with the doublet method, and :footcite:t:`Yuan2021`
for a comparison of the stretching, MWCS and wavelet methods) measures
:math:`dv/v` by finding the uniform dilation factor :math:`\varepsilon`
that maximises the normalised cross-correlation between a time-stretched
copy of the reference CCF and the current daily CCF:

.. math::

    s_\varepsilon(\tau) = s_\text{ref}\!\left(\frac{\tau}{1+\varepsilon}\right)

.. math::

    CC(\varepsilon) = \frac{
        \int_{\tau_\text{min}}^{\tau_\text{max}}
        s_\text{cur}(\tau)\, s_\varepsilon(\tau)\, d\tau
    }{
        \sqrt{
            \int |s_\text{cur}|^2 d\tau \cdot
            \int |s_\varepsilon|^2 d\tau
        }
    }

The relative velocity change is :math:`dv/v = -\varepsilon^*` where
:math:`\varepsilon^* = \arg\max_\varepsilon\, CC(\varepsilon)`.
In practice, :math:`\varepsilon` is sampled over ``stretching_nsteps``
values in :math:`[-\varepsilon_\text{max},\, \varepsilon_\text{max}]`
(``stretching_max``) and the optimal value is found by peak-picking.

.. warning:: if using only ``mov_stack`` = 1, no STR jobs is inserted in the
    database and consequently, no STR calculation will be done! FIX!


Configuration Parameters
~~~~~~~~~~~~~~~~~~~~~~~~

* |stretching.stretching_max|
* |stretching.stretching_nsteps|
* |stretching.stretching_minlag|
* |stretching.stretching_width|
* |stretching.stretching_lag|
* |stretching.stretching_v|
* |stretching.stretching_sides|
* |stack.mov_stack|
* |refstack.ref_begin|
* |refstack.ref_end|
* |cc.cc_sampling_rate|
* |cc.maxlag|
* |cc.components_to_compute|
* |cc.components_to_compute_single_station|
* |global.hpc|

The output of this process is a table of delays measured at each window in the
functions. The following is an example for lag times between -115 and -90.
In this case, the window length was 10 seconds with an overlap of 5 seconds.

.. code-block:: python

          LAG_TIME          DELAY           ERROR         MEAN COHERENCE
    -1.1500000000e+02 -1.4781146383e-01 5.3727119135e-02 2.7585243911e-01
    -1.1000000000e+02 -6.8207526992e-02 2.0546644311e-02 3.1620999352e-01
    -1.0500000000e+02 -1.0337029577e-01 8.6645155402e-03 4.2439269880e-01
    -1.0000000000e+02 -2.8668775696e-02 6.2522215988e-03 5.7159849528e-01
    -9.5000000000e+01  4.1803941008e-02 1.5102285789e-02 4.1238557789e-01
    -9.0000000000e+01  4.8139400233e-02 3.2700657018e-02 3.0586187792e-01

This process is job-based, so it is possible to run several instances in
parallel.

Once done, each job is marked "D"one in the database and, unless ``hpc`` is 
``Y``, DTT jobs are inserted/updated in the database.

To run this step:

.. code-block:: sh

    $ msnoise cc dtt compute_stretching

This step also supports parallel processing/threading:

.. code-block:: sh

    $ msnoise -t 4 cc dtt compute_stretching

will start 4 instances of the code (after 1 second delay to avoid database
conflicts). This works both with SQLite and MySQL but be aware problems
could occur with SQLite.

.. note::

   The error reported with each dv/v is the half-width at half-maximum of
   the correlation-vs-stretch curve (a width of the peak, in dv/v units),
   not a statistical standard deviation. For the theoretical rms error of
   the stretching estimate, which depends on bandwidth, lag window and
   decorrelation, see :footcite:t:`Weaver2011`.

.. footbibliography::
"""

from .core.db import connect, get_logger
from .core.stations import get_interstation_distance, get_station
from .core.workflow import (resilient_worker, compute_rolling_ref, drop_rows_without_ref, extend_days, labels_for_days, get_next_lineage_batch, get_t_axis, is_next_job_for_step, massive_update_job, propagate_downstream, refstack_is_rolling)
from .core.io import xr_get_ccf, xr_get_ref, xr_save_stretching
from .core.compute import coda_lag_start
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

    :func:`_hwhm_errors` measures the half-width of the correlation peak in
    row indices of the stretch matrix (0 .. ``nstr-1``).  The Delta column is
    a stretch factor and :func:`~msnoise.core.io.aggregate_dvv_pairs` reads
    Error as the uncertainty on ``Delta - 1``, so the two must share a unit.

    :param hwhm: Half-width in stretch-index units (scalar or array).
    :param str_range: ``stretching_max`` — the one-sided stretch range.
    :param nstr: ``stretching_nsteps`` — number of stretch steps.
    :returns: The same value expressed in dv/v units.
    """
    return hwhm * (2.0 * float(str_range) / (nstr - 1))


def stretch_mat_creation(refcc, str_range=0.01, nstr=1001):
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
    # Build all (nstr, n) time-index rows at once — no Python loop
    str_timemat = samples_idx[None, :] / strvec[::-1, None]   # (nstr, n)
    # Single batch map_coordinates call replaces the per-row loop
    rows = (str_timemat + n // 2).ravel()
    cols = np.zeros(nstr * n)
    strrefmat = map_coordinates(
        refcc.reshape(n, 1), [rows, cols], order=3
    ).reshape(nstr, n)
    return strrefmat, strvec

def stretching_measure(ref_stretched, deltas, current, str_range, nstr):
    """dv/v of each current trace against a matrix of stretched references.

    The kernel of the stretching step: normalise each stretched reference and
    each current trace (zero mean, unit variance), correlate them, keep the
    best stretch per trace, and estimate the error from the half width of the
    correlation peak (:func:`_hwhm_errors`, converted by
    :func:`hwhm_to_dvv`). Both inputs must already be masked to the coda
    window (:func:`apply_coda_mask`).

    :param ref_stretched: ``(nstr, n)`` from :func:`stretch_mat_creation`.
    :param deltas: ``(nstr,)`` stretch factors from the same call.
    :param current: ``(n,)`` or ``(n_traces, n)``.
    :returns: ``(delta, coeff, error, corr)``: best stretch factor
        (``delta - 1`` = dv/v, fraction), its correlation coefficient, the
        error (dv/v units), per trace; and the ``(nstr, n_traces)``
        correlation matrix.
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
    err = hwhm_to_dvv(_hwhm_errors(corr), str_range, nstr)
    return np.asarray(deltas)[best], coeff, err, corr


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

    while is_next_job_for_step(db, step_category="stretching"):
        logger.debug("Getting the next batch")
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
                                    params.stretching.stretching_v, dist)
            maxlag2 = minlag + params.stretching.stretching_width
            mid = int(round(params.cc.cc_sampling_rate * params.cc.maxlag))
            str_range = params.stretching.stretching_max
            sides = params.stretching.stretching_sides
            # whitening (stretching_whiten) in the filter band; single-station
            # pairs: mute the lags before the window (zero-lag peak)
            _whiten = (dict(taxis=taxis, fs=params.cc.cc_sampling_rate,
                            freqmin=params.filter.freqmin,
                            freqmax=params.filter.freqmax,
                            smooth=params.stretching.stretching_whiten_smooth,
                            mute=minlag if station1 == station2 else None)
                       if params.stretching.stretching_whiten else None)
            nstr = params.stretching.stretching_nsteps

            if not rolling_mode:
                # ── Mode A: load fixed REF from disk (skip if no refstack) ───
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
                if _whiten is not None:
                    ref = whiten_ccf(ref, **_whiten)
                ref_stretched, deltas = stretch_mat_creation(ref, str_range=str_range, nstr=nstr)
                apply_coda_mask(ref_stretched, mid, minlag, maxlag2,
                                goal_sampling_rate, sides=sides)

            for mov_stack in mov_stacks:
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
                    data, int(params.refstack.ref_begin), int(params.refstack.ref_end))[_keep]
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
                                params.cc.cc_sampling_rate, sides=sides)
                num_days = data_values.shape[0]

                if rolling_mode:
                    # ── Mode B: per-row rolling reference ────────────────────
                    # compute_rolling_ref returns shape (n_times, n_samples)
                    ref_rolling = ref_rolling_full

                    # ── Mode B: vectorise masking + normalisation, keep
                    # per-row stretch call (each row has a different rolling ref)

                    alldeltas_list = []
                    allcoefs_list  = []
                    allerrs_list   = []

                    for i_row in range(num_days):
                        # stretch the full rolling reference, then mask
                        ref_str_row, deltas_row = stretch_mat_creation(
                            ref_rolling[i_row], str_range=str_range, nstr=nstr
                        )
                        apply_coda_mask(ref_str_row, mid, minlag, maxlag2,
                                        goal_sampling_rate, sides=sides)
                        d_, c_, e_, _ = stretching_measure(
                            ref_str_row, deltas_row, data_values[i_row],
                            str_range, nstr)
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
                    alldeltas, allcoefs, allerrs, _ = stretching_measure(
                        ref_stretched, deltas, data_values, str_range, nstr)

                # errors are in dv/v units (hwhm_to_dvv in stretching_measure):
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
                xr_save_stretching(
                    root, lineage_names, step.step_name,
                    station1, station2, components, mov_stack, ds_out,
                )
                del data_values, ds_out  # free materialised CCF + output Dataset

        if missing_ref:
            massive_update_job(db, jobs, "F")
            continue
        massive_update_job(db, jobs, "D")
        if not batch["params"].global_.hpc:
            propagate_downstream(db, batch)
   #        for job in jobs:
     #           update_job(db, job.day, job.pair, 'DTT', 'T')
    logger.info('*** Finished: Compute Stretching ***')
