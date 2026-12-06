"""
.. warning:: if using only ``mov_stack`` = 1, no MWCS jobs is inserted in the
    database and consequently, no MWCS calculation will be done! FIX!

Following :footcite:t:`RatdomopurboPoupinet1995` and
:footcite:t:`Clarke2011`, we apply the MWCS
to study the relative dephasing between Moving-Window stacks ("Current") and a
Reference using Moving-Window Cross-Spectral analysis. The *jobs* "T"o do have
been inserted in the datavase during the stack procedure.

Configuration Parameters
~~~~~~~~~~~~~~~~~~~~~~~~

* |mwcs.freqmin|
* |mwcs.freqmax|
* |mwcs.mwcs_wlen|
* |mwcs.mwcs_step|
* |stack.mov_stack|
* |refstack.ref_begin|
* |refstack.ref_end|
* |cc.cc_sampling_rate|
* |cc.maxlag|
* |cc.components_to_compute|
* |cc.components_to_compute_single_station|
* |global.hpc|

In short, both time series are sliced in several overlapping windows and
preprocessed. The similarity of the two time-series is assessed using the
cross-coherence between energy densities in the frequency domain. The time
delay between the two cross correlations is found in the unwrapped phase of
the cross spectrum and is linearly proportional to frequency. This "Delay" for
each window between two signals is the slope of a weighted linear regression
(WLS) of the samples within the frequency band of interest.

For each filter, the linear regression done in MWCS is performed between
``freqmin`` and ``freqmax`` and the window and overlap lengths configured
using ``mwcs_wlen`` and ``mwcs_step``.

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

    $ msnoise cc dtt compute_mwcs

This step also supports parallel processing/threading:

.. code-block:: sh

    $ msnoise -t 4 cc dtt compute_mwcs

will start 4 instances of the code (after 1 second delay to avoid database
conflicts). This works both with SQLite and MySQL but be aware problems
could occur with SQLite.

    Parallel Processing

.. footbibliography::

"""

import time

import numpy as np
import xarray as xr
from obspy.signal.invsim import cosine_taper
import scipy
import scipy.fft as sf
import scipy.optimize
import scipy.signal

from .core.db import connect, get_logger
from .core.workflow import (resilient_worker, compute_rolling_ref, drop_rows_without_ref, extend_days, labels_for_days, get_next_lineage_batch, get_t_axis, is_next_job_for_step, massive_update_job, propagate_downstream, refstack_is_rolling)
from .core.signal import get_window, nextpow2, whiten_ccf
from .core.io import xr_get_ccf, xr_get_ref, xr_save_mwcs
from .core.rotation import components_with_rotated, is_rotated_only

@resilient_worker
def main(loglevel="INFO"):
    """Worker of ``msnoise cc dtt compute_mwcs``: claims MWCS batches (one pair, a set of days), compares each moving stack with the reference window by window, writes delay, error and coherence per lag window.

    Runs until no job of the category is To do. Wrapped by
    :func:`~msnoise.core.workflow.resilient_worker`: a batch that raises is
    marked Failed and the worker continues.
    """
    logger = get_logger('msnoise.mwcs', loglevel, with_pid=True)
    logger.info('*** Starting: Compute MWCS ***')

    db = connect()
    logger.debug('Ready to compute')
    # Then we compute the jobs

    smoothing_half_win= 5
    hanningwindow = get_window("hanning", smoothing_half_win)

    while is_next_job_for_step(db, step_category="mwcs"):
        logger.debug("Getting the next batch")
        batch = get_next_lineage_batch(db, step_category="mwcs", group_by="pair_lineage", loglevel=loglevel)
        if batch is None:
            time.sleep(np.random.random())
            continue

        jobs = batch["jobs"]
        pair = batch["pair"]
        days = batch["days"]
        params = batch["params"]
        lineage_names = batch["lineage_names_upstream"]
        lineage_names_mov = batch["lineage_names_mov"]
        lineage_names_ref = batch["lineage_names_ref"]
        lineage_str = batch["lineage_str"]
        step = batch["step"]
        missing_ref = False

        taxis = get_t_axis(params)

        logger.info(f"New MWCS Job: pair={pair} n_days={len(days)} lineage={lineage_str}")

        mov_stacks = params.stack.mov_stack

        goal_sampling_rate = params.cc.cc_sampling_rate

        logger.info(
            "There are MWCS jobs for some days to recompute for %s" % pair)

        # mwcsid = int(params.ref)
        freqmin = params.mwcs.freqmin
        freqmax = params.mwcs.freqmax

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
            # No REF when lineage has no refstack (direct stack→mwcs)
            rolling_mode = lineage_names_ref is not None and refstack_is_rolling(params)
            if lineage_names_ref is None:
                ref = None  # no reference correction for direct stack→mwcs topology
            elif not rolling_mode:
                # Mode A: load fixed REF from disk (under refstack_M folder)
                try:
                    ref = xr_get_ref(params.global_.output_folder, lineage_names_ref,
                                     station1, station2, components, taxis)
                    ref = ref.values
                except FileNotFoundError as fullpath:
                    if is_rotated_only(params, components):
                        logger.warning("%s:%s %s: no rotated reference (run 'msnoise "
                                       "cc rotate'; it needs the full Z/E/N tensor "
                                       "of the pair); skipped." % (station1, station2,
                                                                  components))
                        continue
                    logger.error("No reference stack %s: run 'msnoise cc "
                                 "stack_refstack' (after 'msnoise cc stack') "
                                 "before MWCS; these jobs are marked Failed."
                                 % fullpath)
                    missing_ref = True
                    continue
                if not len(ref):
                    continue
            # Mode B: ref computed per time-step below after data is loaded

            for mov_stack in mov_stacks:
                output = []
                try:
                    data = xr_get_ccf(params.global_.output_folder, lineage_names_mov,
                                      station1, station2, components, mov_stack, taxis)
                except FileNotFoundError as fullpath:
                    if is_rotated_only(params, components):
                        logger.warning("%s:%s %s %s: no rotated stack (run 'msnoise cc rotate' for this moving stack); skipped." % (station1, station2, components, mov_stack))
                    else:
                        logger.error("FILE DOES NOT EXIST: %s, skipping" % fullpath)
                    continue
                logger.debug("Processing %s:%s m%s %s" % (station1, station2, mov_stack, components))
                # todo = data.index.intersection()
                # data = data.loc[todo]

                # Drop all-NaN time steps, then keep the labels using data of
                # this batch's days (labels_for_days).
                # The rolling reference (Mode B) is computed on the FULL
                # series first, so it does not depend on how jobs are batched.
                data = data.dropna('times', how='all')
                _keep = labels_for_days(data.times.values, days, mov_stack)
                if rolling_mode:
                    ref_rolling = compute_rolling_ref(
                        data, int(params.refstack.ref_begin), int(params.refstack.ref_end)
                    )[_keep]
                    # ref_rolling shape: (n_times, n_lag_samples)
                data = data.isel(times=_keep)
                if rolling_mode:
                    data, ref_rolling = drop_rows_without_ref(
                        data, ref_rolling, f"{station1}:{station2} {components}")
                if not data.sizes['times']:
                    continue

                # Whitening (mwcs_whiten): each stack and the REF by its own
                # smoothed spectrum in the MWCS band (zero phase)
                ref_used, rolling_used = ref, (ref_rolling if rolling_mode else None)
                if params.mwcs.mwcs_whiten:
                    _mute = (params.mwcs.mwcs_whiten_mute
                             if station1 == station2 else None)
                    _w = dict(taxis=taxis, fs=goal_sampling_rate,
                              freqmin=freqmin, freqmax=freqmax,
                              smooth=params.mwcs.mwcs_whiten_smooth, mute=_mute)
                    data = data.copy(data=whiten_ccf(data.values, **_w))
                    if rolling_mode:
                        rolling_used = whiten_ccf(ref_rolling, **_w)
                    elif ref is not None:
                        ref_used = whiten_ccf(ref, **_w)

                # work on 2D mwcs:
                window_length_samples = int(
                    params.mwcs.mwcs_wlen * goal_sampling_rate)

                padd = int(2 ** (nextpow2(window_length_samples) + 2))

                count = 0
                tp = cosine_taper(window_length_samples, 0.85)
                minind = 0
                maxind = window_length_samples
                step_samples = int(params.mwcs.mwcs_step * goal_sampling_rate)
                if step_samples != (params.mwcs.mwcs_step * goal_sampling_rate):
                    logger.warning('mwcs_step of %g s incompatible with %i Hz sampling rate. Step size of %g s used instead' %
                                    (params.mwcs.mwcs_step, goal_sampling_rate, step_samples/goal_sampling_rate))

                freq_vec = sf.fftfreq(padd, 1. / goal_sampling_rate)[
                        :padd // 2]
                # Find the values the frequency range of interest
                index_range = np.argwhere(
                    np.logical_and(freq_vec >= freqmin,
                                freq_vec <= freqmax)).flatten()
                if index_range.size < 2:
                    raise ValueError(
                        f"mwcs: the [{freqmin:g}, {freqmax:g}] Hz band contains "
                        f"{index_range.size} FFT bin(s) for a "
                        f"{params.mwcs.mwcs_wlen:g} s window at "
                        f"{goal_sampling_rate:g} Hz (bin width "
                        f"{goal_sampling_rate / padd:g} Hz). Widen the band or "
                        f"increase mwcs_wlen.")
                # Materialise to numpy for the sliding-window inner loop
                data_arr = data.values
                cci = np.empty((data_arr.shape[0], window_length_samples))
                while maxind <= data_arr.shape[1]:
                    cci[:] = data_arr[:, minind:(minind + window_length_samples)]
                    scipy.signal.detrend(cci, type="linear", axis=1,
                                        overwrite_data=True)
                    cci *= tp[np.newaxis, :]  # broadcast taper over all days

                    if rolling_mode:
                        # Mode B: per-row reference (n_times, window_length_samples)
                        cri = rolling_used[:, minind:(minind + window_length_samples)].copy()
                        scipy.signal.detrend(cri, type='linear', axis=1, overwrite_data=True)
                        cri *= tp[np.newaxis, :]  # broadcast taper over all days
                    else:
                        cri = ref_used[
                            minind:(minind + window_length_samples)].copy()
                        scipy.signal.detrend(cri, type='linear',
                                            overwrite_data=True)
                        cri *= tp

                    minind += step_samples
                    maxind += step_samples

                    fcur = sf.fft(cci, axis=1, n=padd)[:, :padd // 2]
                    if rolling_mode:
                        # cri is 2D (n_times, window); fref shape: (n_times, padd//2)
                        fref = sf.fft(cri, axis=1, n=padd)[:, :padd // 2]
                    else:
                        fref = sf.fft(cri, n=padd)[:padd // 2]

                    fcur2 = np.real(fcur) ** 2 + np.imag(fcur) ** 2
                    fcur2 = fcur2.astype(float)
                    fref2 = np.real(fref) ** 2 + np.imag(fref) ** 2
                    fref2 = fref2.astype(float)

                    X = fref * fcur.conj()
                    if smoothing_half_win != 0:
                        # Vectorized smoothing: one fftconvolve call per array
                        # instead of a Python loop over n_times rows (~1.4x faster)
                        hw = hanningwindow.real
                        fcur2 = np.sqrt(np.maximum(0.0,
                            scipy.signal.fftconvolve(
                                fcur2, hw[np.newaxis, :], mode="same", axes=1)))
                        if rolling_mode:
                            # fref2 is 2D (n_times, padd//2)
                            fref2 = np.sqrt(np.maximum(0.0,
                                scipy.signal.fftconvolve(
                                    fref2, hw[np.newaxis, :], mode="same", axes=1)))
                        else:
                            fref2 = np.sqrt(np.maximum(0.0,
                                scipy.signal.convolve(fref2, hw, "same")))
                        X = scipy.signal.fftconvolve(
                            X, hanningwindow[np.newaxis, :], mode="same", axes=1)
                    else:
                        fcur2 = np.sqrt(fcur2)
                        fref2 = np.sqrt(fref2)

                    dcs = np.abs(X)

                    # Vectorized coherence and weights (all times at once)
                    # getCoherence is per-row — inline the formula instead
                    dcs_r   = dcs[:, index_range]           # (n_times, n_freq)
                    fref2_r = fref2[index_range] if not rolling_mode else fref2[:, index_range]
                    fcur2_r = fcur2[:, index_range]
                    coh = dcs_r / (fref2_r * fcur2_r + 1e-30)  # (n_times, n_freq)
                    coh = np.clip(np.real(coh), 0.0, 1.0)
                    MCOH = np.real(np.mean(coh, axis=1))    # (n_times,)
                    # Weights: w = sqrt(w_coh * sqrt(dcs))
                    coh_w = np.where(coh >= 0.99, 0.99, coh)
                    W = np.sqrt(
                        1.0 / (1.0 / (coh_w ** 2) - 1.0) * np.sqrt(dcs_r)
                    )                                        # (n_times, n_freq)
                    W = np.real(W)

                    # Frequency axis and unwrapped phase
                    v   = np.real(freq_vec[index_range]) * 2 * np.pi  # (n_freq,)
                    # Unwrap INSIDE the measurement band only — see
                    # core.compute.mwcs for the full rationale.  Unwrapping
                    # from DC walks through the sub-freqmin bins, where a
                    # band-passed CCF carries only filter leakage and the phase
                    # is essentially random; a cycle slip there adds a constant
                    # 2*pi*k to every in-band phase, which the origin-forced
                    # regression below turns into a spurious dt of about k/f.
                    phi = np.unwrap(
                        np.angle(X).astype(float)[:, index_range], axis=1
                    )                                                  # (n_times, n_freq)

                    # Vectorized WLS forced through origin (277x faster than list comprehension)
                    # ObsPy linear_regression minimises sum(w^2 * residuals^2):
                    #   m = sum(w^2 * v * phi) / sum(w^2 * v^2)
                    w2    = W ** 2                           # (n_times, n_freq)
                    Sw2v2 = (w2 * v[None, :] ** 2).sum(axis=1)   # (n_times,)
                    Sw2vp = (w2 * v[None, :] * phi).sum(axis=1)
                    M     = np.where(Sw2v2 != 0, Sw2vp / Sw2v2, 0.0)  # (n_times,)
                    # Error: sqrt(chi2 / ((n_freq-1) * Sw2v2))  where chi2=sum(w2*(phi-M*v)^2)
                    resid = phi - M[:, None] * v[None, :]
                    chi2  = (w2 * resid ** 2).sum(axis=1)
                    n_freq_valid = index_range.shape[0]
                    E = np.sqrt(
                        np.abs(chi2) / max(n_freq_valid - 1, 1) / np.maximum(Sw2v2, 1e-30)
                    )

                    # exact centre of the window's samples on the lag axis
                    ti = (taxis[0] + (count * step_samples
                                      + (window_length_samples - 1) / 2.)
                          / goal_sampling_rate)
                    # print("Finished processing t_center=", ti, "s")
                    output.append((ti, M, E, MCOH))
                    count += 1
                    del fcur, fref, fcur2, fref2, cri
                    del X
                    del M, E, MCOH

                # Build xarray Dataset: dims (times, taxis, keys)
                t_centers = np.array([o[0] for o in output])
                M_arr    = np.stack([o[1] for o in output], axis=1)  # (n_times, n_taxis)
                E_arr    = np.stack([o[2] for o in output], axis=1)
                MCOH_arr = np.stack([o[3] for o in output], axis=1)

                times_coord = data.times.values
                ds_out = xr.Dataset(
                    {
                        "MWCS": xr.DataArray(
                            np.stack([M_arr, E_arr, MCOH_arr], axis=2),
                            dims=["times", "taxis", "keys"],
                            coords={
                                "times": times_coord,
                                "taxis": t_centers,
                                "keys":  ["M", "EM", "MCOH"],
                            },
                        )
                    }
                )
                xr_save_mwcs(params.global_.output_folder, lineage_names, step.step_name,
                              station1, station2, components, mov_stack, taxis, ds_out)
                del data, output, ds_out

        if missing_ref:
            massive_update_job(db, jobs, "F")
            continue
        massive_update_job(db, jobs, "D")
        if not batch["params"].global_.hpc:
            propagate_downstream(db, batch)
        #     for job in jobs:
        #         update_job(db, job.day, job.pair, 'DTT', 'T')
    logger.info('*** Finished: Compute MWCS ***')
