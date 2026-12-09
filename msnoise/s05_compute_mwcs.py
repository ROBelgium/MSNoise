r""".. _step_mwcs:

MWCS: delays between moving stacks and the reference
====================================================

Measures, in sliding lag windows, the time delay :math:`\delta t` between each
:term:`moving stack` ("current") and the :term:`reference <REF>`, with the Moving-Window
Cross-Spectral method (:footcite:t:`RatdomopurboPoupinet1995`,
:footcite:t:`Clarke2011`). The next step, :mod:`msnoise.s06_compute_mwcs_dtt`,
fits :math:`\delta t / t` to these delays.

Use it for dv/v in a narrow frequency band with a delay and an error per lag
window. Alternatives on the same stacks: :mod:`stretching
<msnoise.s10_stretching>` (one coefficient per stack, robust at low
coherence) and :mod:`wavelet coherence <msnoise.s08_compute_wct>` (dv/v per
frequency).

Run
---

.. code-block:: sh

    msnoise cc dtt compute_mwcs          # msnoise -t 4 cc dtt compute_mwcs: 4 workers

Jobs are created by the stack step (one per pair and day). Done jobs create
the ``mwcs_dtt`` jobs (unless :confval:`global.hpc` is ``Y``).

Parameters
----------

.. msnoise-params:: mwcs

Also used: :confval:`stack.mov_stack`, :confval:`refstack.ref_begin`,
:confval:`refstack.ref_end`, :confval:`cc.maxlag`,
:confval:`cc.components_to_compute`.

Outputs
-------

One NetCDF file per pair, component and moving stack::

    <output_folder>/<lineage>/mwcs_N/_output/<mov_stack>/<comp>/<sta1>_<sta2>.nc

Variable ``MWCS`` with dimensions ``(times, taxis, keys)``: ``taxis`` is the
effective lag of each window (s), ``keys`` are ``M`` (delay, s), ``EM`` (its
error, s) and ``MCOH`` (mean coherence in the band). ``times`` are the moving
stack labels (:ref:`concepts_time_labels`). With a rolling reference, the
first stacks (no reference yet) are not written.

For the phase test of :mod:`msnoise.s06_compute_mwcs_dtt`
(:confval:`mwcs_dtt.dtt_pmax`): ``GRE``/``GIM`` ``(times, taxis, gbin)``,
the coherency :math:`X/\sqrt{P_r \bar P_c}` of each window at one band bin
per independent frequency (``gbin``: FFT bin numbers); ``RRE``/``RIM``
``(taxis, rbin)`` the spectrum of each reference window and ``PREF`` its
power (with a rolling reference, also along ``times``); ``GWIN`` (the phase
smoothing) and ``MW_WL``, ``MW_PADD``, ``MW_ST``, ``MW_DF``, ``MW_CFAC``
(window, FFT length and step in samples, sampling rate, power factor).
About 18 kB per row at 0.5–2 Hz with 12-s windows on a ±120 s lag axis
(6.5 MB per pair and year of daily stacks, before compression).

**Effective lag of a window.** The delay measured in a window is that of
the lags where its energy is, not of its centre: in a coda the energy within
a window is uneven. On synthetics the delay of a dv/v was 0.95–1.08 of the
delay at the window centre, 0.99 on average, so the dv/v came out 1–2 %
low. ``taxis`` is therefore the lag at which the window measures a dv/v: the
delay of the reference stretched by 0.01 %, divided by 0.01 %
(:func:`~msnoise.core.compute.mwcs_windows`; with a rolling reference, of
the mean reference). Noise-free synthetics then give the dv/v within
0.1–0.8 %. A constant delay (clock error) is measured the same either way.

In Python (:ref:`msnoise_result`):

.. code-block:: python

    from msnoise.results import MSNoiseResult
    r = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1, stack=1,
                               refstack=1, mwcs=1)
    ds = r.get_mwcs(pair="BE.UCC.00:BE.MEM.00", components="ZZ",
                    mov_stack=("1D", "1D"))

Check
-----

- ``msnoise cc dtt plot mwcs STA1 STA2``: delay and coherence images (lag ×
  time). The delays should grow linearly with lag where the coherence is
  high (:mod:`msnoise.plots.mwcs`).
- Benchmark on a known delay: :doc:`/notebooks/nb_unit_05_mwcs`.

.. figure:: /.static/benchmarks/unit_05_mwcs_delays.png
   :width: 100%
   :alt: Top: MWCS delays against window centre, on a straight line in the
         green lag windows and scattered outside. Bottom: coherence per window,
         high in the lag windows, with the dtt_mincoh threshold.

   What the benchmark shows (Benchmark 05): delay (top) and coherence (bottom)
   of each window for a known dv/v of +0.2 % and a clock error of 0.05 s. The
   delays follow the truth where the coda has energy; where it has decayed,
   the coherence drops and the delays scatter. The dt/t step keeps the
   coherent windows inside the lag window (green).

How it works
------------

.. msnoise-flow:: msnoise.s05_compute_mwcs.main
   :caption: The worker, drawn from the ``# flow:`` comments in the code
      (:mod:`msnoise.core.flowchart`).

Both functions (stack :math:`c`, reference :math:`r`) are cut into windows of
:confval:`mwcs.mwcs_wlen` seconds every :confval:`mwcs.mwcs_step` seconds.
Each window is detrended, tapered (cosine taper, 85 %), zero-padded to
4 × the next power of two and Fourier-transformed. In each window:

1. **Cross-spectrum and coherence.** With :math:`\langle\cdot\rangle_p` a
   5-point Hann smoothing over frequency and :math:`\langle\cdot\rangle_c` a
   Hann smoothing of half-width :confval:`mwcs.mwcs_coh_smoothing`
   independent frequencies (:math:`K/T` Hz, :math:`T` = :confval:`mwcs.mwcs_wlen`):

   .. math::

       X(f) = \langle R(f)\, C^*(f) \rangle_p, \qquad
       \gamma(f) = \frac{|\langle R\,C^* \rangle_c|}
                        {\sqrt{\langle|R|^2\rangle_c\,\langle|C|^2\rangle_c}}.

   The coherence is an average over about :math:`K` independent
   frequencies: for pure noise it is about :math:`1/\sqrt{K}` (0.4 for
   :math:`K = 7`), so :confval:`mwcs_dtt.dtt_mincoh` (0.65) rejects the
   windows where the coda is below the noise. With the 5-point smoothing of
   a 4×-padded spectrum (about one independent frequency), noise has a
   coherence near 0.8: noise windows pass the threshold, add delays of zero
   mean to the fit and pull dv/v towards zero at low SNR (MSNoise < 2.0,
   ``mwcs_coh_smoothing = 0``).

2. **Delay.** A delay :math:`\delta t` of the current window shifts the phase
   linearly with frequency, :math:`\phi(f) = \arg X(f) = 2\pi f\,\delta t`.
   With :math:`\nu = 2\pi f` and the weights

   .. math::

       w_k^2 = \frac{\gamma_k^2}{1-\gamma_k^2}\,\sqrt{|X_k|}

   (:math:`\gamma` capped at 0.99, after :footcite:t:`Clarke2011`), the
   delay between :confval:`mwcs.freqmin` and :confval:`mwcs.freqmax` is
   (:confval:`mwcs.mwcs_delay`):

   - ``coherent`` (default): the maximum of the weighted coherent sum of the
     phases,

     .. math::

         \delta t = \arg\max_{d}\; \mathrm{Re} \sum_k w_k^2\,
             e^{\,i(\phi_k - \nu_k d)},

     found on a grid of step :math:`0.1/f_\text{max}` within
     :math:`\pm\min(T/2,\, 1/(2 f_\text{min}))`, then refined by two
     Gauss-Newton steps on the wrapped residuals. No unwrapping: a noisy
     bin does not shift the others by :math:`2\pi`;
   - ``unwrap``: the phase is unwrapped in the band and fitted by a line
     through the origin,
     :math:`\delta t = \sum_k w_k^2 \nu_k \phi_k / \sum_k w_k^2 \nu_k^2`.

   ``M`` is :math:`\delta t` (s).

3. **Error and coherence.** ``EM`` is the standard error of the slope,
   scaled by the weighted (wrapped) residuals :math:`r_k` of the phase over
   the :math:`n` frequencies of the band:

   .. math::

       \sigma_{\delta t} = \sqrt{B'\,\frac{\sum_k w_k^2\, r_k^2}
           {(n-1)\sum_k w_k^2\, \nu_k^2}}, \qquad
       B' = B\,\min\!\left(\frac{n-1}{n-B}, 2\right), \quad
       B = \sqrt{(1.74\,p)^2 + (4h/3)^2}.

   The :math:`n` bins are not independent: the zero padding puts
   :math:`p` bins (``padd / window samples``, 4–8) per independent
   frequency, correlated over :math:`1.74\,p` bins (the bandwidth of the
   squared taper), and the phase smoothing (half-width :math:`h` = 5 bins)
   over :math:`4h/3` bins (the bandwidth of the Hann kernel); :math:`B` bins share one error, and the
   residuals of correlated bins underestimate their variance by
   :math:`(n-B)/(n-1)`
   (:func:`~msnoise.core.compute.mwcs_bin_correlation`,
   :func:`~msnoise.core.compute.mwcs_error_inflation`; Monte Carlo,
   windows 4–30 s, :math:`h` 0–20, :math:`p` 2–10: mean reported /
   actual variance 1.04, 0.55–1.28; without :math:`B'` the
   error was 3–4 times too small). ``MCOH`` is the mean of :math:`\gamma`
   in the band.

4. **Lag of each window.** The delay of a window is that of the lags where
   its energy is, not of its centre (in a coda the energy is uneven): the
   lag stored for a window is its effective lag, the delay of the reference
   stretched by 0.01 % divided by 0.01 %. Fitted at the window centres, dt/t
   gave 0.94–0.99 of the dv/v (noise free, 12-s windows, coda decay 5–40 s);
   at the effective lags, 1.00. A window keeps its centre where the
   effective lag is outside 0.5–2 × the centre, within one window of zero
   lag, or would make the lags decrease.

On a synthetic coda with noise (0.5–2 Hz, 6-s windows, 15–95 s lag window,
150 noise realisations), the defaults recover 94 % of the dv/v at SNR 1 and
82 % at SNR 0.5, against 68 % and 37 % with the MSNoise < 2.0 settings
(``mwcs_coh_smoothing = 0``, ``mwcs_delay = unwrap``,
:confval:`mwcs_dtt.dtt_fit` = ``ls``); see the sweep in
:doc:`/notebooks/nb_unit_05_mwcs`.

The band must hold at least two frequency bins of the padded window, else the
step stops with an error; ``msnoise config check`` warns when a window is
shorter than one period of :confval:`mwcs.freqmin` (``mwcs.wlen``).
Windows with no usable coherence give NaN. The kernel is
:func:`msnoise.core.compute.mwcs_windows` (also used by the benchmark
notebook). With :confval:`mwcs.mwcs_whiten` the stack and reference are first
divided by their smoothed amplitude spectra (:ref:`whitening_dvv`).

.. footbibliography::
"""

from .core import log as _log
import time

import numpy as np
import xarray as xr

from .core.db import connect, get_logger
from .core.workflow import (resilient_worker, compute_rolling_ref, drop_rows_without_ref, labels_for_days, get_next_lineage_batch, get_t_axis, is_next_job_for_step, massive_update_job, propagate_downstream, refstack_is_rolling)
from .core.signal import whiten_ccf
from .core.compute import mwcs_windows
from .core.io import xr_get_ccf, xr_get_ref, xr_save_mwcs, mwcs_phase_vars
from .core.rotation import components_with_rotated, is_rotated_only

@resilient_worker
def main(loglevel="INFO"):
    """Worker of ``msnoise cc dtt compute_mwcs``: claims MWCS batches (one pair, a set of days), compares each moving stack with the reference window by window, writes delay, error and coherence per lag window.

    Runs until no job of the category is To do. Wrapped by
    :func:`~msnoise.core.workflow.resilient_worker`: a batch that raises is
    marked Failed and the worker continues.
    """
    logger = get_logger('msnoise.mwcs', loglevel, with_pid=True)
    _log.start(logger, 'mwcs')

    db = connect()
    logger.debug('Ready to compute')
    # Then we compute the jobs

    smoothing_half_win= 5

    # flow: ? next batch To do (one pair, a set of days)
    while is_next_job_for_step(db, step_category="mwcs"):
        logger.debug("Getting the next batch")
        # flow: Claim the batch, mark it In progress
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

        logger.debug(f"New MWCS Job: pair={pair} n_days={len(days)} lineage={lineage_str}")

        mov_stacks = params.stack.mov_stack

        goal_sampling_rate = params.cc.cc_sampling_rate

        logger.debug(
            "There are MWCS jobs for some days to recompute for %s" % pair)

        freqmin = params.mwcs.freqmin
        freqmax = params.mwcs.freqmax

        station1, station2 = pair.split(":")

        # Respect filter CC/SC/AC flags — skip pair types never computed
        if station1 == station2:
            if not (params.filter.SC or params.filter.AC):
                massive_update_job(db, jobs, "D")  # pair type off: nothing to do
                continue
            components_to_compute = components_with_rotated(params, params.cc.components_to_compute_single_station)
        else:
            if not params.filter.CC:
                massive_update_job(db, jobs, "D")  # pair type off: nothing to do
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
            # No REF when lineage has no refstack (direct stack→mwcs)
            # flow: Read the fixed REF (fixed reference)
            rolling_mode = lineage_names_ref is not None and refstack_is_rolling(params)
            ref = ref_rolling = None    # set below by the mode in use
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

            # flow: ? each moving stack
            for mov_stack in mov_stacks:
                # flow: Read the stacks of the batch's days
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

                # Drop all-NaN time steps, then keep the labels using data of
                # this batch's days (labels_for_days).
                # The rolling reference (Mode B) is computed on the FULL
                # series first, so it does not depend on how jobs are batched.
                data = data.dropna('times', how='all')
                _keep = labels_for_days(data.times.values, days, mov_stack)
                # flow: ? rolling reference?
                if rolling_mode:
                    # flow: Reference of each stack: mean of earlier stacks; stacks without one are dropped
                    ref_rolling = compute_rolling_ref(
                        data, params.refstack.ref_begin, params.refstack.ref_end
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
                # flow: ? mwcs_whiten?
                if params.mwcs.mwcs_whiten:
                    # flow: Whiten stacks and reference in the MWCS band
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

                # MWCS of all rows at once (core kernel, also used by
                # msnoise.core.compute.mwcs and the benchmark notebooks)
                step_samples = int(params.mwcs.mwcs_step * goal_sampling_rate)
                if step_samples != (params.mwcs.mwcs_step * goal_sampling_rate):
                    logger.warning('mwcs_step of %g s incompatible with %i Hz sampling rate. Step size of %g s used instead' %
                                   (params.mwcs.mwcs_step, goal_sampling_rate, step_samples/goal_sampling_rate))
                # flow: Delay, error and coherence in each lag window (mwcs_windows)
                t_centers, M_arr, E_arr, MCOH_arr, phase = mwcs_windows(
                    data.values, rolling_used if rolling_mode else ref_used,
                    freqmin, freqmax, goal_sampling_rate, taxis[0],
                    params.mwcs.mwcs_wlen, params.mwcs.mwcs_step,
                    smoothing_half_win,
                    coh_smoothing=params.mwcs.mwcs_coh_smoothing,
                    delay=params.mwcs.mwcs_delay, return_gamma=True)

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
                        ),
                        # phase test of the mwcs_dtt step (mwcs_phase_pvalue)
                        **mwcs_phase_vars(phase, times_coord, t_centers),
                    }
                )
                # flow: Write M, EM, MCOH and the coherencies
                xr_save_mwcs(params.global_.output_folder, lineage_names, step.step_name,
                              station1, station2, components, mov_stack, taxis, ds_out)
                del data, ds_out

        # flow: ? fixed REF missing?
        if missing_ref:
            # flow: Mark the batch Failed
            massive_update_job(db, jobs, "F")
            continue
        # flow: Mark Done, create the mwcs_dtt jobs
        massive_update_job(db, jobs, "D")
        if not batch["params"].global_.hpc:
            propagate_downstream(db, batch)
    _log.end(logger, 'mwcs')
