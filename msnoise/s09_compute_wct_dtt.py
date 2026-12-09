#!/usr/bin/env python
# -*- coding: utf-8 -*-
r""".. _step_wct_dtt:

Wavelet dt/t: dv/v per frequency
================================

Fits, at each frequency, :math:`\delta t / t` to the WCT delays in the coda
window, and gives dv/v, its error and the mean coherence per frequency
(:footcite:t:`Mao2020`).

In fused mode (:confval:`wavelet.wct_compute_dtt` ``Y``, the default) the
wavelet step already did this work and this step has nothing to do. Run it
in standard mode, or to try other ``wavelet_dtt`` parameters on stored WCT
arrays.

Run
---

.. code-block:: sh

    msnoise cc dtt compute-wct-dtt

Parameters
----------

.. msnoise-params:: wavelet_dtt

Also used: :confval:`stack.mov_stack`, :confval:`cc.components_to_compute`.

Outputs
-------

One NetCDF per pair, component and moving stack::

    <output_folder>/<lineage>/wavelet_dtt_N/_output/<mov_stack>/<comp>/<sta1>_<sta2>.nc

Variables ``DTT`` (dt/t, i.e. −dv/v), ``ERR`` and ``COH``, dimensions
``(times, frequency)``. The scalar dv/v per pair and time (average over
:confval:`wavelet_dtt_dvv.dvv_freqmin`–:confval:`wavelet_dtt_dvv.dvv_freqmax`)
is made by the :ref:`dv/v aggregate step <step_dvv>`.

In Python, with ``r`` an :ref:`MSNoiseResult <msnoise_result>`:

.. code-block:: python

    ds = r.get_wct_dtt(pair="BE.UCC.00:BE.MEM.00", components="ZZ",
                       mov_stack=("1D", "1D"))

Check
-----

- ``msnoise cc dtt dvv plot wavelet-dvv``
  (:mod:`msnoise.plots.wavelet_dtt_dvv`).
- Benchmark: :doc:`/notebooks/nb_unit_07_wct`.

.. figure:: /.static/benchmarks/unit_07_dvv_per_frequency.png
   :width: 75%
   :alt: dv/v against frequency: points at 0.1 % below 0.4 Hz and 0.4 % above,
         with a smooth transition around the step of the truth.

   What the benchmark shows (Benchmark 07): a dv/v of 0.1 % below 0.4 Hz and
   0.4 % above. The WCT separates them, smeared over about one independent
   frequency (0.66 octave).

How it works
------------

.. msnoise-flow:: msnoise.s09_compute_wct_dtt.main
   :caption: The worker, drawn from the ``# flow:`` comments in the code
      (:mod:`msnoise.core.flowchart`).

**Lag window.** At frequency :math:`f` (period :math:`T = 1/f`), lags
:math:`t_0 + T \le |t| \le t_0 + T + \max(W, N T)`, with :math:`t_0` =
:confval:`wavelet_dtt.wct_minlag` (after the direct wave,
distance / :confval:`wavelet_dtt.wct_v` + ``wct_minlag``, if
:confval:`wavelet_dtt.wct_lag` is ``dynamic``; single-station pairs:
:confval:`wavelet_dtt.wct_ac_minlag`), :math:`W` =
:confval:`wavelet_dtt.wct_width` (s) and :math:`N` =
:confval:`wavelet_dtt.wct_codacycles`. The extra period keeps the wavelet
(about one period long) in the coda. The window is the same length as the
MWCS and stretching windows, except at low frequencies where it holds at
least :math:`N` periods.

A window of a few periods only (as with ``wct_width = 0``) is short at high
frequency: 5 periods at 2 Hz is 2.5 s of coda. On synthetic correlations
(0.1–1, 0.5–2 and 2–8 Hz, SNR 0.5–3) the dv/v scatter was then 2–8 times
that of MWCS on the same data, and the errors 0.5–0.8 of the scatter. With
30 s the scatter is that of MWCS (1.2 times at 0.5–2 Hz) and the errors
0.8–1.2 of the scatter. A long window at high frequency means larger
delays in periods: the phase-circle fit (``wct_fit = phasor``) handles them
up to about one period. The fit uses the effective lags :math:`t/\kappa`
(``KAPPA``, :mod:`msnoise.s08_compute_wct`): ``WXdt`` keeps its
:math:`1/f` wrap period.

**Weights.** The cross-wavelet amplitude, log-scaled to [0, 1]
(:footcite:t:`Mao2020`), times a coherence weight (as the MWCS weights):

.. math::

    w(f, t) = \frac{\ln|W_{rc}| - \min \ln|W_{rc}|}{\max \ln|W_{rc}| - \min \ln|W_{rc}|}
        \;\sqrt{\frac{R^2}{1 - R^2}}

(:math:`R^2` capped at 0.99),

set to 0 where :math:`R^2 <` :confval:`wavelet_dtt.wct_mincoh` (and, for
the straight-line fits, where :math:`|\delta t| > \epsilon_{max} |t|`,
:math:`\epsilon_{max}` = :confval:`wavelet_dtt.wct_maxdtt`). A frequency with less than
:confval:`wavelet_dtt.wct_min_nonzero` of its window weighted gives NaN.

**Fit on the phase circle.** The WCT delay is a phase,
:math:`\delta t = \phi / 2\pi f`, known modulo one period: it wraps once
:math:`|dv/v|\, t > 1/(2f)` (high frequencies, late lags, large changes).
With :confval:`wavelet_dtt.wct_fit` = ``phasor`` (default) this fit is
used at every frequency; ``auto`` uses it only where a delay within
:math:`\epsilon_{max}` can wrap (:math:`\epsilon_{max}\, t_{max} f \ge
0.5`), the Huber fit below elsewhere.

Noise wraps phases too: at low coherence some phases cross :math:`\pm\pi`,
and a straight-line fit of the wrapped delays is pulled towards zero. On
synthetics at 0.5–2 Hz (dv/v 0.1 %, the same noise for +dv/v and −dv/v),
this fit recovered 1.00 of the dv/v at SNR 0.5 and 1, the Huber fit 0.92
and 0.99 (scatter 0.10 % and 0.087 % at SNR 0.5). On real 1-day stacks with
a known dv/v added (0.5–2 Hz) it recovered 0.99, Huber 0.88. See *Low SNR*
below for what remains. dt/t maximises

.. math::

    J(\epsilon) = \sum_j w_j^2 \cos\big(2\pi f\, (\delta t_j - \epsilon\, t_j)\big),
    \qquad |\epsilon| \le \epsilon_{max},

the von Mises likelihood of the phases, which needs no unwrapping. We start
from the Huber fit of the points that do not wrap (Newton from it) and also
look for the global maximum (grid, 8 steps per wrap, then Newton). The
global one is kept only if :math:`J` is higher by more than the noise of
the difference, :math:`\sqrt{\sum w^4}` times the correlated-samples factor
below; the factor 1 in front of it is empirical. The result is NaN when the
maximum is on :math:`\pm\epsilon_{max}`, or when the residual phases agree
much worse than the coherence says (mean cosine below half the mean
:math:`\sqrt{R^2}`): a dv/v beyond :math:`\epsilon_{max}` leaves such an
alias inside the range. Keep the expected dv/v well inside
:math:`\pm\epsilon_{max}`.

Tests: on synthetics at 2–8 Hz with a 60-period window, dv/v of 1 % was
recovered at 0.98–1.00 (straight-line fits: ~0). On real 1-day stacks
with a known dv/v added (:ref:`test data <test_data>`), the global search
alone found wrong maxima at low coherence; starting from the Huber slope
avoids them. The
error is the sandwich estimate (scatter of the score over the curvature of
:math:`J`). Delays of more than 1–2 periods decorrelate the waveforms: the
coherence, not the fit, then limits the measurement.

**Low SNR.** Measured / true dv/v with the defaults (``phasor``, band
median), on synthetic codas (dv/v 0.1 %, noise in the current only, SNR =
std(coda) / std(noise) in the lag window, the same noise for +dv/v and
−dv/v; 4–8 codas × 100–150 traces, ±0.01):

=========  =======  =====  =====  =====  ========
band (Hz)  SNR 0.5  1      2      5      no noise
=========  =======  =====  =====  =====  ========
0.1–1      0.89     0.97   0.99   1.00   1.00
0.5–2      1.00     1.00   1.00   1.00   1.00
2–8        1.00     1.00   1.00   1.00   1.00
=========  =======  =====  =====  =====  ========

At a given noise, the phase of a point follows a dv/v only partly (as the
phase of a noisy phasor, :math:`1 - e^{-\rho}` on average, :math:`\rho` the
signal-to-noise power): paired (+/−) response 0.99 at :math:`R^2 > 0.9`,
0.95 at 0.85, 0.79 at 0.75, 0.62 at 0.65, 0.47 at 0.55 (0.5–2 Hz). Over
many noise draws the phases are still unbiased on the circle, and the
phasor fit, which needs no unwrapping, keeps that as long as its search
range is wide compared with the scatter of dt/t. At 0.1–1 Hz it is not:
at the lowest frequencies the window holds few periods, dt/t scatters by
about :confval:`wavelet_dtt.wct_maxdtt`, and the maxima beyond it are NaN,
a cut symmetric about zero, not about the true value. With ``wct_maxdtt``
0.1: 0.99 and 1.00 at SNR 0.5 and 1, but 28 % and 9 % more scatter and
errors 0.76 of it. No correction is applied: keep ``wct_maxdtt`` well above
the expected dv/v, and at SNR below 1 read low-frequency dv/v amplitudes
as about 0.9 of the true ones. MWCS: :ref:`step_mwcs_dtt`.

**Noisy reference.** With independent noise in the reference too
(reference SNR 2, 5, 10), the table above holds within 0.01–0.02; at
reference SNR 2 and 0.1–1 Hz it drops by 0.02 at SNR 1. The error includes
the reference noise (reported / actual 0.9–2.0, offset included, as with a
noiseless reference), but the reference noise is common to all moving
stacks: it shifts the whole dv/v curve of the pair (:ref:`step_refstack`,
*Noise in the reference*).

**Straight-line fits.** ``huber`` or ``ls``: at each frequency, through the
origin, with :math:`w` as inverse standard deviations (as the MWCS fit);
``huber`` repeats the fit below with the weights multiplied by the Huber
factor, as in :mod:`msnoise.s06_compute_mwcs_dtt`:

.. math::

    \frac{\delta t}{t}(f) = \frac{\sum_j w_j^2\, t_j\, \delta t_j}{\sum_j w_j^2\, t_j^2},
    \qquad \frac{dv}{v}(f) = -\frac{\delta t}{t}(f).

**Why coherence weights and a robust fit.** At low coherence the phase of a
point is nearly uniform: a delay change moves some points across
:math:`\pm\pi`, so on average they do not follow the change and they pull
dv/v towards zero. With amplitude weights and least squares, a dv/v added to
real 1-day stacks (0.5–2 Hz) was recovered at 0.72 (0.93 on 5-day stacks);
with coherence weights and the Huber fit, 0.84 (0.98), both with the
earlier 5-period window. On synthetics both are unbiased (the noise there
is not heavy-tailed).

**Error.** The standard error of the slope, scaled by the scatter of the
residuals (the weights are relative), assumes independent samples. The WCT
delays are correlated over about

.. math::

    \tau = 2.7\,\sqrt{1 + 4 n_t}\; / f

(the wavelet and the time smoothing :confval:`wavelet.wct_nt`), so the
:math:`n` samples of the fit hold :math:`N = n/(\tau f_s)` independent ones
and the error is multiplied by :math:`\sqrt{\min(\tau f_s, n)\,N/(N-1)}`
(:math:`N/(N-1)`: the residuals of few independent samples underestimate
their scatter; :math:`N \ge 1.5`). The residuals are taken against the
effective lag of each sample (``TEFF``, :mod:`msnoise.s08_compute_wct`), not
:math:`t/\kappa`: the difference is a misfit proportional to dv/v, the
same for every day, not scatter (it made the 2–8 Hz errors 1.5 times too
large for a dv/v of 0.1 %, 2–5 times for 1 %). The band value of the
aggregate step is the mean (median) of the per-frequency errors over
:math:`\sqrt{N_f}`, :math:`N_f` the number of independent frequencies
(:func:`~msnoise.core.signal.wct_independent_frequencies`). On synthetics
(0.1–1, 0.5–2 and 2–8 Hz, SNR 1–10, dv/v 0.01–0.1 %, 30-s window, phasor
and Huber), reported / actual scatter is 0.95–1.1 per frequency and for
the band median and mean. Delays above about one period (dv/v of 1 % at
2–8 Hz) decorrelate the frequencies: the band error is then about 1.4
times the scatter (conservative). With a window of a few periods only the
window holds about two independent samples per frequency and any error
estimate is poor. With the Huber fit, the error is the larger of the
sandwich error and the least-squares one at the Huber slope. Before 2.0
the errors were 5–12 times too small.

**Decorrelated time steps.** A current trace that no longer resembles the
reference (after a large earthquake, a broken sensor) still gives a dt/t
at every frequency, with an error not much larger: its phases are
independent of the reference, and smoothed noise has a coherence of about
0.45, so neither coherence nor error flags it. The time step is kept only
if the phases of all the frequencies fitted agree with one dt/t better
than independent phases would. Score: the coherency
:math:`\gamma = R\,e^{i 2\pi f \delta t}` projected on the phases of one
dt/t,

.. math::

    Z(\epsilon) = \sum_f a_f \sum_j R_j \cos\big(2\pi f\, (\delta t_j - \epsilon\, t_j)\big),
    \qquad |\epsilon| \le \epsilon_{max},

:math:`a_f` the mean coherence of frequency :math:`f` over its noise level
(:func:`~msnoise.core.signal._wct_phase_pvalue`). Its null distribution
is derived, not fitted: for a current trace independent of the
reference, the smoothed cross-spectrum is circular Gaussian; for white
noise through the Morlet wavelet (:math:`\omega_0 = 6`, scale :math:`s`),
:math:`W_x W_y^*/s` at scales :math:`s_a, s_b` has covariance
:math:`\frac{2}{A} e^{-\omega_0^2 (s_a - s_b)^2/A} e^{-\Delta^2/A}`
(:math:`A = s_a^2 + s_b^2`, :math:`\Delta` the lag difference); the time
smoothing (Gaussian, sd :math:`\sqrt{2 n_t}\, s`) turns the last factor
into :math:`(1 + 4 n_t)^{-1/2} e^{-\Delta^2/2V}`,
:math:`V = A\,(1/2 + 2 n_t)`, and the scale smoothing sums it over the
:math:`n_s` octaves (:func:`~msnoise.core.signal._wct_null_rho`). This
gives the correlation :math:`\rho` of :math:`\gamma` across lags and
frequencies, its noise coherence :math:`E_0[R^2]`, and so the variances
of :math:`Z` and :math:`Z'` (phase correlation on noise: model and
Monte Carlo agree within 0.01–0.04). The maximum :math:`u` of
:math:`Z/\sigma_Z` over :math:`\epsilon` is tested with the Rice formula,
:math:`p = Q(u) + \frac{2\epsilon_{max}}{2\pi}\frac{\sigma_{Z'}}{\sigma_Z}
e^{-u^2/2}`. Above :confval:`wavelet_dtt.wct_pmax` (0.05), dt/t and its
error are NaN at every frequency.

Tests. Pure noise, :math:`p \le 0.05`: 3.5–7.0 % of the traces (mean
5.9 %) over 0.1–1, 0.5–2, 2–8 Hz, :math:`n_s` 0.3–1, :math:`n_t` 0.1–1, ``wct_vpo`` 4–12, window
10–60 s (200–600 traces each). Synthetics (30-s window, dv/v 0.1 %):
SNR ≥ 0.5 kept 100 % at 0.1–8 Hz, SNR 0.3 60–100 %; noise-free and kept
values unchanged. Ridgecrest 2019
(0.5–2 Hz; after the M7.1 the daily stacks are decorrelated from the
reference, stretching and MWCS give NaN): 1-day stacks, 94.6 % of the
pre-event days kept (all 38 on which stretching gives a value; the 7
rejected are on the three longest pairs, lag window 35–85 s, where
stretching gives none), 95 % of the post-event days NaN; 5-day stacks,
99 % kept, 91 % NaN.

Kernel: :func:`msnoise.core.signal.compute_wct_dtt`.

**Frequency and depth.** Lower frequencies sample deeper (surface-wave
sensitivity grows with wavelength): dv/v against frequency separates shallow
from deeper changes, which is the point of the wavelet method
(:footcite:t:`Mao2020`).

.. footbibliography::
"""

from .core import log as _log
import time

import numpy as np

from .core.db import connect, get_logger
from .core.stations import get_interstation_distance, get_station_pairs
from .core.workflow import (resilient_worker, labels_for_days, get_next_lineage_batch, is_next_job_for_step, massive_update_job, propagate_downstream)
from .core.compute import compute_wct_dtt_batch, build_wct_dtt_dataset
from .core.io import xr_load_wct, xr_save_wct_dtt


@resilient_worker
def main(loglevel="INFO"):
    """
    Main function to compute dv/v from WCT results using a lineage-based approach.

    Reads accumulated per-pair WCT data written by the ``wavelet`` step and
    computes dv/v for each (component, mov_stack) combination using the
    ``wavelet_dtt`` configuration parameters merged into the lineage.

    Output is stored at::

        <output_folder>/<full_lineage>/_output/<mov_stack>/<comp>/<sta1>_<sta2>.nc
    """
    logger = get_logger('msnoise.wavelet_dtt', loglevel, with_pid=True)
    _log.start(logger, 'wavelet_dtt')

    # Pre-compute interstation distances once (needed for dynamic lag)
    db = connect()
    interstations = {}
    for sta1, sta2 in get_station_pairs(db):
        s1 = "%s_%s" % (sta1.net, sta1.sta)
        s2 = "%s_%s" % (sta2.net, sta2.sta)
        if s1 == s2:
            interstations["%s_%s" % (s1, s2)] = 0.0
        else:
            interstations["%s_%s" % (s1, s2)] = get_interstation_distance(
                sta1, sta2, sta1.coordinates
            )

    # flow: ? next batch To do (one pair, a set of days)
    while is_next_job_for_step(db, step_category="wavelet_dtt"):
        # flow: Claim the batch, mark it In progress
        batch = get_next_lineage_batch(
            db, step_category="wavelet_dtt", group_by="pair_lineage",
            loglevel=loglevel,
        )

        if batch is None:
            time.sleep(np.random.random())
            continue

        jobs = batch["jobs"]
        failed = False   # an unexpected error in the batch: mark it Failed
        pair = batch["pair"]
        days = batch["days"]
        params = batch["params"]
        # lineage_names_upstream ends with the upstream "wavelet" step name,
        # used for xr_load_wct (read).  The full lineage (including wavelet_dtt)
        # is reconstructed via lineage_names_upstream + step.step_name inside
        # xr_save_wct_dtt, yielding: <lineage>/wavelet_dtt_N/_output/...
        lineage_names = batch["lineage_names_upstream"]
        lineage_str = batch["lineage_str"]
        step = batch["step"]
        root = params.global_.output_folder

        logger.debug(
            f"New WCT DTT Job: pair={pair} n_days={len(days)} lineage={lineage_str}"
        )

        station1, station2 = pair.split(":")
        # Respect filter CC/SC/AC flags — skip pair types never computed
        if station1 == station2:
            if not (params.filter.SC or params.filter.AC):
                massive_update_job(db, jobs, "D")  # pair type off: nothing to do
                continue
            components_to_compute = params.cc.components_to_compute_single_station
        else:
            if not params.filter.CC:
                massive_update_job(db, jobs, "D")  # pair type off: nothing to do
                continue
            components_to_compute = params.cc.components_to_compute
        mov_stacks = params.stack.mov_stack

        # DVV computation parameters from the wavelet_dtt step config.
        # Fall back to wavelet-step freq bounds when dtt-specific bounds are unset.
        dtt_freqmin = params.wavelet_dtt.wct_dtt_freqmin
        dtt_freqmax = params.wavelet_dtt.wct_dtt_freqmax

        # Resolve interstation distance for dynamic lag
        n1, s1, _l1 = station1.split(".")
        n2, s2, _l2 = station2.split(".")
        dpair = "%s_%s_%s_%s" % (n1, s1, n2, s2)
        dist = interstations.get(dpair, 0.0)

        # flow: ? each component
        for component in components_to_compute:
            # Skip component types not enabled in filter config
            if station1 == station2:
                _is_ac = len(component) >= 2 and component[0] == component[-1]
                if _is_ac and not params.filter.AC:
                    continue
                if not _is_ac and not params.filter.SC:
                    continue
            # flow: ? each moving stack
            for mov_stack in mov_stacks:
                try:
                    # flow: Read the stored WCT (WXamp, Wcoh, WXdt)
                    ds = xr_load_wct(
                        root, lineage_names, station1, station2, component, mov_stack
                    )
                except FileNotFoundError:
                    # normal when wct_compute_dtt=Y: the wavelet step
                    # already wrote the dt/t
                    logger.debug(
                        f"No WCT file for {pair}/{component}/{mov_stack} "
                        f"(dt/t computed by the wavelet step, or no data)"
                    )
                    continue
                except Exception as e:
                    logger.error(
                        f"Error loading WCT data for {pair}/{component}/{mov_stack}: {e}"
                    )
                    failed = True
                    continue

                freqs = ds.coords["freqs"].values
                taxis = ds.coords["taxis"].values
                times = ds.coords["times"].values

                freq_inx = np.where((freqs >= dtt_freqmin) & (freqs <= dtt_freqmax))[0]
                if freq_inx.size == 0:
                    logger.warning(
                        f"No frequencies in [{dtt_freqmin}, {dtt_freqmax}] Hz "
                        f"for {pair}, skipping"
                    )
                    continue
                freqs_subset = freqs[freq_inx]

                # labels are window ends: keep those using these days' data
                valid_mask = labels_for_days(times, days, mov_stack)

                # Materialise the full 3D WCT arrays once before the time loop
                # so that each ds[var].values[i] is a cheap numpy index, not a
                # repeated lazy read that caches the full array on first access.
                # Consistent with s05's data_arr = data.values pattern.
                wxamp_np = ds["WXamp"].values   # (times, freqs, taxis)
                wcoh_np  = ds["Wcoh"].values
                wxdt_np  = ds["WXdt"].values
                kappa_np = ds["KAPPA"].values if "KAPPA" in ds else None
                teff_np = ds["TEFF"].values if "TEFF" in ds else None
                ds.close()
                del ds

                dates_out = []
                dtt_rows = []
                err_rows = []
                coh_rows = []

                # flow: ? each stack of the batch's days
                for i, t in enumerate(times):
                    if not valid_mask[i]:
                        continue

                    WXamp_i = wxamp_np[i]
                    Wcoh_i  = wcoh_np[i]
                    WXdt_i  = wxdt_np[i]
                    kappa_i = (None if kappa_np is None
                               else kappa_np[i] if kappa_np.ndim == 3 else kappa_np)
                    teff_i = (None if teff_np is None
                              else teff_np[i] if teff_np.ndim == 3 else teff_np)

                    try:
                        # flow: dt/t per frequency: weighted fit of the delays in the lag window (compute_wct_dtt)
                        dtt, err, coh, freqs_subset = compute_wct_dtt_batch(
                            freqs, taxis, WXamp_i, Wcoh_i, WXdt_i,
                            params, dist=dist, kappa=kappa_i, lagmap=teff_i,
                            autocorrelation=(station1 == station2
                                             and component[0] == component[-1]),
                            single_station=(station1 == station2),
                        )
                    except Exception as e:
                        logger.error(
                            f"DVV computation error for {pair}/{component} at {t}: {e}"
                        )
                        failed = True
                        continue

                    dates_out.append(t)
                    dtt_rows.append(dtt)
                    err_rows.append(err)
                    coh_rows.append(coh)

                del wxamp_np, wcoh_np, wxdt_np  # free 3D WCT arrays

                if not dates_out:
                    logger.warning(
                        f"No DTT results for {pair}/{component}/{mov_stack}"
                    )
                    continue

                ds_out = build_wct_dtt_dataset(
                    dates_out, dtt_rows, err_rows, coh_rows, freqs_subset,
                )

                try:
                    # Output path: root/<lineage_names>/<step.step_name>/_output/...
                    # e.g. root/preprocess_1/cc_1/filter_1/stack_1/wavelet_1/wavelet_dtt_1/_output/...
                    # flow: Write DTT, ERR, COH per frequency
                    xr_save_wct_dtt(
                        root, lineage_names, step.step_name,
                        station1, station2, component, mov_stack,
                        taxis, ds_out,
                    )
                    logger.info(
                        f"Saved WCT DTT for {pair}/{component}/{mov_stack} "
                        f"({len(dates_out)} time steps)"
                    )
                except Exception as e:
                    logger.error(
                        f"Error saving WCT DTT for {pair}/{component}/{mov_stack}: {e}"
                    )
                    failed = True

        # flow: Mark Done, create the dv/v aggregate jobs
        if failed:
            logger.error("Errors in this batch (above): its jobs are marked Failed.")
            massive_update_job(db, jobs, "F")
            continue
        massive_update_job(db, jobs, "D")
        if not batch["params"].global_.hpc:
            propagate_downstream(db, batch)

    db.close()
    _log.end(logger, 'wavelet_dtt')
