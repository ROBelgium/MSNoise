r""".. _step_mwcs_dtt:

MWCS dt/t: dv/v from the MWCS delays
====================================

Fits, for each moving stack, a line to the MWCS delays against lag time in
the coda window: the slope is :math:`\delta t/t = -dv/v`
(:footcite:t:`Clarke2011`, extending :footcite:t:`Poupinet1984`; applied to
ambient noise by :footcite:t:`Brenguier2008`). Follows
:mod:`msnoise.s05_compute_mwcs`; the pairs are then combined by the
:ref:`dv/v aggregate step <step_dvv>`.

Run
---

.. code-block:: sh

    msnoise cc dtt compute_mwcs_dtt      # msnoise -t 4 ...: 4 workers

Parameters
----------

.. msnoise-params:: mwcs_dtt

Also used: :confval:`stack.mov_stack`, :confval:`cc.components_to_compute`.

Outputs
-------

One NetCDF per pair, component and moving stack::

    <output_folder>/<lineage>/mwcs_dtt_N/_output/<mov_stack>/<comp>/<sta1>_<sta2>.nc

Variable with dimensions ``(times, keys)``, keys ``m, em`` (slope and error,
free intercept), ``a, ea`` (intercept and error), ``m0, em0`` (slope and
error through the origin) and ``mcoh`` (mean coherence). dv/v is ``-m`` (or
``-m0``), chosen in the aggregate step by
:confval:`mwcs_dtt_dvv.dvv_cc_value` and its siblings.

In Python, with ``r`` an :ref:`MSNoiseResult <msnoise_result>`:

.. code-block:: python

    ds = r.get_mwcs_dtt(pair="BE.UCC.00:BE.MEM.00", components="ZZ",
                        mov_stack=("1D", "1D"))

Check
-----

- ``msnoise cc dtt plot mwcs_dtt_day``: delays against lag and the fitted
  line for one day; ``msnoise cc dtt plot mwcs_dtt_timing``: network-mean
  dt/t against time (:mod:`msnoise.plots.timing`).
- Benchmark: :doc:`/notebooks/nb_unit_05_mwcs`.

.. figure:: /.static/benchmarks/unit_05_dtt_fit.png
   :width: 100%
   :alt: Delay against lag: blue points used in the fit, grey points rejected,
         a red line with an intercept and an orange dashed line through the
         origin.

   What the benchmark shows (Benchmark 05): the windows used (blue) and
   rejected (grey), and the two fits. Truth: dv/v = +0.2 %, clock error
   0.05 s. With an intercept: m = −0.00178 ± 0.00024 (dv/v = +0.18 %), a =
   0.052 ± 0.006 s. Through the origin: m0 = −0.00277 ± 0.00097.

.. figure:: /.static/benchmarks/unit_05_low_snr.png
   :width: 75%
   :alt: Recovered over true dv/v against SNR for four cases; three stay near
         1, the MSNoise 1.x settings with an 80-second lag window fall to 0.58
         at SNR 0.7.

   Recovered over true dv/v against the SNR in the lag window (Benchmark 05).
   The defaults stay between 0.89 and 1.03 down to SNR 0.7. The MSNoise 1.x
   settings with an 80-s lag window fall to 0.58: windows of pure noise pass
   the coherence threshold and pull the fit towards zero.

How it works
------------

.. msnoise-flow:: msnoise.s06_compute_mwcs_dtt.main
   :caption: The worker, drawn from the ``# flow:`` comments in the code
      (:mod:`msnoise.core.flowchart`).

For a homogeneous velocity change the delay grows linearly with lag
(coda-wave interferometry, :footcite:t:`Snieder2002`, :footcite:t:`Snieder2006`):

.. math::

    \delta t(t) = -\frac{dv}{v}\, t + a

Two weighted least-squares fits are made at each time step, with weights
:math:`w_j = 1/e_j` (the MWCS error ``EM`` of window *j*), i.e. inverse
variance :math:`1/e_j^2`:

- through the origin (``m0``), the purest estimate of :math:`-dv/v`:

  .. math::

      \frac{\delta t}{t} = \frac{\sum_j w_j^2\, t_j\, \delta t_j}{\sum_j w_j^2\, t_j^2}

- with a free intercept :math:`a` (``m``, ``a``), which absorbs a constant
  clock error or instrumental offset:

  .. math::

      m = \frac{S\,S_{t\delta} - S_t\,S_\delta}{D}, \quad
      a = \frac{S_{tt}\,S_\delta - S_t\,S_{t\delta}}{D}, \quad
      D = S\,S_{tt} - S_t^2,

  with :math:`S = \sum w_j^2`, :math:`S_t = \sum w_j^2 t_j`,
  :math:`S_{tt} = \sum w_j^2 t_j^2`, :math:`S_\delta = \sum w_j^2 \delta t_j`,
  :math:`S_{t\delta} = \sum w_j^2 t_j \delta t_j`.

**Errors.** The weights are relative: the errors are scaled by the weighted
residuals :math:`\chi^2 = \sum_j w_j^2 r_j^2` over :math:`n` windows,

.. math::

    \sigma_{m_0} = \sqrt{\frac{\chi_0^2}{(n-1)\, S_{tt}}}, \qquad
    \sigma_m = \sqrt{\frac{\chi^2}{n-2}\,\frac{S}{D}}, \qquad
    \sigma_a = \sqrt{\frac{\chi^2}{n-2}\,\frac{S_{tt}}{D}}

(``em0``, ``em``, ``ea``). A fit through two windows is exact: ``m`` and
``em`` are then NaN. Two corrections make them standard deviations:

- **floor**: with few windows the residuals underestimate the scatter, so
  each error is at least the one propagated from the window errors
  ``EM`` (calibrated, :mod:`msnoise.s05_compute_mwcs`), e.g.
  :math:`\sigma_{m_0} \ge S_{tt}^{-1/2}`;
- **overlap**: windows every :confval:`mwcs.mwcs_step` overlap when the
  step is shorter than :confval:`mwcs.mwcs_wlen` and share data: the errors
  are multiplied by :math:`\sqrt{F}`, :math:`F = \sum_k \rho(k\,\Delta)`
  with :math:`\rho` the overlap of the squared tapers of two windows
  :math:`k` steps apart (:math:`F` = 1 without overlap, 3.4 for the
  default 12-s windows every 2 s;
  :func:`~msnoise.core.compute.mwcs_window_overlap`).

Monte Carlo (0.1–8 Hz, SNR 1–10, steps of 1/6 and 1/2 window): reported /
actual scatter 0.9–1.4 (``huber``); before, 0.4–0.8.

A fit needs at least three degrees of freedom: ``m0`` at least 4 valid
windows, ``m`` and ``a`` at least 5; otherwise NaN. With fewer windows the
residuals say nothing about the noise and one window decides the slope: on
real 1-day stacks where only 1–3 windows passed the coherence threshold,
``m`` was far off and its error 5 times too small.

**Robust fit** (:confval:`mwcs_dtt.dtt_fit` = ``huber``, default). The two
fits are repeated ten times with the weights :math:`w_j^2 h_j`, with the
Huber factor (:footcite:t:`Huber1964`)

.. math::

    h_j = \min\left(1,\; \frac{k\, s}{|w_j r_j|}\right), \qquad k = 1.345,
    \qquad s = 1.4826\ \mathrm{median}_j\, |w_j r_j|,

and the errors are the sandwich (M-estimator) errors
:math:`s^2 A^{-1} B A^{-1}`, :math:`A = \sum \psi'(u) x x^T`,
:math:`B = \sum \psi(u)^2 x x^T`. A window far from the
line — a late window near the noise level, a cycle slip — loses weight
instead of pulling the slope; the late windows have the largest lever arm
:math:`t_j^2`, so with ``ls`` a few of them bias dv/v towards zero at low SNR.

**Low SNR: dv/v slightly attenuated.** Measured / true dv/v with the
defaults, on synthetic codas (dv/v 0.1 %, noise in the current only, SNR =
std(coda) / std(noise) in the lag window; 8 codas × 150 traces, the same
noise for +dv/v and −dv/v; ±0.02 at SNR 0.5, ±0.01 at 1, ±0.004 above):

=========  =======  =====  =====  =====  ========
band (Hz)  SNR 0.5  1      2      5      no noise
=========  =======  =====  =====  =====  ========
0.1–1      0.78     0.97   0.99   0.99   1.00
0.5–2      0.88     0.97   0.99   0.99   1.00
2–8        0.95     0.99   1.00   1.00   1.00
=========  =======  =====  =====  =====  ========

At a given noise, the delay of a window follows a dv/v only partly: its
coherent maximum is partly held by the noise, which does not move. Paired
(+/−) response of the windows, against their mean coherence: 0.98–1.0 above
0.85, 0.92–1.0 at 0.8, 0.8–0.97 at 0.7, 0.64–0.90 at 0.6 (it depends on the
band) — as the phase of a noisy phasor, which follows a change by
:math:`1 - e^{-\rho}` on average (:math:`\rho` the signal-to-noise power).
Over many noise draws the delay is still unbiased, but only through rare
large jumps (cycle slips, a jump to another noise maximum); the delay search
(±half a window), ``dtt_maxdtt``, the thresholds and the Huber fit remove
these jumps, and what is left is biased towards zero. The weights
:math:`1/e_j^2` put the fit on the coherent windows: with equal weights,
0.94 at SNR 1 (0.5–2 Hz; 0.84 with ``ls``). A higher ``dtt_mincoh`` does
not help (0.8: 0.96): a window coherent by chance is one where the noise
holds the maximum. Looser thresholds (``dtt_maxdtt`` 0.1, no ``maxerr``,
``mincoh`` 0.5) give 0.87 instead of 0.78 at 0.1–1 Hz, SNR 0.5, with 13 %
more scatter and errors 0.73 of it. No correction is applied: a factor
from the coherence depends on the band and the window (above), and a
coherence lost to a waveform change is not noise. Below SNR 1 (mean window
coherence below about 0.7), read dv/v amplitudes as 0.8–0.95 of the true
ones.

**Noisy reference.** With independent noise in the reference too
(reference SNR 2, 5, 10), the table above holds within 0.01 for reference
SNR 5 and 10; at 2 it drops by up to 0.01 at SNR 1 and above, 0.01–0.05
at SNR 0.5 (``m0``; ``m``: 0.03 and 0.07 at 0.1–1 Hz). ``em0`` and ``em`` include the
reference noise (reported / actual 1.1–2.0, offset included), but the
reference noise is common to all moving stacks: it shifts the whole dv/v
curve of the pair (:ref:`step_refstack`, *Noise in the reference*).

**Physics.** The linear growth of :math:`\delta t` with lag assumes a
velocity change that is the same everywhere the coda waves travel. A local
change gives a delay growing with the time the waves spend in the changed
zone. A clock error translates the whole CCF, direct waves included: the
delay is the same constant at every lag (the intercept :math:`a`), while a
velocity change stretches both sides of the CCF symmetrically
(:footcite:t:`Stehly2007`). A large ``a``, or ``m`` and ``m0`` that differ,
point to a clock problem.

Windows used:

- entirely inside the lag window ``[start, start + dtt_width]`` (a window
  reaching back across zero lag mixes delays of opposite sign and the direct
  wave); ``start`` is :confval:`mwcs_dtt.dtt_minlag` (``dtt_lag = static``)
  or, by default, distance / :confval:`mwcs_dtt.dtt_v` + ``dtt_minlag``
  (``dynamic``); single-station pairs start at
  :confval:`mwcs_dtt.dtt_ac_minlag`;
- coherence ≥ :confval:`mwcs_dtt.dtt_mincoh`, error ``EM`` ≤
  :confval:`mwcs_dtt.dtt_maxerr_cycles` / :math:`f_c` (a phase error in
  cycles at the band centre :math:`f_c = (f_{min} + f_{max})/2`: the same
  value suits any band),
  :math:`|\delta t/t|` ≤
  :confval:`mwcs_dtt.dtt_maxdtt`.

**Decorrelated time steps** (:confval:`mwcs_dtt.dtt_pmax`, 0.05; 0: off).
A current CCF that no longer resembles the reference (after a large
earthquake, a broken sensor) has delays at random, and with short windows or
little coherence smoothing enough of them pass the gates above to give a
dv/v. The time step is kept only if the phases of all the windows of the lag
window, at all frequencies, agree with one dt/t better than those of a
current trace independent of the reference would: the score

.. math::

    Z(\epsilon) = \sum_j \sum_k \mathrm{Re}\,\gamma_{jk}\,
    e^{-2\pi i f_k \epsilon t_j}, \qquad |\epsilon| \le \epsilon_{max},

:math:`\gamma_{jk}` the coherency of window *j* at frequency :math:`f_k`
(one per independent frequency, stored by :mod:`msnoise.s05_compute_mwcs`).
Its null distribution is derived, not fitted: for a current trace of white
noise, :math:`Z` is linear in its samples, so its variance follows from the
reference spectrum of each window, the taper, the phase smoothing and the
overlap of the windows, exactly
(:func:`~msnoise.core.compute.mwcs_phase_pvalue`); only the normalisation
by the measured power of the current window needs a first-order correction.
The maximum of :math:`Z/\sigma_Z` over :math:`\epsilon` is tested with the
Rice formula. Above ``dtt_pmax``, ``m``, ``em``, ``a``, ``ea``, ``m0``,
``em0`` are NaN.

Tests. Pure noise, :math:`p \le 0.05`: 2.5–6.2 % of the traces over
0.1–1, 0.5–2 and 2–8 Hz, ``mwcs_wlen`` 6–30 s, ``mwcs_step`` 1–6 s, phase
smoothing 1–10 bins, ``mwcs_coh_smoothing`` 0–15 (27 settings, 400 traces
and 8 references each). Synthetics: SNR 0.5 kept 96–100 %, SNR ≥ 1 and
noise-free 100 %, with unchanged values. Real data (2019, California,
0.5–2 Hz, 10 pairs; after the M7.1 the daily stacks are decorrelated from
the reference): every pre-event day with an MWCS dv/v kept (1-day and
5-day stacks); 97 % (1-day) and 98 % (5-day) of the post-event days fail
the test. Cost: about 1 ms per row (0.5–2 Hz, 12-s windows; 7 % of the MWCS
step), up to 15 ms at 2–8 Hz with 30-s windows.

The test assumes no clock error: a constant delay :math:`a` turns the phases
by :math:`2\pi f a`, so a clock error of a sizeable fraction of a period can
make a valid day fail.

Kernel: :func:`msnoise.core.compute.mwcs_dtt_fit`.

.. footbibliography::
"""

from .core import log as _log
import time

import numpy as np
import xarray as xr
from .core.db import connect, get_logger
from .core.stations import get_interstation_distance, get_station_pairs
from .core.workflow import (resilient_worker, labels_for_days, get_next_lineage_batch, is_next_job_for_step, massive_update_job, propagate_downstream)
from .core.io import xr_get_mwcs, xr_save_dtt, mwcs_phase_from_dataset
from .core.compute import coda_lag_start, mwcs_dtt_fit, lag_sides
from .core.rotation import components_with_rotated, is_rotated_only


@resilient_worker
def main(loglevel="INFO"):
    """Worker of ``msnoise cc dtt compute_mwcs_dtt``: fits dt/t on the MWCS delays (coda lag windows, coherence and error masks) for each pair and day.

    Runs until no job of the category is To do. Wrapped by
    :func:`~msnoise.core.workflow.resilient_worker`: a batch that raises is
    marked Failed and the worker continues.
    """
    logger = get_logger('msnoise.mwcs_dtt', loglevel, with_pid=True)
    _log.start(logger, 'mwcs_dtt')
    db = connect()


    interstations = {}
    for sta1, sta2 in get_station_pairs(db):
        s1 = "%s_%s" % (sta1.net, sta1.sta)
        s2 = "%s_%s" % (sta2.net, sta2.sta)
        if s1 == s2:
            interstations["%s_%s" % (s1, s2)] = 0.0
        else:
            interstations["%s_%s" % (s1, s2)] = get_interstation_distance(sta1,
                                                                          sta2,
                                                                          sta1.coordinates)

    # flow: ? next batch To do (one pair, a set of days)
    while is_next_job_for_step(db, step_category="mwcs_dtt"):
        logger.debug("Getting the next batch")
        # flow: Claim the batch, mark it In progress
        batch = get_next_lineage_batch(db, step_category="mwcs_dtt", group_by="pair_lineage", loglevel=loglevel)
        if batch is None:
            time.sleep(np.random.random())
            continue

        jobs = batch["jobs"]
        pair = batch["pair"]
        days = batch["days"]
        params = batch["params"]
        lineage_names = batch["lineage_names_upstream"]
        lineage_str = batch["lineage_str"]
        step = batch["step"]

        logger.debug(f"New MWCS-DTT Job: pair={pair} n_days={len(days)} lineage={lineage_str}")

        mov_stacks = params.stack.mov_stack


        netsta1, netsta2 = pair.split(':')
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
            
        n1, s1, l1 = netsta1.split(".")
        n2, s2, l2 = netsta2.split(".")
        # todo, include location code for computing distances?
        dpair = "%s_%s_%s_%s" % (n1, s1, n2, s2)
        dist = interstations[dpair] if dpair in interstations else 0.0
        logger.debug(
            "There are DTT jobs for some days to recompute for %s" % pair)
        # flow: ? each component
        for components in components_to_compute:
            # Skip component types not enabled in filter config
            if station1 == station2:
                _is_ac = len(components) >= 2 and components[0] == components[-1]
                if _is_ac and not params.filter.AC:
                    continue
                if not _is_ac and not params.filter.SC:
                    continue
            # flow: ? each moving stack
            for mov_stack in mov_stacks:
                # flow: Read the MWCS delays (M, EM, MCOH)
                try:
                    ds = xr_get_mwcs(params.global_.output_folder, lineage_names,
                                     station1, station2, components, mov_stack)
                except FileNotFoundError as fullpath:
                    if is_rotated_only(params, components):
                        logger.warning("%s:%s %s %s: no MWCS (no rotated stack); "
                                       "skipped." % (station1, station2,
                                                     components, mov_stack))
                    else:
                        logger.error("FILE DOES NOT EXIST: %s, skipping" % fullpath)
                    continue

                # ── Time filtering ───────────────────────────────────────
                mask = labels_for_days(ds.coords["times"].values, days, mov_stack)
                ds = ds.isel(times=mask)
                # rows without a measurement are kept (NaN): the dv/v
                # reconstruction of a rolling reference counts rows
                if ds.sizes["times"] == 0:
                    continue

                # ── Extract per-key arrays: shape (times, taxis) ─────────
                da = ds["MWCS"]  # dims: (times, taxis, keys)
                M    = da.sel(keys="M").values.copy()     # (times, taxis)
                EM   = da.sel(keys="EM").values.copy()
                MCOH = da.sel(keys="MCOH").values.copy()
                tArray = da.coords["taxis"].values        # (taxis,)
                times  = ds.coords["times"].values
                phase = mwcs_phase_from_dataset(ds)
                ds.close()  # release lazy file handle — all needed data is now in numpy

                # ── Lag window + weighted regressions (core kernel) ──────
                # flow: Lag window: dtt_minlag (after the direct wave if dtt_lag = dynamic), width dtt_width
                start = coda_lag_start(params.mwcs_dtt.dtt_lag,
                                       params.mwcs_dtt.dtt_minlag,
                                       params.mwcs_dtt.dtt_v, dist,
                                       single=station1 == station2,
                                       ac_minlag=params.mwcs_dtt.dtt_ac_minlag)
                # flow: Keep windows inside it with coherence, error and |dt/t| within limits; weighted (robust) fits with and without intercept (mwcs_dtt_fit)
                # dtt_maxerr_cycles: delay error limit as a fraction of a
                # period at the centre of the MWCS band (a phase error)
                _fc = 0.5 * (float(params.mwcs.freqmin) + float(params.mwcs.freqmax))
                maxerr_s = float(params.mwcs_dtt.dtt_maxerr_cycles) / _fc
                fit = mwcs_dtt_fit(
                    M, EM, MCOH, tArray, start=start,
                    width=params.mwcs_dtt.dtt_width,
                    wlen=float(params.mwcs.mwcs_wlen),
                    sides=lag_sides(params.mwcs_dtt.dtt_sides, station1,
                                    station2, components),
                    mincoh=params.mwcs_dtt.dtt_mincoh,
                    maxerr=maxerr_s,
                    maxdtt=params.mwcs_dtt.dtt_maxdtt,
                    fit=params.mwcs_dtt.dtt_fit,
                    gamma=phase,
                    pmax=float(getattr(params.mwcs_dtt, "dtt_pmax", 0.05) or 0))
                good = fit["good"]
                m_all, em_all = fit["m"], fit["em"]
                a_all, ea_all = fit["a"], fit["ea"]
                m0_all, em0_all = fit["m0"], fit["em0"]
                mcoh_all = fit["mcoh"]

                # ── All rows, NaN where the fit failed (rows must not go
                # missing: the rolling-reference reconstruction counts them)
                out_mask   = np.ones_like(good, dtype=bool)
                out_times  = times[out_mask]
                m_vals     = m_all[out_mask]
                em_vals    = em_all[out_mask]
                a_vals     = a_all[out_mask]
                ea_vals    = ea_all[out_mask]
                m0_vals    = m0_all[out_mask]
                em0_vals   = em0_all[out_mask]
                mcoh_vals  = mcoh_all[out_mask]

                if len(out_times) == 0:
                    continue
                del M, EM, MCOH, fit

                # ── Build output Dataset ─────────────────────────────────
                out_times = np.array(out_times)
                ds_out = xr.Dataset(
                    {
                        "DTT": xr.DataArray(
                            np.column_stack([m_vals, em_vals, a_vals,
                                            ea_vals, m0_vals, em0_vals,
                                            mcoh_vals]),
                            dims=["times", "keys"],
                            coords={
                                "times": out_times,
                                "keys":  ["m", "em", "a", "ea", "m0", "em0",
                                          "mcoh"],
                            },
                        )
                    }
                )
                # flow: Write m, em, a, ea, m0, em0, mcoh
                xr_save_dtt(params.global_.output_folder, lineage_names, step.step_name,
                            station1, station2, components, mov_stack, ds_out)
                del m_vals, em_vals, a_vals, ea_vals, m0_vals, em0_vals, mcoh_vals
                del out_times, ds_out

        # flow: Mark Done, create the dv/v aggregate jobs
        massive_update_job(db, jobs, "D")
        if not batch["params"].global_.hpc:
            propagate_downstream(db, batch)

    _log.end(logger, 'mwcs_dtt')
