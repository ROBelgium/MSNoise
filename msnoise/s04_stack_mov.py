r""".. _step_stack:

Moving stacks
=============

Averages the daily :term:`CCFs <CCF>` over moving windows: for each ``(window, step)`` in
:confval:`stack.mov_stack`, e.g. ``('7D', '1D')``, a 7-day stack every day.
These stacks are what the dv/v steps compare with the reference (built by
:mod:`msnoise.s04_refstack`, a sibling step).

Run
---

.. code-block:: sh

    msnoise cc stack                     # msnoise -t 4 cc stack: 4 workers

Done jobs create the reference job and the MWCS / stretching / wavelet jobs
for the new days.

Parameters
----------

.. msnoise-params:: stack

Also used: :confval:`cc.components_to_compute`, :confval:`cc.keep_all`,
:confval:`cc.corr_duration`.

**Rerun after a change of these parameters:** ``msnoise reset stack -a -d``, then ``msnoise utils run-workflow`` (:ref:`reprocess_data`).

Outputs
-------

One NetCDF per pair, component and moving stack::

    <output_folder>/<lineage>/stack_N/_output/<mov_stack>/<comp>/<sta1>_<sta2>.nc

Variable ``CCF`` with dimensions ``(times, taxis)``; ``times`` are the stack
labels (:ref:`concepts_time_labels`).

In Python, with ``r`` an :ref:`MSNoiseResult <msnoise_result>`:

.. code-block:: python

    ds = r.get_ccf(pair="BE.UCC.00:BE.MEM.00", components="ZZ",
                   mov_stack=("7D", "1D"))

Check
-----

- ``msnoise cc plot interferogram STA1 STA2``: stacks against time; gaps and
  sudden changes show at once (:mod:`msnoise.plots.interferogram`).
- Benchmark: :doc:`/notebooks/nb_unit_04_moving_stacks` (moving windows and
  labels).
- Stacking methods against a known answer, and how a CCF converges with the
  number of windows on real records: :doc:`/notebooks/nb_tutorial_stacking`.

.. figure:: /.static/benchmarks/unit_04_labels.png
   :width: 100%
   :alt: A step-shaped black line of daily dv/v, with markers for the 1-day,
         2-day and 12-hour moving stacks placed at the end of their windows.

   What the benchmark shows (Benchmark 04): dv/v of each moving stack, placed at
   its label, against the daily dv/v the records were built with (black). The
   label is the end of the window: the 1-day stack labelled 2024-01-03 holds
   2024-01-02. Measured and expected values agree within 0.01 %.

How it works
------------

.. msnoise-flow:: msnoise.s04_stack_mov.main
   :caption: The worker, drawn from the ``# flow:`` comments in the code
      (:ref:`flow_charts`).

For each window, the daily CCFs (or the per-window CCFs with
:confval:`cc.keep_all`) falling in it are stacked with
:confval:`stack.stack_method` (below). The stack of window :math:`W` ending at
label :math:`t` is

.. math::

    s_t(\tau) = \operatorname{stack}\{\, d_j(\tau) : t - W < t_j \le t \,\},

so a label is the end of its window (:ref:`concepts_time_labels`); one stack
every step. By default a stack needs one CCF only: a ``30D`` stack after a
long gap may rest on a single day, with the noise of one day. With
:confval:`cc.keep_all` = N the rows are the daily CCFs: a day with one window
weighs as much as a full day.
:confval:`stack.mov_min_coverage` sets the fraction of the windows (or days)
a stack needs to be kept, e.g. 0.5.
Stacks are labelled on days with CCFs only: a window that ends on a day
without data (inside a gap) gives no stack, even if earlier days of the
window have CCFs. The first stack after a gap ends on its first day of data.

**Wiener filter** (:confval:`stack.wienerfilt`, :footcite:t:`Hadziioannou2011`;
related: the SVD-based filter of :footcite:t:`Moreau2017`, not implemented). Before stacking, the image of the CCFs
:math:`d(t_j, \tau)` (date × lag) is filtered with an adaptive 2-D Wiener
filter over a box of :math:`M \times N` samples
(:confval:`stack.wiener_mlen` × :confval:`stack.wiener_nlen`):

.. math::

    \hat{d} = \mu + \frac{\max(\sigma^2 - \nu^2,\, 0)}{\sigma^2}\,(d - \mu),

with :math:`\mu` and :math:`\sigma^2` the local mean and variance in the box
and :math:`\nu^2` the noise variance (the mean of the local variances). Where
the local variance is close to the noise, the CCF is replaced by its local
mean; where a coherent arrival stands out, it is kept. Up to
:confval:`stack.wiener_maxgap` missing windows (or days) are bridged; a
longer gap splits the image, and each block is filtered on its own, so CCFs
on both sides of a long gap are never mixed. Missing rows stay missing; a
row with some NaN values is left unfiltered.
:confval:`stack.wiener_mode` ``adaptive`` (default) uses a centred odd box
with reflected edges (:func:`~msnoise.core.signal.wiener2d`); ``scipy``
(MSNoise 1.x) uses ``scipy.signal.wiener``, whose even boxes (the default
48 windows × 10 lags) shift the output by half a cell, +0.025 s in lag and
15 min in time, and whose zero-padded edges pull the ends down.

The box is centred: a CCF is smoothed with the windows after it as well
(half of :confval:`stack.wiener_mlen`, 12 h by default), so a sudden change
shows up that much before its time label.

.. _stacking_methods:

Stacking methods
----------------

MSNoise has three stacking methods, set by :confval:`stack.stack_method`
(and :confval:`refstack.stack_method` for the reference). Each turns
:math:`N` daily CCFs :math:`\{d_j(t)\}_{j=1}^{N}` into one trace.

Linear stack
~~~~~~~~~~~~

The arithmetic mean:

.. math::

   s(t) = \frac{1}{N} \sum_{j=1}^{N} d_j(t)

Incoherent noise decreases as :math:`1/\sqrt{N}`. It is the fastest method
and the simplest to interpret. It does not reduce the large transients
(earthquakes, instrument glitches) left after preprocessing.

Set ``stack_method = linear`` in the stack or refstack config set.

Phase-weighted stack (``pws``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

From :footcite:t:`Schimmel1997`. Each sample is weighted by the
instantaneous *phase coherence* :math:`c(t)` of the analytic signal across
all traces:

.. math::

   c(t) = \frac{1}{N} \left|
       \sum_{j=1}^{N} e^{i\,\phi_j(t)}
   \right|, \qquad c(t) \in [0,\,1]

where :math:`\phi_j(t) = \arg\!\bigl(d_j(t) + i\,\mathcal{H}\{d_j\}(t)\bigr)`
is the instantaneous phase of trace :math:`j` obtained via the Hilbert
transform :math:`\mathcal{H}`. The coherence is smoothed with a boxcar
window of ``pws_timegate`` seconds and then raised to the power
:math:`v` = ``pws_power``:

.. math::

   s(t) = \frac{1}{N} \sum_{j=1}^{N} d_j(t) \cdot c(t)^v

Incoherent transients produce random instantaneous phases across traces, so
:math:`c(t) \approx \sqrt{\pi/(4N)}` at those times (0.34 for 7 traces, 0.13
for 48): the more traces, the stronger the reduction. Coherent arrivals give
:math:`c(t) \approx 1` and are kept.

Practical notes:

- ``pws_timegate`` (default 10 s) controls the width of the boxcar
  smoothing of :math:`c(t)` before the power is taken. Shorter gates
  follow rapid phase changes. Longer gates give a smoother weight, more
  stable with few traces.
- ``pws_power`` (default 2): higher values increase selectivity at the cost
  of amplitude fidelity on weak coherent arrivals.

Time-frequency phase-weighted stack (``tfpws``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The time-frequency version of PWS, from :footcite:t:`Schimmel2007`. The
phase coherence is computed at each scale of a continuous wavelet transform
(CWT), which gives a coherence map :math:`c(a, t)` over scale and time.

A complex Morlet wavelet is used:

.. math::

   \psi_{s}(t) =
       \frac{1}{\pi^{1/4}\sqrt{s}}\,
       e^{i\omega_0 t/s}\,
       e^{-t^2/(2s^2)}, \qquad \omega_0 = 5

Scales :math:`\{s_k\}` are log-spaced between ``freqmin`` and ``freqmax``
(from the filter config set above the stack), with the scale-frequency
relation :math:`s_k = \omega_0 f_s / (2\pi f_k)`.

The phase coherence at each (scale, lag) point is:

.. math::

   c(s_k, t) = \frac{1}{N} \left|
       \sum_{j=1}^{N} e^{i\,\arg\mathcal{W}_j(s_k,\,t)}
   \right|

where :math:`\mathcal{W}_j(s_k, t)` is the CWT coefficient of trace
:math:`j`. Averaging over the :math:`A` = ``tfpws_nscales`` scales and
raising to the power :math:`v` gives the weight of each lag:

.. math::

   w(t) = \left[
       \frac{1}{A} \sum_{k=1}^{A} c(s_k,\,t)
   \right]^{v}

The final stack is:

.. math::

   s(t) = \frac{1}{N} \sum_{j=1}^{N} d_j(t) \cdot w(t)

The weights of all scales are averaged into one weight per lag (see the
notes of :func:`~msnoise.core.signal.tfpws_stack`): this implementation
cannot keep one band while suppressing another, so it is a scale-averaged
PWS rather than the full time-frequency weighting of
:footcite:t:`Schimmel2007`. :footcite:t:`Romero2018` used tf-PWS for
autocorrelations at 3–18 Hz.

Practical notes:

- ``tfpws_nscales`` (default 20): more scales give a finer frequency
  sampling, with memory (:math:`A \times T` complex values) and computing
  time in proportion.
- ``pws_power`` is shared with the ``pws`` method (default 2).
- ``freqmin`` and ``freqmax`` come from the filter set above this stack.

Comparison
~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 20 20 20 20 20

   * - Method
     - Amplitude sensitivity
     - Frequency selectivity
     - Compute cost
     - Best for
   * - ``linear``
     - High
     - None
     - Lowest
     - Dense arrays, clean data
   * - ``pws``
     - Low
     - None (time-domain)
     - Low
     - General use, impulsive noise
   * - ``tfpws``
     - Low
     - Scale-averaged
     - Moderate
     - Not validated

.. footbibliography::
"""
from .core import log as _log
import math
import time

import numpy as np
import pandas as pd
import xarray as xr
from .core.db import connect, get_logger
from .core.workflow import (resilient_worker, get_t_axis, claimed_batches, finish_batch)
from .core.signal import validate_stack_data, min_rows, rolling_stack, resample_stack
from .core.io import ccf_common_times, xr_load_ccf_for_stack, xr_save_ccf
from .core.rotation import rotation_base_comps
from .core.signal import wiener_filt




def resample_mean(ds, seconds, right=True, var="CCF"):
    """NaN-mean of *ds[var]* (times × taxis) in bins of *seconds* from the
    epoch, every bin from the first to the last (empty ones NaN): the same as
    ``ds.resample(times=..., origin="epoch").mean()`` with ``label`` and
    ``closed`` both ``"right"`` (*right*) or ``"left"``, without xarray's
    one isel + reduce per bin (22 000 calls on a month of 30-min windows).
    """
    t = ds["times"].values.astype("datetime64[ns]").astype(np.int64)
    step = int(round(float(seconds) * 1e9))
    b = -((-t) // step) if right else t // step       # bin index
    x = ds[var].values
    order = None if np.all(b[1:] >= b[:-1]) else np.argsort(b, kind="stable")
    if order is not None:
        b, x = b[order], x[order]
    starts = np.flatnonzero(np.r_[True, b[1:] != b[:-1]])
    out = np.full((int(b[-1] - b[0]) + 1, x.shape[1]), np.nan, dtype=x.dtype)
    if starts.size == b.size:               # one row per bin: the row itself
        out[b - b[0]] = x
    else:
        ok = ~np.isnan(x)
        sums = np.add.reduceat(np.where(ok, x, 0), starts, axis=0)
        cnt = np.add.reduceat(ok, starts, axis=0, dtype=np.int64)
        with np.errstate(invalid="ignore", divide="ignore"):
            out[b[starts] - b[0]] = np.where(cnt > 0, sums / cnt, np.nan)
    times = ((np.arange(b[0], b[-1] + 1)) * step).astype("datetime64[ns]")
    return xr.Dataset({var: (["times", "taxis"], out)},
                      coords={"times": times, "taxis": ds["taxis"].values},
                      attrs=ds.attrs)


def sample_rolled_stack(xx, mov_sample):
    """Sample a rolled (moving-window) stack every *mov_sample*.

    *xx* holds one row per CC window (or day), labelled by the window END,
    each row being the stack of the ``mov_rolling`` period that ends there.
    The output at label ``L`` is the last row of the bin
    ``(L - mov_sample, L]``, i.e. the stack of the ``mov_rolling`` period
    ending at ``L``: the same labelling as the ``mov_rolling ==
    mov_sample`` branch.

    (``resample(...).asfreq()`` must not be used here: when downsampling,
    xarray returns the *mean* of each bin, which widens the effective window
    to ``mov_rolling + mov_sample`` and shifts it earlier.)
    """
    return (xx.resample(times=mov_sample, label="right", closed="right",
                        origin="epoch")
              .last(skipna=False)
              .dropna("times", how="all"))

def _padded_days(days, mov_stacks, wienerfilt, wiener_mlen):
    """Days to read for a batch, so that every stack it writes is complete.

    Each day needs the days of the longest window before it and, for a step
    longer than a day, the days up to the end of its step. The Wiener filter
    adds margins: ``wiener_mlen`` on both sides is filtered again and saved,
    ``wiener_mlen`` more is read against the edge effects.

    :returns: ``(all_days, own_days)``: the days to read, and the days whose
        stacks are saved (:func:`_own_labels`).
    """
    day = np.timedelta64(1, "D")
    n_days = lambda span: math.ceil(pd.to_timedelta(span) / pd.Timedelta(day))
    window = max(1, *(n_days(w) for w, _ in mov_stacks))
    margin = n_days(wiener_mlen) if wienerfilt else 0

    def around(d, before, after):
        return np.unique(d[:, None] + np.arange(-before, after + 1) * day)

    days = np.unique(np.asarray([str(d)[:10] for d in days], dtype="datetime64[D]"))
    own = around(days, margin, margin)
    all_days = [around(own, window + margin, margin)]
    for _, step in mov_stacks:
        if pd.to_timedelta(step) > pd.Timedelta(day):
            for d in own:
                end = pd.Timestamp(d + day).ceil(step).ceil("D").to_datetime64()
                all_days.append(np.arange(d, end.astype("datetime64[D]")))
    return np.unique(np.concatenate(all_days)), own


def _own_labels(labels, step, own_days):
    """Mask of the stack *labels* to save: a day of *own_days* is in the last
    *step* before the label (its window END)."""
    labels = np.asarray(labels, dtype="datetime64[ns]")
    own = np.asarray(own_days, dtype="datetime64[ns]")
    last = np.searchsorted(own, labels, side="left") - 1      # last day before the label
    end = own[np.maximum(last, 0)] + np.timedelta64(1, "D")
    return (last >= 0) & (end > labels - pd.to_timedelta(step).to_timedelta64())


def wiener_row_seconds(params):
    """Spacing (s) of the rows the Wiener filter sees.

    keep_all: the CC windows binned to ``corr_duration`` (resample_mean),
    whatever the CC ``overlap``; otherwise days.
    """
    return float(params.cc.corr_duration) if params.cc.keep_all else 86400.0

@resilient_worker
def main(stype, loglevel="INFO"):
    """Computes the REF/MOV stacks.

    Parameters
    ----------
    stype : {'mov', 'ref'}
        Defines which of the REF or Moving-window stacks must be exported

    """
    logger = get_logger('msnoise.stack', loglevel, with_pid=True)
    _log.start(logger, 'stack')
    db = connect()


    # flow: ? next batch To do (one pair, a set of days)
    for batch in claimed_batches(db, "stack",
                                 group_by="pair_lineage", loglevel=loglevel):
        # flow: Claim the batch, mark it In progress
        pair = batch["pair"]
        days = batch["days"]
        params = batch["params"]
        lineage_names = batch["lineage_names_upstream"]
        lineage_str = batch["lineage_str"]
        step = batch["step"]

        logger.debug(f"New STACK Job: pair={pair} n_days={len(days)} lineage={lineage_str}")

        taxis = get_t_axis(params)

        mov_stacks   = params.stack.mov_stack
        stack_method = params.stack.stack_method
        stack_kwargs = dict(
            stack_method=stack_method,
            pws_timegate=params.stack.pws_timegate,
            pws_power=params.stack.pws_power,
            goal_sampling_rate=params.cc.cc_sampling_rate,
            freqmin=params.filter.freqmin,
            freqmax=params.filter.freqmax,
            tfpws_nscales=params.stack.tfpws_nscales,
        )
        if stack_method != "linear":
            logger.info(f"Moving stack: stack_method={stack_method!r}")
        wiener_mlen = params.stack.wiener_mlen
        wiener_nlen = params.stack.wiener_nlen
        wienerfilt = params.stack.wienerfilt
        wiener_mode = params.stack.wiener_mode
        wiener_N = max(1, int(pd.to_timedelta(wiener_nlen).total_seconds() * params.cc.cc_sampling_rate))

        if wienerfilt:
            logger.info('Wiener filter enabled, will apply to CCFs before stacking')

        logger.debug(
            "There are STACKS jobs for some days to recompute for %s" % pair)

        sta1, sta2 = pair.split(':')
        if sta1 == sta2:
            components_to_compute = params.cc.components_to_compute_single_station
        else:
            components_to_compute = params.cc.components_to_compute

        # flow: Add the days that complete the windows (and Wiener filter margins)
        all_days, own_days = _padded_days(days, mov_stacks, wienerfilt, wiener_mlen)
        all_days = list(pd.DatetimeIndex(all_days).to_pydatetime())
        _common_cache = {}
        # flow: ? each component
        for components in components_to_compute:
            logger.debug(f'Processing {pair} {components} moving stacks')

            # rotation on: only the windows present on all nine Z/E/N pairs,
            # so that the rotated tensor combines the same time spans
            _rot = rotation_base_comps(params, components_to_compute)
            keep = None
            if components in _rot:
                _key = (tuple(str(d) for d in all_days),)
                if _common_cache.get("key") != _key:     # once per pair and days
                    _common_cache.update(key=_key, times=ccf_common_times(
                        params.global_.output_folder, lineage_names, sta1, sta2, _rot, all_days))
                keep = _common_cache["times"]
            # flow: Read the daily (or per-window, keep_all) CCFs
            if params.cc.keep_all:
                # Always use the eager loader: opens each file once,
                # reads float32 data directly, single numpy concat.
                # A lazy/dask path (open_mfdataset) opens every file
                # twice on GPFS (once for timestamp metadata, once for data) and
                # gains no I/O parallelism due to HDF5's global thread lock —
                # slower in practice despite lower peak RAM.
                _t0 = time.time()
                c = xr_load_ccf_for_stack(params.global_.output_folder, lineage_names,
                                          sta1, sta2, components, all_days,
                                          keep_times=keep)
                logger.debug(f"  [timing] load CCF ({len(all_days)} days): {time.time()-_t0:.2f}s")
                if not len(c):
                    logger.warning("No data found for %s-%s" % (sta1, sta2))
                    continue
                _t0 = time.time()
                # rows labelled by window END (s03): bins (b - cd, b]
                dr = resample_mean(c, params.cc.corr_duration, right=True)
                c.close()
                del c  # free raw CCF data — dr is all we need from here
                dr = dr.compute()
                logger.debug(f"  [timing] resample+compute → dr {dr['CCF'].shape}: {time.time()-_t0:.2f}s")

            else:
                # keep_all=N: the daily stacks (keep_days) are the input
                _t0 = time.time()
                c = xr_load_ccf_for_stack(params.global_.output_folder, lineage_names,
                                          sta1, sta2, components, all_days,
                                          keep_times=keep)
                if not len(c):
                    logger.warning("No data found for %s-%s" % (sta1, sta2))
                    continue
                logger.debug(f"  [timing] load CCF keep_days ({len(all_days)} days): {time.time()-_t0:.2f}s")
                _t0 = time.time()
                dr = resample_mean(c, 86400, right=False)
                # daily files are labelled by their day (start): relabel by
                # the day's END, like the windows of the keep_all path
                dr = dr.assign_coords(times=dr.times + np.timedelta64(1, "D"))
                c.close()
                del c  # free raw CCF data — dr is all we need from here
                dr = dr.compute()
                logger.debug(f"  [timing] resample+compute → dr {dr['CCF'].shape}: {time.time()-_t0:.2f}s")

            # flow: ? wienerfilt?
            if wienerfilt:
                # flow: Wiener filter on the CCFs (lag × day)
                _t0 = time.time()
                # the time window M is counted in rows of that spacing
                _row_s = wiener_row_seconds(params)
                _M = max(1, int(round(pd.to_timedelta(wiener_mlen).total_seconds() / _row_s)))
                # up to wiener_maxgap missing rows are bridged; a longer gap
                # splits, each block filtered on its own
                dr = wiener_filt(dr, _M, wiener_N,
                                 pd.to_timedelta((params.stack.wiener_maxgap + 0.5) * _row_s, unit="s"),
                                 mode=wiener_mode,
                                 row_spacing=pd.to_timedelta(_row_s, unit="s"),
                                 segment_by_time=True)
                logger.debug(f"  [timing] wiener_filt: {time.time()-_t0:.2f}s")

            # Validate the resampled stack (dr), not the raw windowed data (c).
            # dr is what gets saved — it's smaller, already averaged, and the
            # NaN fraction here is what actually matters for downstream steps.
            is_valid, message = validate_stack_data(dr, "moving")
            if not is_valid:
                logger.error(f"Invalid moving stack data for {sta1}:{sta2}-{components}: {message}")
                del dr
                continue
            elif "Warning" in message:
                logger.warning(f"{sta1}:{sta2}-{components}: {message}")

            min_cov = params.stack.mov_min_coverage
            # no stack ends on a day without CCFs (Wiener margins in a gap)
            _rows_ok = dr["CCF"].notnull().any("taxis").values
            _data_days = (dr["times"].values[_rows_ok]
                          - np.timedelta64(1, "ns")).astype("datetime64[D]")
            own_days_c = own_days[np.isin(own_days, _data_days)]
            # flow: ? each moving stack (window, step)
            for mov_stack in mov_stacks:
                mov_rolling, mov_sample = mov_stack
                _t0 = time.time()

                # flow: ? window = step?
                if mov_rolling == mov_sample:
                    # origin="epoch": a fixed label grid. The default
                    # (start_day) anchors the bins at the first loaded day,
                    # so steps longer than a day ('5D') got another grid in
                    # every job batch, and both were merged in one file.
                    # flow: Stack consecutive windows (stack_method)
                    xx = resample_stack(
                        dr, mov_sample, min_cov,
                        params.cc.corr_duration if params.cc.keep_all else 86400.0,
                        **stack_kwargs)
                else:
                    # flow: Rolling stack over the window (stack_method), sampled every step
                    mov_rolling = pd.to_timedelta(mov_rolling).total_seconds()
                    if params.cc.keep_all:
                        duration_to_windows = mov_rolling / params.cc.corr_duration
                    else:
                        duration_to_windows = mov_rolling / 86400.0
                    if not duration_to_windows.is_integer():
                        logger.warning("Moving stack %s: window not a multiple of the CC windows, rounded down" % (mov_stack,))
                    duration_to_windows = int(max(1, math.floor(duration_to_windows)))
                    # rolling_stack: O(N) for linear, O(N×W) for pws/tfpws.
                    # xarray rolling is O(N×W) when NaN handling disables
                    # its cumsum fast-path; rolling_mean_nan avoids that.
                    # only the rows the sampling keeps (the last of each
                    # step) are computed, for every stack method
                    _ix = xr.Dataset({"i": ("times", np.arange(dr.sizes["times"], dtype=float))},
                                     coords={"times": dr["times"]})
                    _rows = sample_rolled_stack(_ix, mov_sample)["i"].values
                    _rows = _rows[np.isfinite(_rows)].astype(int)
                    rolled = rolling_stack(
                        dr["CCF"].values, duration_to_windows,
                        min_periods=min_rows(min_cov, duration_to_windows),
                        rows=_rows,
                        **stack_kwargs,
                    )
                    xx = xr.Dataset(
                        {"CCF": (dr["CCF"].dims, rolled)},
                        coords=dr["CCF"].coords,
                    )
                    xx = sample_rolled_stack(xx, mov_sample)

                logger.debug(f"  [timing] rolling/resample {mov_stack}: {time.time()-_t0:.2f}s  shape={xx['CCF'].shape}")
                # flow: Drop the labels of the added days
                xx_cleaned = xx.isel(times=_own_labels(xx.times.values, mov_sample, own_days_c))

                _t0 = time.time()
                # flow: Write the stacks
                xr_save_ccf(params.global_.output_folder, lineage_names, step.step_name,
                            sta1, sta2, components, mov_stack, taxis, xx_cleaned, overwrite=False)
                logger.debug(f"  [timing] save {mov_stack}: {time.time()-_t0:.2f}s")
                del xx, xx_cleaned

            del dr          # free resampled CCF dataset before next component

        # flow: Mark Done, create the reference and dv/v jobs
        finish_batch(db, batch)

    _log.end(logger, 'stack')
