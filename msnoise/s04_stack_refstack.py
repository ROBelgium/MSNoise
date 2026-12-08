r""".. _step_refstack:

Reference stack
===============

Builds the :term:`reference <REF>` CCF each :term:`moving stack` is compared with. Two kinds, set
by :confval:`refstack.ref_begin`:

- **fixed** (a date, or ``1970-01-01`` for the whole archive): the daily CCFs
  between :confval:`refstack.ref_begin` and :confval:`refstack.ref_end` are
  stacked into one REF file per pair and component;
- **rolling** (negative offsets: a number of moving-stack windows, e.g.
  ``-5`` … ``-1``, or a time span, e.g. ``-5D`` … ``-1D`` or ``-12h`` …
  ``-1h``): each stack is compared with the mean of earlier stacks; nothing
  is written here, the dv/v steps
  compute the reference on the fly
  (:func:`~msnoise.core.workflow.compute_rolling_ref`) and the aggregate step
  reconstructs dv/v (:ref:`rolling_reference`).

A sibling of the :ref:`moving stack step <step_stack>` (both follow
``filter``); the dv/v jobs start once both are done for a pair.

Run
---

.. code-block:: sh

    msnoise cc stack_refstack            # msnoise -t 4 ...: 4 workers

Parameters
----------

.. msnoise-params:: refstack

Outputs
-------

Fixed reference only::

    <output_folder>/<lineage>/refstack_N/_output/REF/<comp>/<sta1>_<sta2>.nc

In Python, with ``r`` an :ref:`MSNoiseResult <msnoise_result>`:

.. code-block:: python

    ref = r.get_ref(pair="BE.UCC.00:BE.MEM.00", components="ZZ")

Check
-----

- ``msnoise cc plot distance``: all references against interstation
  distance; the direct waves should line up (:mod:`msnoise.plots.distance`).
- Benchmark: :doc:`/notebooks/nb_unit_03_stacking`,
  :doc:`/notebooks/nb_unit_09_rolling_reference`.

.. figure:: /.static/diagrams/reference_fixed_rolling.svg
   :width: 100%
   :alt: Moving stacks as a row of boxes. Fixed reference: the mean of the
         stacks between two dates, compared with every stack. Rolling reference
         -10, -6: the reference of row i is the mean of rows i-10 to i-6.

   Fixed and rolling reference. A fixed reference gives dv/v(t) up to a
   constant. A rolling reference gives the change against the recent past;
   the ``*_dvv`` steps reconstruct dv/v(t) from it (:ref:`rolling_reference`).

.. figure:: /.static/benchmarks/unit_03_stack_snr.png
   :width: 100%
   :alt: Left: SNR of the stack against the number of traces N for linear,
         pws and tfpws, log-log. Right: correlation of the stack with the true
         waveform against N; linear ends highest.

   What the benchmark shows (Benchmark 03): SNR of the stack (left) and
   correlation of its coda with the true waveform (right) against the number
   of traces N. For N = 200: linear SNR 5.8, correlation 0.991; pws SNR 270,
   correlation 0.903. Phase-weighted stacks remove more noise but change the
   waveform that dv/v is measured on.

How it works
------------

.. msnoise-flow:: msnoise.s04_stack_refstack.main
   :caption: The worker, drawn from the ``# flow:`` comments in the code
      (:mod:`msnoise.core.flowchart`).

**Fixed reference.** The daily CCFs :math:`d_j` with
:math:`t_j \in` [:confval:`refstack.ref_begin`, :confval:`refstack.ref_end`]
are stacked with :confval:`refstack.stack_method` (see :ref:`stacking_methods`),
optionally after the Wiener filter (:confval:`refstack.wienerfilt`):

.. math::

    R(\tau) = \operatorname{stack}\{\, d_j(\tau) : t_j \in [t_b, t_e] \,\}.

dv/v is then relative to that period: choose a quiet, well-covered one
(``msnoise config check`` warns when it has no data).

**Noise in the reference.** A reference stacked over a short period is
noisy too. Its noise is the same for every moving stack: it does not
scatter the dv/v curve, it shifts it by an offset fixed for that reference.
Spread of this offset over independent reference noises (% dv/v; MWCS
``m0`` / WCT / stretching, defaults; synthetic codas, lag window 15–45 s,
reference SNR :math:`\rho_{ref}` = std(coda) / std(noise) in the window;
16 (WCT 10) references × 100 (60) moving stacks, ±25 %; almost independent
of the SNR of the moving stacks):

=========  ======================  ======================  ========================
band (Hz)  :math:`\rho_{ref}` 2    5                       10
=========  ======================  ======================  ========================
0.1–1      0.056 / 0.068 / 0.053   0.022 / 0.023 / 0.021   0.010 / 0.007 / 0.010
0.5–2      0.012 / 0.027 / 0.015   0.005 / 0.010 / 0.006   0.002 / 0.005 / 0.003
2–8        0.002 / 0.003 / 0.002   0.001 / 0.001 / 0.001   0.0002 / 0.0003 / 0.0003
=========  ======================  ======================  ========================

That is 0.6–1.3 times the scatter of one moving stack at SNR
:math:`\rho_{ref}`, and it falls about as :math:`1/\rho_{ref}`. The offset cancels
in any change between two dates and averages out over pairs (each has its
own reference); the measured / true dv/v is unchanged within 0.01 for
:math:`\rho_{ref} \ge 5` (0.02–0.05 lower at :math:`\rho_{ref}` 2 and SNR
0.5–1). The errors of each method include the reference noise (they come
from the coherence or the correlation, which both noises lower: reported /
actual error, offset included, 0.9–2.0, as with a noiseless reference), but
treat it as independent from stack to stack. So, with a noisy reference,
the error bars are larger than the day-to-day scatter (2–3 times at
:math:`\rho_{ref}` 2 and SNR 5), and the error of a mean over :math:`N`
stacks of one pair (error / :math:`\sqrt{N}`) misses the offset once
:math:`N` exceeds about :math:`\rho_{ref}^2 / \mathrm{SNR}^2`. With a
rolling reference the reference changes from row to row, and the offset
becomes a scatter correlated over the reference window.

**Rolling reference.** Row :math:`i` of the moving stacks :math:`s_i` is
compared with the mean of earlier rows,

.. math::

    R_i(\tau) = \frac{1}{|W_i|} \sum_{k \in W_i} s_k(\tau), \qquad
    W_i = \{\max(0, i+b), \dots, i+e\},

:math:`b` = ``ref_begin``, :math:`e` = ``ref_end`` (both negative; fewer rows
at the start). The first :math:`|e|` rows have no reference and are not
measured. With time spans the window is a time interval,
:math:`W_i = \{k < i : t_i + b \le t_k \le t_i + e\}`: the same reference
length whatever the moving-stack step, and a data gap leaves fewer stacks in
it, never older ones (window counts reach across gaps). The other side: a gap
longer than :math:`|b|` leaves the first stack after it without a reference,
so the dv/v before and after the gap are not measured against each other (the
reconstruction warns; their offset then comes from the smoothing only). The measurements are then changes relative to the recent past, not
dv/v(t): see :ref:`rolling_reference` for what that implies and how the
aggregate step reconstructs dv/v.
"""

import glob
import os
import time

import numpy as np
import pandas as pd

from .core.db import connect, get_logger
from .core.workflow import (resilient_worker, build_ref_datelist, get_next_lineage_batch, get_t_axis, is_next_job_for_step, massive_update_job, propagate_downstream, refstack_is_rolling, refstack_needs_recompute)
import xarray as xr
from .core.signal import validate_stack_data, stack as _stack
from .core.io import ccf_common_times, xr_load_ccf_for_stack, xr_save_ref
from .core.rotation import rotation_base_comps
from .core.signal import wiener_filt


@resilient_worker
def main(loglevel="INFO"):
    """Compute REF stacks for all pending ``refstack`` jobs."""

    logger = get_logger("msnoise.refstack", loglevel, with_pid=True)
    logger.info("*** Starting: Compute REF Stack (refstack) ***")

    db = connect()
    # flow: ? next batch To do (one pair, a set of days)
    while is_next_job_for_step(db, step_category="refstack"):
        logger.info("Getting the next refstack job")

        # flow: Claim the batch, mark it In progress
        batch = get_next_lineage_batch(
            db,
            step_category="refstack",
            group_by="pair_lineage",
            loglevel=loglevel,
        )
        if batch is None:
            time.sleep(np.random.random())
            continue

        jobs        = batch["jobs"]
        pair        = batch["pair"]
        params      = batch["params"]
        # lineage_names_upstream ends at filter_N (refstack is now a sibling of
        # stack, not its child). This is also the cc_lineage_prefix used when
        # locating sibling stack jobs (e.g. refstack_needs_recompute).
        lineage_names = batch["lineage_names_upstream"]
        # lineage_names_cc == lineage_names: both end at filter_N, which is
        # exactly where raw daily CCF files live under filter_N/_output/...
        lineage_names_cc = lineage_names
        step          = batch["step"]
        lineage_str   = batch["lineage_str"]

        logger.info(f"New REFSTACK Job: pair={pair} lineage={lineage_str}")

        # ── Mode B: rolling — no file to write, just validate data exists ──
        # flow: ? rolling reference?
        if refstack_is_rolling(params):
            logger.info(
                f"Mode B (rolling index): ref_begin={params.refstack.ref_begin}, "
                f"ref_end={params.refstack.ref_end}. "
                "No REF file will be written; reference computed on-the-fly "
                "at MWCS/stretching/WCT time."
            )
            # flow: Nothing to write: mark Done, create the dv/v jobs
            massive_update_job(db, jobs, "D")
            if not batch["params"].global_.hpc:
                propagate_downstream(db, batch)
            continue

        # ── Mode A: fixed-date REF ──

        # Check whether any Done stack days (sibling branch) for this pair
        # fall inside the configured ref_begin..ref_end window.  If none do,
        # the reference is unaffected — skip recomputation and mark Done.
        if not refstack_is_rolling(params):
            # flow: ? no new day inside ref_begin…ref_end (REF already written)?
            if not refstack_needs_recompute(db, pair, batch["lineage_names_upstream"], params):
                _s1, _s2 = pair.split(":")
                _ref_glob = os.path.join(params.global_.output_folder,
                                         *lineage_names, step.step_name,
                                         "_output", "REF", "*",
                                         f"{_s1}_{_s2}.nc")
                if not glob.glob(_ref_glob):
                    # Nothing to reuse: the moving stacks have not been
                    # computed yet (or not for the REF period). Fail loudly
                    # instead of marking Done without a reference.
                    logger.error(
                        f"No REF for {pair}: no Done stack days inside "
                        f"ref_begin={params.refstack.ref_begin} .. "
                        f"ref_end={params.refstack.ref_end} and no existing "
                        f"REF file. Run 'msnoise cc stack' first (refstack "
                        f"reads the stack outputs), then "
                        f"'msnoise reset {step.step_name}'.")
                    massive_update_job(db, jobs, "F")
                    continue
                logger.info(
                    f"REF skip for {pair}: no Done stack days fall inside "
                    f"ref_begin={params.refstack.ref_begin} .. "
                    f"ref_end={params.refstack.ref_end}. "
                    "Reference unchanged — marking Done without recomputation."
                )
                # flow: Mark Done (REF unchanged)
                massive_update_job(db, jobs, "D")
                if not batch["params"].global_.hpc:
                    propagate_downstream(db, batch)
                continue

        taxis = get_t_axis(params)

        sta1, sta2 = pair.split(":")

        # Wiener filter parameters (reuse stack logic if configured)
        # Wiener params now live on the refstack configset (params.refstack.*),
        # since refstack is no longer a child of stack and has no stack layer.
        wienerfilt  = params.refstack.wienerfilt
        wiener_mode = getattr(params.refstack, "wiener_mode", "adaptive")
        wiener_M    = None
        wiener_N    = None
        gap_threshold = None
        if wienerfilt:
            wiener_M = int(
                pd.to_timedelta(params.refstack.wiener_mlen).total_seconds()
                / params.cc.corr_duration
            )
            wiener_N = int(
                pd.to_timedelta(params.refstack.wiener_nlen).total_seconds()
                * params.cc.cc_sampling_rate
            )
            gap_threshold = (
                wiener_M if params.cc.keep_all
                else pd.to_timedelta(params.refstack.wiener_mlen).days
            )
            logger.info("Wiener filter enabled for REF stack")

        if sta1 == sta2:
            components_to_compute = params.cc.components_to_compute_single_station
        else:
            components_to_compute = params.cc.components_to_compute

        n_invalid = 0
        _common_cache = {}
        # flow: ? each component
        for components in components_to_compute:
            logger.info(
                f"Processing {pair}-{components} REF stack (Mode A, "
                f"ref_begin={params.refstack.ref_begin}, ref_end={params.refstack.ref_end})"
            )

            start, end, datelist = build_ref_datelist(params)
            # rotation on: only the windows present on all nine Z/E/N pairs
            _rot = rotation_base_comps(params, components_to_compute)
            keep = None
            if components in _rot:
                _key = (tuple(str(d) for d in datelist),)
                if _common_cache.get("key") != _key:     # once per pair and days
                    _common_cache.update(key=_key, times=ccf_common_times(
                        params.global_.output_folder, lineage_names_cc, sta1, sta2, _rot, datelist))
                keep = _common_cache["times"]

            # linear stack without Wiener filter: a running sum, 30 days at a
            # time (all the 30-min windows of 10 years took ~7 GB per pair)
            if (params.refstack.stack_method == "linear" and not wienerfilt
                    and params.cc.keep_all):
                # flow: Linear stack: running sum of the CCFs, 30 days at a time
                tot, nrow, nnan, nall = None, 0, 0, 0
                for k in range(0, len(datelist), 30):
                    ck = xr_load_ccf_for_stack(
                        params.global_.output_folder, lineage_names_cc,
                        sta1, sta2, components, datelist[k:k + 30], keep_times=keep,
                        daily_fallback=False)
                    if ck is None or not ck.data_vars or "CCF" not in ck:
                        continue
                    arr = ck["CCF"].values
                    del ck
                    nnan += int(np.isnan(arr).sum())
                    nall += arr.size
                    good = ~np.isnan(arr).any(axis=1)
                    if good.any():
                        part = arr[good].sum(axis=0, dtype=np.float64)
                        tot = part if tot is None else tot + part
                        nrow += int(good.sum())
                    del arr
                if nall and not nrow:
                    logger.error(f"Invalid reference data for {sta1}:{sta2}-{components}: "
                                 f"no complete CCF window between {start} and {end}")
                    n_invalid += 1
                    continue
                if nrow:
                    if nnan:
                        logger.warning(f"{sta1}:{sta2}-{components}: Reference stack contains "
                                       f"{100 * nnan / nall:.1f}% NaN values")
                    ref_stack = xr.DataArray(
                        (tot / nrow).astype(np.float32), dims=["taxis"],
                        coords={"taxis": taxis}).rename("REF")
                    xr_save_ref(
                        params.global_.output_folder, lineage_names, step.step_name,
                        sta1, sta2, components, taxis, ref_stack.to_dataset(),
                    )
                    logger.info(f"REF stack written (linear, {nrow} windows): "
                                f"{sta1}:{sta2}-{components}")
                    continue
                # no per-window file at all: read the daily stacks below

            # flow: Read the daily (or per-window) CCFs between ref_begin and ref_end
            if params.cc.keep_all:
                c = xr_load_ccf_for_stack(
                    params.global_.output_folder, lineage_names_cc,
                    sta1, sta2, components, datelist, keep_times=keep,
                )
            else:
                logger.warning(
                    "keep_all=N is unsupported in lineage workflow; "
                    "falling back to keep_days daily stacks"
                )
                c = xr_load_ccf_for_stack(
                    params.global_.output_folder, lineage_names_cc,
                    sta1, sta2, components, datelist, keep_times=keep,
                )

            is_valid, message = validate_stack_data(c, "reference")
            if not is_valid:
                logger.error(
                    f"Invalid reference data for {sta1}:{sta2}-{components}: "
                    f"{message}"
                )
                n_invalid += 1
                continue
            if "Warning" in message:
                logger.warning(f"{sta1}:{sta2}-{components}: {message}")

            if not c.data_vars:
                logger.debug(f"No data found for {sta1}:{sta2}-{components}")
                continue

            # flow: ? wienerfilt?
            if wienerfilt:
                # flow: Wiener filter on the CCFs (lag × day)
                # raw CCF rows: missing windows are absent (not NaN), so
                # segments are split on the timestamps in both modes
                _row_s = params.cc.corr_duration if params.cc.keep_all else 86400.0
                _M = max(1, int(round(pd.to_timedelta(
                    params.refstack.wiener_mlen).total_seconds() / _row_s)))
                c = wiener_filt(c, _M, wiener_N,
                                pd.to_timedelta(params.refstack.wiener_mlen),
                                mode=wiener_mode,
                                row_spacing=pd.to_timedelta(_row_s, unit="s"),
                                segment_by_time=(wiener_mode == "scipy"))

            # Dispatch to stack() — handles linear / pws / tfpws.
            # freqmin/freqmax from the parent filter configset (params.filter)
            # are passed for tfpws; ignored by linear/pws.
            # flow: Stack them (stack_method: linear, pws, tfpws)
            ref_array = _stack(
                c["CCF"].values,
                stack_method=params.refstack.stack_method,
                pws_timegate=params.refstack.pws_timegate,
                pws_power=params.refstack.pws_power,
                goal_sampling_rate=params.cc.cc_sampling_rate,
                freqmin=params.filter.freqmin,
                freqmax=params.filter.freqmax,
                tfpws_nscales=params.refstack.tfpws_nscales,
            )
            del c  # full CCF dataset no longer needed — free before next component
            ref_stack = xr.DataArray(
                ref_array, dims=["taxis"], coords={"taxis": taxis},
            ).rename("REF")

            # flow: Write the REF
            xr_save_ref(
                params.global_.output_folder,
                lineage_names,    # ends with stack_N
                step.step_name,   # refstack_M  — becomes the step sub-folder
                sta1, sta2, components, taxis, ref_stack.to_dataset(),
            )
            logger.info(
                f"REF stack written: "
                f"{params.global_.output_folder}/"
                f"{'/'.join(lineage_names)}/{step.step_name}/_output/REF/"
                f"{components}/{sta1}_{sta2}.nc"
            )

        # flow: ? no valid data for any component?
        if n_invalid and n_invalid == len(components_to_compute):
            # no component had data in the REF period: no REF was written
            logger.error(
                f"No REF written for {pair}: no daily CCF in the REF period "
                f"for this lineage ({lineage_str}). If this filter was added "
                f"after the cross-correlation, recompute it: 'msnoise reset "
                f"cc -a -d'. Jobs marked Failed.")
            # flow: Mark the batch Failed
            massive_update_job(db, jobs, "F")
            continue
        # flow: Mark Done, create the dv/v jobs
        massive_update_job(db, jobs, "D")
        if not batch["params"].global_.hpc:
            propagate_downstream(db, batch)
        logger.info(
            f"Marked {len(jobs)} refstack job(s) as Done for pair={pair}"
        )
