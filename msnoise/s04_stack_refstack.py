"""
Reference Stack computation for MSNoise 2.x configsets workflow.

This step computes (or validates) the REF stack for a ``refstack`` configset.
Refstack is a **sibling** of ``stack`` — both are children of the ``filter``
pass-through node.  It is a prerequisite for ``mwcs`` / ``stretching`` /
``wavelet``, which are only created once both a Done refstack REF sentinel
and Done stack days exist for the pair.

Two modes are supported, determined by ``ref_begin`` in the refstack configset:

**Mode A — Fixed REF** (``ref_begin`` is a date or ``"1970-01-01"``)
    Reads daily CCFs from the filter-level output folder, stacks the windows
    falling within ``[ref_begin, ref_end]``, and writes a single REF NetCDF
    file under the ``refstack_M`` step folder::

        OUTPUT/.../filter_N/refstack_M/_output/REF/<components>/sta1_sta2.nc

**Mode B — Rolling REF** (``ref_begin`` is a negative integer string, e.g. ``"-5"``)
    No file is written.  The job validates that MOV data exists for the pair
    and marks itself Done immediately.  The actual rolling reference is
    computed on-the-fly inside the mwcs / stretching / wavelet workers via
    :func:`~msnoise.api.compute_rolling_ref`.

Configuration parameters (from the ``refstack`` configset):

* ``ref_begin``
* ``ref_end``
* ``stack_method``
* ``pws_timegate`` / ``pws_power``  (Mode A + pws only)

To run this step:

.. code-block:: sh

    $ msnoise cc stack_refstack

This step also supports parallel processing:

.. code-block:: sh

    $ msnoise -t 4 cc stack_refstack

Configuration Parameters
------------------------

* |refstack.ref_begin|
* |refstack.ref_end|
* |refstack.stack_method|
* |refstack.pws_timegate|
* |refstack.pws_power|
* |refstack.wienerfilt|
* |refstack.wiener_mlen|
* |refstack.wiener_nlen|
* |cc.keep_all|
* |cc.corr_duration|
* |cc.cc_sampling_rate|
* |cc.components_to_compute|
* |cc.components_to_compute_single_station|
* |global.hpc|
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
from .core.io import xr_load_ccf_for_stack, xr_save_ref
from .core.signal import wiener_filt


@resilient_worker
def main(loglevel="INFO"):
    """Compute REF stacks for all pending ``refstack`` jobs."""

    logger = get_logger("msnoise.refstack", loglevel, with_pid=True)
    logger.info("*** Starting: Compute REF Stack (refstack) ***")

    db = connect()
    while is_next_job_for_step(db, step_category="refstack"):
        logger.info("Getting the next refstack job")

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
        if refstack_is_rolling(params):
            logger.info(
                f"Mode B (rolling index): ref_begin={params.refstack.ref_begin}, "
                f"ref_end={params.refstack.ref_end}. "
                "No REF file will be written; reference computed on-the-fly "
                "at MWCS/stretching/WCT time."
            )
            massive_update_job(db, jobs, "D")
            if not batch["params"].global_.hpc:
                propagate_downstream(db, batch)
            continue

        # ── Mode A: fixed-date REF ──

        # Check whether any Done stack days (sibling branch) for this pair
        # fall inside the configured ref_begin..ref_end window.  If none do,
        # the reference is unaffected — skip recomputation and mark Done.
        if not refstack_is_rolling(params):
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
        wiener_mode = getattr(params.refstack, "wiener_mode", "scipy")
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
        for components in components_to_compute:
            logger.info(
                f"Processing {pair}-{components} REF stack (Mode A, "
                f"ref_begin={params.refstack.ref_begin}, ref_end={params.refstack.ref_end})"
            )

            start, end, datelist = build_ref_datelist(params)

            if params.cc.keep_all:
                c = xr_load_ccf_for_stack(
                    params.global_.output_folder, lineage_names_cc,
                    sta1, sta2, components, datelist,
                )
            else:
                logger.warning(
                    "keep_all=N is unsupported in lineage workflow; "
                    "falling back to keep_days daily stacks"
                )
                c = xr_load_ccf_for_stack(
                    params.global_.output_folder, lineage_names_cc,
                    sta1, sta2, components, datelist,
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

            if wienerfilt:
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

        if n_invalid and n_invalid == len(components_to_compute):
            # no component had data in the REF period: no REF was written
            logger.error(
                f"No REF written for {pair}: no daily CCF in the REF period "
                f"for this lineage ({lineage_str}). If this filter was added "
                f"after the cross-correlation, recompute it: 'msnoise reset "
                f"cc -a -d'. Jobs marked Failed.")
            massive_update_job(db, jobs, "F")
            continue
        massive_update_job(db, jobs, "D")
        if not batch["params"].global_.hpc:
            propagate_downstream(db, batch)
        logger.info(
            f"Marked {len(jobs)} refstack job(s) as Done for pair={pair}"
        )
