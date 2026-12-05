"""
Compute per-frequency-band RMS from PSD NetCDF files.

Reads the PPSD-based (:footcite:t:`McNamara2004`) per-day PSD NetCDF
files written by :mod:`msnoise.s20_psd_compute`,
concatenates all requested days for each station-channel, and for each
configured frequency band computes the **RMS amplitude in displacement,
velocity, or acceleration** (controlled by ``psd_rms.psd_rms_type``).

The RMS is derived by integrating the PSD over the frequency band::

    RMS = sqrt(integral(PSD(f) df, f_min, f_max))

converted to the requested physical unit.

Frequency bands are configured via ``psd_rms.psd_rms_frequency_ranges``
as a list of ``(f_min, f_max)`` tuples, e.g.
``[(1.0, 10.0), (4.0, 14.0)]``.

The PSD stops at the Nyquist frequency of the raw data. A band reaching
above it is integrated up to Nyquist and keeps its label (the default bands
are made for 100 Hz data: with 20 Hz data, 4–14 and 4–40 Hz give the same
RMS); a band entirely above it gives no RMS. ``msnoise config check`` and
the worker log say so.

Output is written as a NetCDF file per station-channel under the lineage
output path::

    <output_folder>/<psd_step>/<psd_rms_step>/_output/<NET.STA.LOC.CHAN>/RMS.nc

The NetCDF file has two dimensions: ``times`` (one row per PPSD window)
and ``bands`` (one column per configured frequency band).

To run this step:

.. code-block:: sh

    $ msnoise qc compute_psd_rms

Parallel processing:

.. code-block:: sh

    $ msnoise -t 4 qc compute_psd_rms

Configuration Parameters
------------------------

* |psd_rms.psd_rms_frequency_ranges|
* |psd_rms.psd_rms_type|
* |psd.psd_components|


.. footbibliography::
"""

import time
import traceback

import numpy as np
import xarray as xr

from .core.db import connect, get_logger
from .core.stations import get_station
from .core.workflow import resilient_worker, get_next_lineage_batch, is_next_job_for_step, massive_update_job
from .core.signal import psd_df_rms
from .core.io import xr_load_psd, xr_save_rms

CATEGORY = "psd_rms"


@resilient_worker
def main(loglevel="INFO"):
    """Worker of ``msnoise qc compute_psd_rms``: RMS ground motion in the frequency bands of ``psd_rms_frequency_ranges`` from the PSDs, per station.

    Runs until no job of the category is To do. Wrapped by
    :func:`~msnoise.core.workflow.resilient_worker`: a batch that raises is
    marked Failed and the worker continues.
    """
    logger = get_logger(f"msnoise.{CATEGORY}", loglevel, with_pid=True)
    _band_notes = set()   # bands already reported as cut at Nyquist
    logger.info("*** Starting: Compute PSD RMS ***")

    db = connect()

    while is_next_job_for_step(db, step_category=CATEGORY):
        logger.debug("Getting the next batch")
        batch = get_next_lineage_batch(
            db, step_category=CATEGORY, group_by="pair_lineage",
            loglevel=loglevel,
        )
        if batch is None:
            time.sleep(np.random.random())
            continue

        jobs   = batch["jobs"]
        step   = batch["step"]
        params = batch["params"]

        output_folder = params.global_.output_folder
        step_name     = step.step_name

        rms_freq_ranges = params.psd_rms.psd_rms_frequency_ranges
        rms_type        = params.psd_rms.psd_rms_type

        first_job = jobs[0]
        net, sta, loc = first_job.pair.split(".")
        if loc == "--":
            loc = ""

        # With the corrected lineage "psd_1/psd_rms_1", lineage_names_upstream
        # is ["psd_1"] — i.e. it correctly ends with the upstream psd step name.
        # PSD NC files are written by s20_psd_compute.py with lineage=[], so
        # we pass psd_lineage=[] to xr_load_psd.  The psd step name is
        # the last element of lineage_names_upstream (e.g. "psd_1").
        lineage_upstream = batch["lineage_names_upstream"]
        psd_step_name    = lineage_upstream[-1] if lineage_upstream else "psd_1"
        psd_lineage      = []   # PSD files live directly under output_folder/<step_name>/

        # RMS files live one level higher: output_folder/psd_1/psd_rms_1/_output/
        rms_lineage = [psd_step_name]

        station = get_station(db, net, sta)
        psd_components = params.psd.psd_components
        if psd_components:
            channels = [ch for ch in station.chans()
                        if ch[-1] in psd_components]
        else:
            channels = list(station.chans())

        days = sorted({job.day for job in jobs})

        logger.info(
            f"New PSD_RMS batch: {net}.{sta}.{loc} "
            f"n_days={len(days)} lineage={batch['lineage_str']}"
        )

        for chan in channels:
            seed_id = f"{net}.{sta}.{loc}.{chan}"
            logger.debug(f"Processing {seed_id}")

            daily_datasets = []
            for day in days:
                ds = xr_load_psd(
                    output_folder, psd_lineage, psd_step_name, seed_id, day,
                )
                if ds is not None:
                    daily_datasets.append(ds)
                else:
                    logger.debug(f"No PSD NC for {seed_id} {day}")

            if not daily_datasets:
                logger.warning(f"No PSD data found for {seed_id}")
                continue

            data = xr.concat(daily_datasets, dim="times")
            del daily_datasets  # release N lazy PSD file handles after concat
            # consecutive daily files overlap around midnight (each day starts
            # 1.5 PSD windows early): keep each window once, in time order
            data = data.sortby("times")
            data = data.isel(times=~data.get_index("times").duplicated())

            # the PSD stops at the Nyquist frequency of the raw data: say once
            # which bands are cut there or empty
            f_top = 1.0 / float(data.periods.min())
            for fmin, fmax in rms_freq_ranges:
                key = (fmin, fmax, round(f_top, 3))
                if key in _band_notes or fmax <= f_top:
                    continue
                _band_notes.add(key)
                if fmin >= f_top:
                    logger.warning(f"RMS band {fmin:g}-{fmax:g} Hz is above the PSD "
                                   f"(up to {f_top:.3g} Hz): no RMS for it")
                else:
                    logger.info(f"RMS band {fmin:g}-{fmax:g} Hz integrated up to "
                                f"the top of the PSD, {f_top:.3g} Hz (about the "
                                f"Nyquist frequency of the raw data)")

            try:
                rms = psd_df_rms(data, freqs=rms_freq_ranges, output=rms_type)
            except Exception:
                logger.error(f"psd_df_rms failed for {seed_id}")
                traceback.print_exc()
                continue

            try:
                xr_save_rms(output_folder, rms_lineage, step_name, seed_id, rms)
                logger.info(
                    f"Saved RMS NC for {seed_id} under "
                    f"{psd_step_name}/{step_name}/"
                )
            except Exception:
                logger.error(f"Failed saving RMS NC for {seed_id}")
                traceback.print_exc()

            del data, rms

        massive_update_job(db, jobs, "D")
        logger.debug("Batch done")

    logger.info("*** Finished: Compute PSD RMS ***")