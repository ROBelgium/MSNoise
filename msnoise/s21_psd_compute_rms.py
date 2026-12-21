r""".. _step_psd_rms:

PSD RMS: noise level in frequency bands
=======================================

Integrates the PSDs of :mod:`msnoise.s20_psd_compute` over frequency bands
and gives, for every PSD window, the RMS amplitude in displacement, velocity
or acceleration (:confval:`psd_rms.psd_rms_type`): seismic noise levels
against time (traffic, wind, lockdowns…).

Run
---

.. code-block:: sh

    msnoise stats compute-psd-rms           # msnoise -t 4 ...: 4 workers

Parameters
----------

.. msnoise-params:: psd_rms

**Rerun after a change of these parameters:** ``msnoise reset psd_rms -a -d``, then ``msnoise utils run-workflow`` (:ref:`reprocess_data`).

Outputs
-------

One NetCDF per station-channel and day (windows by the UTC day of their time)::

    <output_folder>/psd_N/psd_rms_M/_output/<NET.STA.LOC.CHAN>/<YYYY-MM-DD>.nc

Dimensions ``times`` (one row per PSD window) and ``bands`` (one column per
band).

In Python, with ``r`` an :ref:`MSNoiseResult <msnoise_result>`:

.. code-block:: python

    ds = r.get_psd_rms(seed_id="BE.UCC..HHZ")
    # DSAR (Caudron et al. 2019), with psd_rms_type = DISP and the bands
    # (4.5, 8) and (8, 16) in psd_rms_frequency_ranges:
    dsar = r.get_dsar("BE.UCC..HHZ", "4.5-8", "8-16")

Check
-----

- ``msnoise stats plot-psd-rms BE.UCC..HHZ``: time series, clock plots,
  hour maps (:mod:`msnoise.plots.psd_rms`).
- Benchmark: :doc:`/notebooks/nb_unit_10_psd`.

How it works
------------

.. msnoise-flow:: msnoise.s21_psd_compute_rms.main
   :caption: The worker, drawn from the ``# flow:`` comments in the code
      (:ref:`flow_charts`).

For each band :math:`[f_1, f_2]` of :confval:`psd_rms.psd_rms_frequency_ranges`
the PSD, stored in dB relative to 1 (m/s²)²/Hz, is converted to linear
units and to the requested quantity, then integrated over frequency
(trapezoids on the PSD bins):

.. math::

    P_a(f) = 10^{\,\mathrm{dB}/10}, \qquad
    P_v(f) = \frac{P_a(f)}{(2\pi f)^2}, \qquad
    P_d(f) = \frac{P_a(f)}{(2\pi f)^4},

.. math::

    \mathrm{RMS} = \sqrt{\int_{f_1}^{f_2} P(f)\, df}

in m/s² (``ACC``), m/s (``VEL``) or m (``DISP``), one value per PSD window
(Parseval: the RMS of the ground motion filtered in the band, for a smooth
spectrum). This is the
method used to follow the seismic noise of human activity
(:footcite:t:`Lecocq2020`).

A band is integrated up to 0.8 × the Nyquist frequency of the raw data and
keeps its label (the default bands are made for 100 Hz data: with 20 Hz data,
4–14 and 4–40 Hz both stop at 8 Hz); a band entirely above it gives no RMS.
Closer to Nyquist the anti-alias filter of the digitizer has removed the
ground motion: dividing by its response turns the rounding noise of the
counts into motion, hundreds of times the true RMS at a quiet station.
``msnoise config check`` and the worker log name the bands.

The PSD is an average of dB over :confval:`psd.psd_ppsd_period_smoothing_width_octaves`:
the RMS of noise comes out about 4 % low, that of a spectral peak narrower
than the smoothing much lower (-12 % for a resonance of Q = 20, more for a
pure sine). For tremor or machine lines use :ref:`step_amplitude`.

.. footbibliography::
"""

from .core import log as _log
import traceback

import xarray as xr

from .core.db import connect, get_logger
from .core.stations import get_station
from .core.workflow import (resilient_worker, massive_update_job, claimed_batches)
from .core.signal import psd_df_rms, psd_top_frequency, psd_unit
from .core.io import xr_load_psd, xr_save_rms

CATEGORY = "psd_rms"


@resilient_worker
def main(loglevel="INFO"):
    """Worker of ``msnoise stats compute-psd-rms``: RMS ground motion in the frequency bands of ``psd_rms_frequency_ranges`` from the PSDs, per station.

    Runs until no job of the category is To do. Wrapped by
    :func:`~msnoise.core.workflow.resilient_worker`: a batch that raises is
    marked Failed and the worker continues.
    """
    logger = get_logger(f"msnoise.{CATEGORY}", loglevel, with_pid=True)
    _band_notes = set()   # bands already reported as cut at Nyquist
    _log.start(logger, 'psd_rms')

    db = connect()

    # flow: ? next batch To do (one station, some days)
    for batch in claimed_batches(db, CATEGORY,
                                 group_by="pair_lineage", loglevel=loglevel):
        # flow: Claim the batch, mark it In progress
        jobs   = batch["jobs"]
        failed = False   # an error in the batch: mark it Failed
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

        # flow: ? each channel
        for chan in channels:
            seed_id = f"{net}.{sta}.{loc}.{chan}"
            logger.debug(f"Processing {seed_id}")

            daily_datasets = []
            # flow: Read the daily PSDs of all the station's days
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

            # days in counts and in acceleration (psd_response = auto, with a
            # response for part of the period) cannot be integrated together
            units = {psd_unit(ds) for ds in daily_datasets}
            if len(units) > 1:
                logger.warning(f"{seed_id}: PSDs in counts and in acceleration "
                               f"(psd_response = auto, response for part of the "
                               f"days): RMS of the acceleration days only")
                daily_datasets = [ds for ds in daily_datasets
                                  if psd_unit(ds) == "acceleration"]
            rates = [ds.attrs["sampling_rate"] for ds in daily_datasets
                     if "sampling_rate" in ds.attrs]
            data = xr.concat(daily_datasets, dim="times", combine_attrs="override")
            if rates:
                data.attrs["sampling_rate"] = min(rates)
            del daily_datasets  # release N lazy PSD file handles after concat
            # each window once, in time order
            data = data.sortby("times")
            data = data.isel(times=~data.get_index("times").duplicated())

            # say once which bands are cut below Nyquist, or empty
            f_top = psd_top_frequency(data)
            # flow: Note the bands cut at the Nyquist frequency
            for fmin, fmax in rms_freq_ranges:
                key = (fmin, fmax, round(f_top, 3))
                if key in _band_notes or fmax <= f_top:
                    continue
                _band_notes.add(key)
                if fmin >= f_top:
                    logger.warning(f"RMS band {fmin:g}-{fmax:g} Hz is above the PSD "
                                   f"(up to {f_top:.3g} Hz): no RMS for it")
                else:
                    logger.warning(f"RMS band {fmin:g}-{fmax:g} Hz integrated up to "
                                   f"{f_top:.3g} Hz only (0.8 x Nyquist of the raw data)")

            try:
                # flow: RMS in each band of psd_rms_frequency_ranges (psd_rms_type)
                rms = psd_df_rms(data, freqs=rms_freq_ranges, output=rms_type)
            except Exception:  # noqa: BLE001 (logged)
                logger.error(f"psd_df_rms failed for {seed_id}")
                traceback.print_exc()
                failed = True
                continue

            try:
                # flow: Write RMS (times × bands)
                xr_save_rms(output_folder, rms_lineage, step_name, seed_id, rms, days=days)
                logger.info(
                    f"Saved RMS NC for {seed_id} under "
                    f"{psd_step_name}/{step_name}/"
                )
            except Exception:  # noqa: BLE001 (logged)
                logger.error(f"Failed saving RMS NC for {seed_id}")
                traceback.print_exc()
                failed = True

            del data, rms

        # flow: Mark Done (Failed after an error)
        massive_update_job(db, jobs, "F" if failed else "D")
        logger.debug("Batch done")

    _log.end(logger, 'psd_rms')