r""".. _step_amplitude:

Amplitude: envelopes and noise classes per station
==================================================

Single-station amplitude of the **raw** data, per station, channel and day,
next to the PSD (:ref:`step_psd`) and independent of the cross-correlations:

- **band envelopes**, for volcano and tremor monitoring: RSAM
  :footcite:p:`EndoMurray1991`, SSAM, DSAR :footcite:p:`Caudron2019` and SARA
  :footcite:p:`Taisne2011` are computed from them when read;
- **amplitude distributions** per window: percentile intervals (I68, I95,
  I99), their ratios, symmetry and the noise class of
  :footcite:t:`GroosRitter2009` (Gaussian, transients, asymmetric, corrupt).

The step is **opt-in**: ``db init`` does not create it.

Run
---

.. code-block:: sh

    msnoise config create-set amplitude      # adds amplitude_1 (global_1 → amplitude_1)
    msnoise utils create-jobs amplitude --date-range 2024-01-01 2024-12-31   # past days
    msnoise stats compute-amplitude          # msnoise -t 4 stats compute-amplitude: 4 workers

One job per station and day. New data: ``msnoise scan-archive`` and
``msnoise new-jobs`` create the jobs, as for the PSD; ``msnoise utils
run-workflow`` runs the step.

The native sampling rate is used, not the preprocessed data (a 20 Hz
preprocessing would remove the bands above 10 Hz). Remote sources are fetched
again for this step: when the PSD runs too, download the data first
(``msnoise utils download``).

Parameters
----------

.. msnoise-params:: amplitude

Processing
----------

Per channel and segment (gaps split the day; the neighbouring days are read,
so midnight is not a segment end): linear detrend, cosine taper of
``max(10 s, 2/fmin)``, response removal if :confval:`amplitude.amp_remove_response`
(ground velocity, m/s), optional integration to displacement
(:confval:`amplitude.amp_envelope_integrate`), then per band a zero-phase
Butterworth band-pass of order :confval:`amplitude.amp_filter_order` (forward
and backward). Blocks within ``taper + 2/fmin`` seconds of a segment end are
NaN: the taper and the filter lower the amplitude there.

- **Envelope**: modulus of the analytic signal (Hilbert transform),
  aggregated (:confval:`amplitude.amp_envelope_agg`) in blocks of
  ``1/amp_envelope_rate`` s.
- **Distribution**: per window of :confval:`amplitude.amp_stats_window` s,
  the 0.135, 2.275, 16, 84, 97.725 and 99.865 percentiles give I68, I95, I99;
  σ2 = I95/I68, σ3 = I99/I68, peak factor pf = I99/I95, P84STD = P84/σ,
  SI68 = \|P84/P16\|, SI95 = \|P97.725/P2.275\| (Gaussian: 2, 3, 1.5, 1, 1, 1).
- **Noise class**: the first matching step of Table 5 of
  :footcite:t:`GroosRitter2009`: 1 Gaussian, 2 small deviations, 3 and 4
  positive kurtosis (moderate, transients), 5 negative kurtosis or multimodal,
  6 asymmetric, 10–13 corrupt data (zeros, extreme values or clipping,
  artefacts; the tests in nm/s only with the response removed); 0 no step
  matches, -1 no data. The thresholds were derived on 4-h windows at 100 Hz:
  shorter windows have noisier tail percentiles and fewer NC1/NC2 windows.

Times are block starts (``[t, t + dt)``) on a grid from 00:00 UTC.

**Rerun after a change of these parameters:** ``msnoise reset amplitude -a -d``, then ``msnoise utils run-workflow`` (:ref:`reprocess_data`).

Outputs
-------

One NetCDF per channel and day, under ``<output_folder>/amplitude_N/_output/``::

    envelope/<NET.STA.LOC.CHAN>/<YYYY-MM-DD>.nc       ENV(band, times)
    distribution/<NET.STA.LOC.CHAN>/<YYYY-MM-DD>.nc   I68 … SI95, noise_class (band, times)

Reading the results
-------------------

With ``r = MSNoiseResult.from_ids(db, amplitude=1)`` (``window``: a pandas
offset, ``"1min"``, ``"10min"``, ``"1h"``; windows labelled by their start;
the ratios are computed when read, nothing more is stored):

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Method
     - Returns
   * - ``r.get_envelope(seed, start, end, band)``
     - the stored envelopes, ``ENV(band, times)``
   * - ``r.get_rsam(seed, "1-5", window="10min")``
     - RSAM: one band, mean per window
   * - ``r.get_ssam(seed, window="10min")``
     - SSAM: all bands, mean per window
   * - ``r.get_dsar(seed, "4.5-8", "8-16")``
     - DSAR: low/high band ratio per window (daily medians:
       ``.resample(times="1D").median()``; displacement with
       ``amp_envelope_integrate = Y``)
   * - ``r.get_sara_ratio(seed_a, seed_b, "5-15", window="10min")``
     - SARA: one band at two stations (median-normalised, or ``site_terms=``)
   * - ``r.get_amplitude_stats(seed, start, end, band)``
     - I68 … SI95 and ``noise_class`` per window
   * - ``r.get_noise_class_counts(seed, window="1D")``
     - fraction of the windows in each class, per day

Which amplitude? :ref:`step_psd_rms` gives response-corrected band RMS from
the PPSD (windows of ``psd_ppsd_length``); the envelopes give band amplitudes
every second or so, for RSAM, DSAR and SARA.

Check
-----

- ``msnoise stats plot-amplitude NET.STA.LOC.CHAN``: envelopes, noise classes
  and their daily fractions; ``msnoise stats plot-sara A B --band 5-15``
  (:mod:`msnoise.plots.amplitude`).
- Worked example: :doc:`/notebooks/nb_case_amplitude` (Ridgecrest 2019); a
  reproduced paper:
  Taisne et al. (2011), SARA of a dike intrusion
  (``2011_Taisne_PitonDeLaFournaise`` in the MSNoise Reproducible Papers).

.. footbibliography::
"""
from .core import log as _log
import traceback
import numpy as np
from obspy.core import UTCDateTime
from .core.db import connect, get_logger
from .core.stations import (get_data_availability, get_station,
                            resolve_data_source, read_waveforms_from_availability)
from .core.fdsn import is_remote_source, fetch_raw_waveforms
from .core.workflow import resilient_worker, massive_update_job, claimed_batches
from .core.signal import preload_instrument_responses
from .core import amplitude as amp

CATEGORY = "amplitude"


def _components(value):
    if isinstance(value, (list, tuple)):
        return [str(c).strip().upper() for c in value if str(c).strip()] or ["Z"]
    return [c.strip().upper() for c in str(value or "Z").split(",") if c.strip()]


def _day_datasets(segments, day, bands_env, bands_st, prm, units, seed_id):
    """``(envelope Dataset | None, distribution Dataset | None)`` of one channel-day."""
    import xarray as xr
    d0 = UTCDateTime(day).timestamp
    t_day = np.datetime64(day, "ns")
    out_env = out_st = None
    attrs = {"seed_id": seed_id, "units": units, "filter": "butterworth zero-phase",
             "filter_order": int(prm.amp_filter_order),
             "taper_s": amp.taper_seconds((bands_env or []) + (bands_st or [])),
             "time_label": "block start"}
    if bands_env:
        env = amp.envelope_day(segments, d0, bands_env, rate=float(prm.amp_envelope_rate),
                               agg=str(prm.amp_envelope_agg), order=int(prm.amp_filter_order),
                               integrate=bool(prm.get("amp_envelope_integrate", False)))
        if np.isfinite(env).any():
            dt = 1.0 / float(prm.amp_envelope_rate)
            times = t_day + (np.arange(env.shape[1]) * dt * 1e9).astype("timedelta64[ns]")
            out_env = xr.Dataset(
                {"ENV": (("band", "times"), env.astype(np.float32))},
                coords={"band": amp.band_labels(bands_env), "times": times,
                        "fmin": ("band", [b[0] for b in bands_env]),
                        "fmax": ("band", [b[1] for b in bands_env])},
                attrs=dict(attrs, rate=float(prm.amp_envelope_rate),
                           agg=str(prm.amp_envelope_agg),
                           edge_s=amp.edge_seconds(bands_env)))
            out_env["ENV"].attrs["units"] = (
                ({"m/s": "m", "counts": "counts s"}[units])
                if prm.get("amp_envelope_integrate", False) else units)
            out_env.attrs["integrated"] = int(bool(prm.get("amp_envelope_integrate", False)))
    if bands_st:
        st, cls = amp.distribution_day(segments, d0, bands_st, window=float(prm.amp_stats_window),
                                       order=int(prm.amp_filter_order), units=units,
                                       amplitudes=tuple(prm.get("amp_nc_amplitudes",
                                                                amp.NC_AMPLITUDES)))
        if (cls >= 0).any():
            w = float(prm.amp_stats_window)
            times = t_day + (np.arange(cls.shape[1]) * w * 1e9).astype("timedelta64[ns]")
            dv = {k: (("band", "times"), v.astype(np.float32)) for k, v in st.items()}
            dv["noise_class"] = (("band", "times"), cls.astype(np.int8))
            out_st = xr.Dataset(
                dv, coords={"band": amp.band_labels(bands_st), "times": times,
                            "fmin": ("band", [b[0] for b in bands_st]),
                            "fmax": ("band", [b[1] for b in bands_st])},
                attrs=dict(attrs, window_s=w, edge_s=amp.edge_seconds(bands_st),
                           reference="Groos & Ritter 2009, GJI 179:1213, Table 5"))
            out_st["noise_class"].attrs.update(
                flag_values=list(amp.CLASS_NAMES),
                flag_meanings=" ".join(v.replace(" ", "_").replace("/", "")
                                       for v in amp.CLASS_NAMES.values()))
            for k in ("I68", "I95", "I99", "I100"):
                out_st[k].attrs["units"] = units
    return out_env, out_st


@resilient_worker
def main(loglevel="INFO", chunk_size=0):
    """Worker of ``msnoise stats compute-amplitude``: band envelopes and amplitude distributions per station, channel and day, written as NetCDF.

    :param chunk_size: split a day's stations into batches of this size (0: no split).
    """
    logger = get_logger(f"msnoise.{CATEGORY}", loglevel, with_pid=True)
    _log.start(logger, CATEGORY)
    from .core.io import xr_save_amplitude

    db = connect()
    responses = None
    _no_resp = set()

    for batch in claimed_batches(db, CATEGORY, group_by="day_lineage",
                                 chunk_size=chunk_size, loglevel=loglevel):
        jobs, step, params = batch["jobs"], batch["step"], batch["params"]
        prm = params.amplitude
        output_folder = params.global_.output_folder
        comps = _components(prm.amp_components)
        bands_env = (amp.parse_bands(prm.amp_envelope_bands, "amp_envelope_bands")
                     if prm.amp_compute_envelope else [])
        bands_st = (amp.parse_bands(prm.amp_stats_bands, "amp_stats_bands")
                    if prm.amp_compute_stats else [])
        if not bands_env and not bands_st:
            logger.warning("amp_compute_envelope and amp_compute_stats are both N: nothing to do")
            massive_update_job(db, jobs, "D")
            continue
        remove = bool(prm.amp_remove_response)
        if remove and responses is None:
            responses = preload_instrument_responses(db, return_format="inventory")
        pad = amp.edge_seconds(bands_env + bands_st) + 1.0

        first_net, first_sta, _ = jobs[0].pair.split(".")
        remote = is_remote_source(resolve_data_source(db, get_station(db, first_net, first_sta)).uri)

        done, failed = [], []
        for job in jobs:
            net, sta, loc = job.pair.split(".")
            t_start = UTCDateTime(job.day) - pad
            t_end = UTCDateTime(job.day) + 86400 + pad
            try:
                if remote:
                    st = fetch_raw_waveforms(db, [job], job.day, params, t_start=t_start,
                                             t_end=t_end, components=comps)
                else:
                    da = get_data_availability(db, net=net, sta=sta, loc=loc,
                                               starttime=t_start.datetime,
                                               endtime=t_end.datetime)
                    st = (read_waveforms_from_availability(db, da, t_start, t_end, logger=logger)
                          if da else None)
                if not st:
                    logger.warning(f"No data for {job.pair} {job.day} — marking Failed")
                    failed.append(job)
                    continue
                st.merge()
                st = st.split()
            except Exception:  # noqa: BLE001 (logged, job Failed)
                logger.warning(f"Reading {job.pair} {job.day} failed:")
                traceback.print_exc()
                failed.append(job)
                continue

            ok = True
            for comp in comps:
                sel = st.select(component=comp)
                if not sel:
                    continue
                units = "counts"
                if remove:
                    try:
                        sel = sel.copy()
                        for tr in sel:
                            nyq = tr.stats.sampling_rate / 2
                            f = list(prm.amp_response_prefilt)
                            if f[3] >= nyq:   # keep the corners below Nyquist
                                f[2], f[3] = min(f[2], 0.9 * nyq), 0.98 * nyq
                            tr.detrend("linear")
                            tr.remove_response(inventory=responses, output="VEL",
                                               pre_filt=f, taper=False)
                        units = "m/s"
                    except Exception:  # noqa: BLE001 (no usable response)
                        if sel[0].id not in _no_resp:
                            _no_resp.add(sel[0].id)
                            logger.warning(f"{sel[0].id}: no usable instrument response, "
                                           "skipped (amp_remove_response = Y)")
                        continue
                for cha in sorted({tr.stats.channel for tr in sel}):
                    trs = sel.select(channel=cha)
                    tr0 = trs[0]
                    seed_id = f"{tr0.stats.network}.{tr0.stats.station}.{tr0.stats.location}.{cha}"
                    segs = [(tr.stats.starttime.timestamp, tr.stats.sampling_rate,
                             tr.data) for tr in trs]
                    try:
                        env, dist = _day_datasets(segs, job.day, bands_env, bands_st,
                                                  prm, units, seed_id)
                        if env is not None:
                            xr_save_amplitude(output_folder, step.step_name, "envelope",
                                              seed_id, job.day, env)
                        if dist is not None:
                            xr_save_amplitude(output_folder, step.step_name, "distribution",
                                              seed_id, job.day, dist)
                    except Exception:  # noqa: BLE001 (logged, job Failed)
                        logger.error(f"Amplitude of {seed_id} {job.day} failed:")
                        traceback.print_exc()
                        ok = False
            del st
            (done if ok else failed).append(job)

        if done:
            massive_update_job(db, done, "D")
        if failed:
            massive_update_job(db, failed, "F")
        # terminal step: nothing to propagate

    _log.end(logger, CATEGORY)
