r""".. _step_wct:

Wavelet coherence: delays per frequency
=======================================

Computes the wavelet coherence transform (WCT, :footcite:t:`Grinsted2004`;
Morlet CWT, :footcite:t:`TorrenceCompo1998`) between each moving stack and
the reference, and from its phase the delay :math:`\delta t(f, t)` at every
frequency and lag. dt/t per frequency is then fitted by
:mod:`msnoise.s09_compute_wct_dtt` (:footcite:t:`Mao2020`).

Use it for dv/v as a function of frequency (depth sensitivity) from one run.
Alternatives on the same stacks: :mod:`MWCS <msnoise.s05_compute_mwcs>` and
:mod:`stretching <msnoise.s10_stretching>`.

Run
---

.. code-block:: sh

    msnoise cc dtt compute-wct           # msnoise -t 4 cc dtt compute-wct: 4 workers

With :confval:`wavelet.wct_compute_dtt` ``Y`` (default) this step also does
the dt/t of every downstream ``wavelet_dtt`` config set in the same pass
("fused mode", below); ``compute-wct-dtt`` then has nothing left to do.

Parameters
----------

.. msnoise-params:: wavelet

Also used: :confval:`stack.mov_stack`, :confval:`refstack.ref_begin`,
:confval:`refstack.ref_end`, :confval:`cc.components_to_compute`, and in
fused mode the ``wavelet_dtt`` parameters.

Outputs
-------

- Fused mode (default): no WCT file; the dt/t per frequency is written as the
  output of the ``wavelet_dtt`` step (see :mod:`msnoise.s09_compute_wct_dtt`).
- Standard mode (``wct_compute_dtt = N``): one NetCDF per pair, component and
  moving stack::

      <output_folder>/<lineage>/wavelet_N/_output/<mov_stack>/<comp>/<sta1>_<sta2>.nc

  variables ``WXamp`` (cross-wavelet amplitude), ``Wcoh`` (coherence) and
  ``WXdt`` (delay, s), dimensions ``(times, freqs, taxis)``, and ``KAPPA``
  (delay calibration, below) and ``TEFF`` (effective lag of each sample, s,
  for the dt/t errors), ``(freqs, taxis)`` for a fixed reference,
  ``(times, freqs, taxis)`` for a rolling one.

In Python, with ``r`` an :ref:`MSNoiseResult <msnoise_result>`:

.. code-block:: python

    ds = r.get_wct(pair="BE.UCC.00:BE.MEM.00", components="ZZ",
                   mov_stack=("1D", "1D"))     # standard mode only

Check
-----

- ``msnoise cc dtt dvv plot wavelet-dvv``: dv/v per frequency and time
  (:mod:`msnoise.plots.wavelet_dtt_dvv`).
- Benchmark on a known dv/v: :doc:`/notebooks/nb_unit_07_wct`.

.. figure:: /.static/benchmarks/unit_07_coherence_delays.png
   :width: 100%
   :alt: Two lag-frequency maps: coherence (left) and delay (right, red at
         negative lags, blue at positive lags). White curves mark the lag window
         at each frequency.

   What the benchmark shows (Benchmark 07): coherence (left) and delay (right,
   where the coherence is above 0.6) for a dv/v of +0.2 % at every frequency.
   The delays grow with lag, with opposite signs on the two sides. White
   lines: the lag window of each frequency, later and longer at low
   frequency.

How it works
------------

.. msnoise-flow:: msnoise.s08_compute_wct.main
   :caption: The worker, drawn from the ``# flow:`` comments in the code
      (:mod:`msnoise.core.flowchart`).

**Wavelet transform.** Each trace :math:`x(t)` (reference :math:`r`,
current stack :math:`c`) is transformed with a Morlet wavelet
(:footcite:t:`TorrenceCompo1998`, computed in the Fourier domain):

.. math::

    W_x(s, t) = \mathcal{F}^{-1}\!\left\{\sqrt{\frac{2\pi s}{\Delta t}}\;
        \hat{x}(\omega)\, \hat{\psi}^*(s\,\omega)\right\}(t),
    \qquad
    \hat{\psi}(s\omega) = \pi^{-1/4}\, e^{-(s\omega - \omega_0)^2/2},

with :math:`\Delta t` the sampling interval and :math:`\omega_0 = 6`
(:confval:`wavelet.wavelet_type`). The scale of
frequency :math:`f` is :math:`s = 1/(\lambda f)`, the Fourier factor
:math:`\lambda = 4\pi/(\omega_0 + \sqrt{2+\omega_0^2})` (:math:`s \approx
1/(1.03 f)`).

**Cross-spectrum and coherence** (:footcite:t:`Grinsted2004`;
:footcite:t:`TorrenceWebster1999`):

.. math::

    W_{rc}(s, t) = W_r(s, t)\, W_c^*(s, t),
    \qquad
    R^2(s, t) = \frac{\left|S\!\left(s^{-1} W_{rc}\right)\right|^2}
        {S\!\left(s^{-1}|W_r|^2\right)\, S\!\left(s^{-1}|W_c|^2\right)},

where :math:`S` smooths along time (a Gaussian of standard deviation
:math:`\sqrt{2 n_t}\,s`, :math:`n_t` = :confval:`wavelet.wct_nt`) and along
scale (a moving average over :confval:`wavelet.wct_ns_octaves` octaves,
edges reflected).
:math:`0 \le R^2 \le 1` is ``Wcoh``; :math:`|W_{rc}|` is ``WXamp``.

**Delay.** The phase of the smoothed cross-spectrum gives the delay of the
current trace at every frequency and lag (:footcite:t:`Mao2020`, eq. 1):

.. math::

    \delta t(f, t) = \frac{\arg S\!\left(s^{-1} W_{rc}\right)}{2\pi f},

is ``WXdt``. It is the delay of a dv/v at an effective lag
:math:`t/\kappa(f, t)`, not at the lag :math:`t` of the sample: at the edges
of a band the signal under the wavelet is not at the wavelet's frequency
(2–8 Hz: 0.85 of the delay at 8 Hz, 1.16 at 2 Hz with :math:`t`), and the
wavelet and the time smoothing weight the lags by the power, which decays
along the coda (0.1 Hz: 4–8 % low). :math:`\kappa` (``KAPPA``) is the
true / measured delay for the reference stretched by 0.01 %, a
least-squares ratio over about 10 periods of lag
(:func:`~msnoise.core.signal.wct_kappa`). The dt/t fit uses :math:`t/\kappa`
as the lag, so ``WXdt`` stays a phase over :math:`2\pi f` and wraps every
:math:`1/f`, as the phase-circle fit expects. Noise-free synthetics then
give the dv/v within 2–4 % at every frequency (was up to 16 %) and 1 % for
the band, for delays below about one period. A ratio per sample was exact
on noise-free data but doubled the scatter on real 1-day stacks: it follows
details of the reference that a noisy day does not share. It is kept as
``TEFF`` (:func:`~msnoise.core.signal.wct_lagmap`): the departure of the
delays from :math:`t/\kappa` is a misfit proportional to dv/v, the same for
every day, that the dt/t errors leave out (:mod:`msnoise.s09_compute_wct_dtt`). A phase is only defined within
:math:`\pm\pi`: the delay is unambiguous for :math:`|\delta t| < 1/(2f)`. Kernel:
:func:`msnoise.core.signal.apply_wct`; smoothing:
:func:`msnoise.core.signal.smoothCFS`.

**Periods and octaves.** Every WCT parameter follows the wavelet, so the
results do not depend on the band, the sampling rate or the grid density:

- **grid**: :confval:`wavelet.wct_vpo` frequencies per octave between
  :confval:`wavelet.wct_freqmin` and :confval:`wavelet.wct_freqmax`
  (:func:`~msnoise.core.signal.wct_frequencies`, as MATLAB ``wcoherence``
  and :footcite:t:`Mao2020`);
- **scale smoothing**: :confval:`wavelet.wct_ns_octaves` octaves at every
  frequency;
- **time smoothing**: :math:`\sqrt{2\,n_t}\times` scale, :math:`n_t` =
  :confval:`wavelet.wct_nt` (0.25, the MATLAB value; on synthetic CCFs the
  earlier default 5 underestimated dv/v by about 20 %: the smoothing mixes
  neighbouring lags);
- **lag window**: :confval:`wavelet_dtt.wct_width` seconds, at least
  :confval:`wavelet_dtt.wct_codacycles` periods
  (:mod:`msnoise.s09_compute_wct_dtt`); errors from the decorrelation time
  in periods.

The grid only samples the transform. A band holds about
:math:`\ln(f_{max}/f_{min})/0.46` independent frequencies (3 for 0.5–2 Hz,
5 for 0.1–1 Hz: the wavelet bandwidth and the scale smoothing set it), the
same with 8 or 24 frequencies per octave; more frequencies cost time and
storage, not information. On synthetic CCFs (0.02–8 Hz, SNR 0.5–10, 60
realisations, :doc:`/notebooks/nb_unit_07_wct`) the band dv/v has the same
bias and scatter with 8, 12 or 24 frequencies per octave and with a smoothing
of 0.25 or 0.6 octave; 8 per octave is 4–7× faster and 4–6× smaller than the
100-point linear grid of earlier versions (whose lower scatter at high SNR
came from weighting the high frequencies, not from more information).

The band dv/v (aggregate step) is the median (default) or mean over the grid
(:confval:`wavelet_dtt_dvv.dvv_freq_agg`): on a log grid, every octave counts
the same. The per-frequency dv/v of noisy stacks has heavy tails (a few
frequencies far off), so the median is the default: on real 1-day stacks
with a known dv/v added (:ref:`test data <test_data>`), the error of the
median was a third of that of the mean.

**Phase wrap.** The delay is unambiguous while :math:`|\delta t| =
|dv/v|\, t < 1/(2f)`: at high frequency and late lag a moderate dv/v wraps
and is measured wrong (0.5 % at 15 s is already too much at 8 Hz). ``msnoise
config check`` gives the largest measurable :math:`|dv/v|` for the
``wavelet_dtt`` lag window; keep the window early at high frequency.

**Fused mode** (``wct_compute_dtt = Y``). For each day, the WCT arrays go
straight to :func:`~msnoise.core.signal.compute_wct_dtt` for every downstream
``wavelet_dtt`` config set; only ``DTT/ERR/COH`` per frequency are written.
One pair, one component, one year with default parameters: ~280 MB of
compressed WCT arrays against ~150 KB of dt/t. Several ``wavelet_dtt`` sets
(e.g. 0.1–0.5 Hz and 0.5–1 Hz) are done in one pass.

**Standard mode** (``wct_compute_dtt = N``) keeps the full arrays: use it to
re-run ``wavelet_dtt`` with other parameters without recomputing the
transform, or to look at the WCT images.

With :confval:`wavelet.wct_whiten` the stack and reference are first divided
by their smoothed amplitude spectra (:ref:`whitening_dvv`).

.. footbibliography::
"""

from .core import log as _log
import ast
import time
import numpy as np
import xarray as xr
from .core.db import connect, get_logger
from .core.rotation import components_with_rotated, is_rotated_only
from .core.workflow import (resilient_worker, compute_rolling_ref, drop_rows_without_ref, labels_for_days, get_next_lineage_batch,
                             get_step_successors, get_t_axis, is_next_job_for_step,
                             massive_update_job, propagate_downstream,
                             refstack_is_rolling, resolve_lineage_params)
from .core.signal import (xwt, prepare_ref_wct, apply_wct, wct_kappa, wct_lagmap,
                          get_wavelet_type, whiten_ccf)
from .core.compute import compute_wct_dtt_batch, build_wct_dtt_dataset
from .core.io import xr_get_ccf, xr_get_ref, xr_save_wct, xr_save_wct_dtt

@resilient_worker
def main(loglevel="INFO"):
    """Worker of ``msnoise cc dtt compute-wct``: claims WCT batches (one pair, a set of days) and computes the WCT, and in fused mode the dt/t, of each moving stack against the reference.

    See :mod:`msnoise.s08_compute_wct` for the fused and standard modes.
    """
    global logger
    logger = get_logger('msnoise.wavelet', loglevel, with_pid=True)
    _log.start(logger, 'wavelet')

    db = connect()

    # flow: ? next batch To do (one pair, a set of days)
    while is_next_job_for_step(db, step_category="wavelet"):
        # flow: Claim the batch, mark it In progress
        batch = get_next_lineage_batch(db, step_category="wavelet", group_by="pair_lineage",
                                       loglevel=loglevel)

        if batch is None:
            time.sleep(np.random.random())
            continue

        jobs = batch["jobs"]
        pair = batch["pair"]
        days = batch["days"]
        params = batch["params"]
        lineage_names = batch["lineage_names_upstream"]
        lineage_names_ref = batch["lineage_names_ref"]
        lineage_names_mov = batch["lineage_names_mov"]
        lineage_str = batch["lineage_str"]
        step = batch["step"]
        missing_ref = False
        failed = False   # an unexpected error in the batch: mark it Failed
        root = params.global_.output_folder

        logger.debug(f"New WCT Job: pair={pair} n_days={len(days)} lineage={lineage_str}")

        taxis = get_t_axis(params)

        station1, station2 = pair.split(":")

        # Respect filter CC/SC/AC flags — skip pair types never computed
        if station1 == station2:
            if not (params.filter.SC or params.filter.AC):
                massive_update_job(db, jobs, "D")  # pair type off: nothing to do
                continue
            components_to_compute = components_with_rotated(
                params, params.cc.components_to_compute_single_station)
        else:
            if not params.filter.CC:
                massive_update_job(db, jobs, "D")  # pair type off: nothing to do
                continue
            components_to_compute = components_with_rotated(
                params, params.cc.components_to_compute)

        mov_stacks = params.stack.mov_stack
        goal_sampling_rate = params.cc.cc_sampling_rate

        # Filter frequency range from the wavelet step config
        freqmin = params.wavelet.wct_freqmin
        freqmax = params.wavelet.wct_freqmax

        # Wavelet computation parameters from the wavelet step config
        ns = float(params.wavelet.wct_ns_octaves)   # scale smoothing, octaves
        nt = params.wavelet.wct_nt
        vpo = params.wavelet.wct_vpo
        wct_norm = params.wavelet.wct_norm
        _wt_raw = (params.wavelet.wavelet_type or "").strip()
        try:
            wavelet_type = tuple(ast.literal_eval(_wt_raw)) if _wt_raw else ("Morlet", 6.)
        except Exception:
            logger.warning(f"Could not parse wavelet_type {_wt_raw!r}, using Morlet(6)")
            wavelet_type = ("Morlet", 6.)

        logger.debug(f"WCT params: freqmin={freqmin} freqmax={freqmax} "
                    f"ns={ns} octave nt={nt} vpo={vpo}")

        # ── Fused mode: resolve all downstream wavelet_dtt configs ───────────
        compute_dtt_inline = bool(getattr(params.wavelet, "wct_compute_dtt", True))
        dtt_configs = []  # list of (dtt_step, dtt_params) for all wavelet_dtt_N
        # flow: Fused mode (wct_compute_dtt): find the downstream wavelet_dtt config sets
        if compute_dtt_inline:
            for dtt_step in get_step_successors(db, step.step_id):
                if dtt_step.category != "wavelet_dtt":
                    continue
                dtt_lineage = batch["lineage_names"] + [dtt_step.step_name]
                try:
                    _, _, dtt_params = resolve_lineage_params(db, dtt_lineage)
                    dtt_configs.append((dtt_step, dtt_params, dtt_lineage))
                except Exception as e:
                    logger.warning(
                        f"Could not resolve params for {dtt_step.step_name}: {e}; "
                        "will fall back to storing WCT files."
                    )
            if dtt_configs:
                logger.debug(
                    f"Fused mode: computing DTT inline for "
                    f"{[d[0].step_name for d in dtt_configs]}"
                )
            else:
                logger.warning(
                    "wct_compute_dtt=True but no wavelet_dtt steps found downstream; "
                    "falling back to storing WCT files."
                )
                compute_dtt_inline = False

        # Build the mother wavelet object once — same for all components/stacks/days
        mother = get_wavelet_type(wavelet_type)

        # Pre-compute interstation distance for fused dynamic-lag DTT
        _dist = 0.0
        if compute_dtt_inline and dtt_configs:
            _needs_dist = any(
                str(d[1].wavelet_dtt.wct_lag or "static") == "dynamic"
                for d in dtt_configs
            )
            if _needs_dist:
                try:
                    from .core.stations import get_station, get_interstation_distance
                    n1, s1_, l1 = station1.split(".")
                    n2, s2_, l2 = station2.split(".")
                    _sta1 = get_station(db, n1, s1_)
                    _sta2 = get_station(db, n2, s2_)
                    if _sta1 and _sta2 and station1 != station2:
                        _dist = get_interstation_distance(
                            _sta1, _sta2, _sta1.coordinates)
                except Exception as _e:
                    logger.debug(f"Could not compute interstation distance: {_e}")

        # whitening (wct_whiten) in the wavelet band; single-station pairs:
        # mute the lags before the earliest WCT lag window (zero-lag peak)
        _whiten = None
        if params.wavelet.wct_whiten:
            _mute = None
            if station1 == station2:
                _starts = [float(getattr(d[1].wavelet_dtt, "wct_ac_minlag", 5.0)) for d in
                           (dtt_configs or []) if hasattr(d[1], "wavelet_dtt")]
                _mute = min(_starts) if _starts else 5.0
            _whiten = dict(taxis=taxis, fs=goal_sampling_rate,
                           freqmin=freqmin, freqmax=freqmax,
                           smooth=params.wavelet.wct_whiten_smooth, mute=_mute)

        # flow: ? each component
        for component in components_to_compute:
            # Skip component types not enabled in filter config
            if station1 == station2:
                _is_ac = len(component) >= 2 and component[0] == component[-1]
                if _is_ac and not params.filter.AC:
                    continue
                if not _is_ac and not params.filter.SC:
                    continue
            rolling_mode = refstack_is_rolling(params)
            ref_wct_data = None  # pre-computed ref CWT for Mode A (set below)

            # flow: ? fixed reference?
            if not rolling_mode:
                # Mode A: load fixed REF from disk (skip if no refstack in lineage)
                # flow: Read the REF (whitened if wct_whiten), precompute its wavelet transform
                if lineage_names_ref is None:
                    ref = None
                    ori_waveform = None
                else:
                    try:
                        ref_da = xr_get_ref(root, lineage_names_ref, station1, station2,
                                            component, taxis, ignore_network=True)
                        ref = ref_da.values
                        if _whiten is not None:
                            ref = whiten_ccf(ref, **_whiten)
                        if wct_norm:
                            ori_waveform = ref / ref.max()
                        else:
                            ori_waveform = ref
                    except FileNotFoundError as fp:
                        if is_rotated_only(params, component):
                            logger.warning(f"{station1}:{station2} {component}: no "
                                           f"rotated reference (run 'msnoise cc "
                                           f"rotate'; it needs the full Z/E/N tensor "
                                           f"of the pair); skipped.")
                            continue
                        logger.error(f"No reference stack {fp}: run 'msnoise cc "
                                     f"stack_refstack' (after 'msnoise cc stack') "
                                     f"before the wavelet step; these jobs are "
                                     f"marked Failed.")
                        missing_ref = True
                        continue
                    except Exception as e:
                        logger.error(f"Error getting reference waveform: {str(e)}")
                        failed = True
                        continue

                if not len(ref):
                    continue

                # Pre-compute CWT + smoothed power of the reference ONCE.
                # In Mode A the reference never changes, so we avoid repeating
                # this O(N·S) computation for every day in the time loop.
                try:
                    ref_wct_data = prepare_ref_wct(
                        ori_waveform, goal_sampling_rate,
                        ns, float(nt), int(vpo),
                        freqmin, freqmax, mother
                    )
                    # Extract freqs/coi for Dataset construction later
                    # (index, not fixed-width unpack: the tuple is opaque)
                    freqs, coi = ref_wct_data[3], ref_wct_data[4]
                except Exception as e:
                    logger.error(f"Error preparing ref WCT: {str(e)}, falling back to xwt()")
                    ref_wct_data = None
            # Mode B: ori_waveform and ref_wct_data set per time-step below

            # flow: ? each moving stack
            for mov_stack in mov_stacks:
                WXamp_list = []
                WXcoh_list = []
                WXdt_list = []
                kappa_list = []
                teff_list = []
                dates_list = []
                # Fused mode: per-wavelet_dtt accumulation — {dtt_step_name: {rows}}
                dtt_accum = {
                    d[0].step_name: {"dtt": [], "err": [], "coh": [], "freqs_subset": None}
                    for d in dtt_configs
                } if compute_dtt_inline else {}

                # flow: Read the stacks of the batch's days (whitened if wct_whiten); rolling reference: mean of earlier stacks
                try:
                    data = xr_get_ccf(root, lineage_names_mov, station1, station2,
                                      component, mov_stack, taxis)
                except FileNotFoundError as fp:
                    if is_rotated_only(params, component):
                        logger.warning("%s:%s %s %s: no rotated stack (run 'msnoise cc rotate' for this moving stack); skipped." % (station1, station2, component, mov_stack))
                    else:
                        logger.error(f"FILE DOES NOT EXIST: {fp}, skipping")
                    continue

                # ── Time filtering ───────────────────────────────────────
                # rolling reference from the FULL series (independent of the
                # job batching), then keep the days of this batch
                data = data.dropna("times", how="all")
                mask = labels_for_days(data.coords["times"].values, days, mov_stack)
                if rolling_mode:
                    ref_rolling = compute_rolling_ref(
                        data, params.refstack.ref_begin, params.refstack.ref_end
                    )[mask]
                data = data.isel(times=mask)
                if rolling_mode:
                    data, ref_rolling = drop_rows_without_ref(
                        data, ref_rolling, f"{station1}:{station2} {component}")
                if not data.sizes["times"]:
                    continue

                # Materialise the full CCF array once before the time loop —
                # avoids a disk read per iteration now that data is lazy.
                data_np = data.values  # shape: (times, taxis)
                if _whiten is not None:
                    data_np = whiten_ccf(data_np, **_whiten)
                    if rolling_mode:
                        ref_rolling = whiten_ccf(ref_rolling, **_whiten)

                # flow: ? each stack
                for _i_row, date in enumerate(data.coords["times"].values):
                    waveform = data_np[_i_row]
                    if wct_norm:
                        new_waveform = waveform / waveform.max()
                    else:
                        new_waveform = waveform

                    if rolling_mode:
                        _rr = ref_rolling[_i_row]
                        ori_waveform = _rr / _rr.max() if wct_norm else _rr
                        # Mode B: no pre-computed ref (changes every step)
                        cur_ref_data = None
                    else:
                        cur_ref_data = ref_wct_data

                    try:
                        # flow: Wavelet coherence with the reference: amplitude, coherence, delay per frequency and lag (apply_wct)
                        if cur_ref_data is not None:
                            # Mode A fast path: ref CWT already computed
                            WXamp, WXspec, WXangle, Wcoh, WXdt, freqs, coi = apply_wct(
                                cur_ref_data, new_waveform
                            )
                            kappa = wct_kappa(cur_ref_data)
                            teff = wct_lagmap(cur_ref_data)
                        else:
                            # Mode B or fallback: full xwt each call
                            WXamp, WXspec, WXangle, Wcoh, WXdt, freqs, coi, kappa, teff = xwt(
                                ori_waveform, new_waveform, goal_sampling_rate,
                                ns, float(nt), int(vpo),
                                freqmin, freqmax, wavelet_type, return_kappa=True,
                                return_lagmap=True
                            )
                        # flow: ? fused mode?
                        if compute_dtt_inline and dtt_configs:
                            # Fused: compute DTT for each downstream config now,
                            # while WXamp/Wcoh/WXdt are hot in memory
                            # flow: dt/t per frequency for each wavelet_dtt set (compute_wct_dtt)
                            for dtt_step, dtt_params, _dtt_lin in dtt_configs:
                                sname = dtt_step.step_name
                                acc   = dtt_accum[sname]
                                try:
                                    dtt_row, err_row, coh_row, freqs_sub = compute_wct_dtt_batch(
                                        freqs, taxis, WXamp, Wcoh, WXdt,
                                        dtt_params, dist=_dist, kappa=kappa, lagmap=teff,
                                        autocorrelation=(station1 == station2
                                                         and component[0] == component[-1]),
                                        single_station=(station1 == station2),
                                    )
                                    acc["dtt"].append(dtt_row)
                                    acc["err"].append(err_row)
                                    acc["coh"].append(coh_row)
                                    if acc["freqs_subset"] is None:
                                        acc["freqs_subset"] = freqs_sub
                                except Exception as e_dtt:
                                    logger.error(
                                        f"Fused DTT error for {sname}/{date}: {e_dtt}"
                                    )
                                    failed = True
                            dates_list.append(date)
                        else:
                            # flow: Keep the WCT arrays
                            # Standard mode: accumulate WCT arrays for file storage
                            WXamp_list.append(WXamp)
                            WXcoh_list.append(Wcoh)
                            WXdt_list.append(WXdt)
                            kappa_list.append(kappa)
                            teff_list.append(teff)
                            dates_list.append(date)
                    except Exception as e:
                        logger.error(f"Error in WCT for {date}: {str(e)}")
                        failed = True
                        continue

                if not dates_list:
                    continue

                # flow: ? fused mode?
                if compute_dtt_inline and dtt_configs:
                    # ── Fused mode: save one WCT-DTT file per wavelet_dtt config ──
                    # flow: Write DTT, ERR, COH of each wavelet_dtt set
                    for dtt_step, _dtt_params, dtt_lineage in dtt_configs:
                        sname = dtt_step.step_name
                        acc   = dtt_accum[sname]
                        if not acc["dtt"]:
                            continue
                        freqs_sub = acc["freqs_subset"]
                        if freqs_sub is None or len(freqs_sub) == 0:
                            logger.warning(
                                f"No frequencies in DTT band for {sname}, skipping"
                            )
                            continue
                        ds_dtt = build_wct_dtt_dataset(
                            dates_list, acc["dtt"], acc["err"], acc["coh"],
                            acc["freqs_subset"],
                        )
                        try:
                            # Write to the wavelet_dtt step's own output path,
                            # using the upstream lineage (without wavelet_dtt_N)
                            # so the path matches what s09 / wavelet_dtt_dvv expects.
                            xr_save_wct_dtt(
                                root, batch["lineage_names"], sname,
                                station1, station2, component, mov_stack,
                                taxis, ds_dtt,
                            )
                            logger.debug(
                                f"Fused DTT saved: {sname}/{station1}:{station2}"
                                f"/{component}/{mov_stack}"
                            )
                        except Exception as e:
                            logger.error(
                                f"Error saving fused DTT for {sname}: {e}"
                            )
                            failed = True
                else:
                    # flow: Write WXamp, Wcoh, WXdt
                    # ── Standard mode: store full WCT arrays ─────────────────────
                    try:
                        wct_ds = xr.Dataset({
                            "WXamp": xr.DataArray(
                                np.array(WXamp_list).real,
                                dims=["times", "freqs", "taxis"],
                                coords={"times": dates_list, "freqs": freqs, "taxis": taxis},
                            ),
                            "Wcoh": xr.DataArray(
                                np.array(WXcoh_list).real,
                                dims=["times", "freqs", "taxis"],
                                coords={"times": dates_list, "freqs": freqs, "taxis": taxis},
                            ),
                            "WXdt": xr.DataArray(
                                np.array(WXdt_list).real,
                                dims=["times", "freqs", "taxis"],
                                coords={"times": dates_list, "freqs": freqs, "taxis": taxis},
                            ),
                        })
                        # delay calibration of the reference: one map for a
                        # fixed reference, one per stack for a rolling one
                        if rolling_mode:
                            wct_ds["KAPPA"] = xr.DataArray(
                                np.array(kappa_list, dtype=np.float32),
                                dims=["times", "freqs", "taxis"],
                                coords={"times": dates_list, "freqs": freqs, "taxis": taxis})
                            wct_ds["TEFF"] = xr.DataArray(
                                np.array(teff_list, dtype=np.float32),
                                dims=["times", "freqs", "taxis"],
                                coords={"times": dates_list, "freqs": freqs, "taxis": taxis})
                        else:
                            wct_ds["KAPPA"] = xr.DataArray(
                                np.asarray(kappa_list[0], dtype=np.float32),
                                dims=["freqs", "taxis"],
                                coords={"freqs": freqs, "taxis": taxis})
                            wct_ds["TEFF"] = xr.DataArray(
                                np.asarray(teff_list[0], dtype=np.float32),
                                dims=["freqs", "taxis"],
                                coords={"freqs": freqs, "taxis": taxis})
                        xr_save_wct(root, lineage_names, step.step_name,
                                    station1, station2, component, mov_stack,
                                    wct_ds)
                    except Exception as e:
                        logger.error(f"Error saving WCT: {str(e)}")
                        failed = True

        if missing_ref or failed:
            if failed:
                logger.error("Errors in this batch (above): its jobs are marked Failed.")
            massive_update_job(db, jobs, "F")
            continue
        # flow: Mark Done, create the next jobs
        massive_update_job(db, jobs, "D")
        if not batch["params"].global_.hpc:
            # In fused mode, wavelet_dtt output files are already written above.
            # propagate_downstream still creates wavelet_dtt jobs — s09 will run
            # and find its output already present (harmless, idempotent via
            # _xr_insert_or_update), then propagate to wavelet_dtt_dvv.
            propagate_downstream(db, batch)

    db.close()
    _log.end(logger, 'wavelet')
