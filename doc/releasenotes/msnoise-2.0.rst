.. include:: ../configs.hrst

MSNoise 2.0

Release type: **major**

MSNoise 2.0 is a complete architectural overhaul.  The processing pipeline
is now driven by a **workflow DAG** of config sets, steps, and lineages,
replacing the 1.x single-branch flat-file approach.

1.x projects are not upgraded in place: create a 2.x project and follow
:doc:`../migration_1x` (command map, pitfalls) and :doc:`../getting_started`.

.. contents::
    :local:


Highlights
----------

- **Config sets and a workflow graph**: several bands, moving stacks,
  references and dv/v methods in one project, each lineage stored
  separately; ``msnoise config add-band``; link scopes.
- **New steps**: preprocessing (cached per day), reference stack (fixed or
  rolling), rotation to R/T (``cc rotate``), stretching, wavelet coherence
  dt/t, network dv/v aggregation (mean, weighted, trimmed, percentiles, per
  pair type and component), PSD and PSD-RMS.
- **NetCDF/xarray results**, sub-daily CCFs and moving stacks
  (``mov_stack`` as ``(window, step)`` pairs), read with
  :class:`~msnoise.results.MSNoiseResult`.
- **Location codes** everywhere; **data sources** (local archives,
  FDSN/EIDA) per station; SQLite, MySQL/MariaDB, PostgreSQL and MSNoiseDB.
- **One command for the whole workflow**: ``msnoise utils run_workflow``
  (dry run, partial runs, HPC mode, shell-script export). Failed batches
  are marked Failed and the run goes on; new or modified data re-queue
  exactly the results that depend on them (cron).
- **Checks and a web interface**: ``msnoise config check`` / ``explain``,
  and ``msnoise admin`` with live checks and previews.
- **Parameters documented in one place** (the config CSVs): description,
  unit, level and when each parameter is used; parameters without effect
  for the current values are greyed out in the web forms and flagged by
  the CLI (see :ref:`config_reference`).
- **Stations from the command line**: ``msnoise station list|add|set|remove``
  (scan only a few stations of a large archive) and filters for
  ``msnoise utils import-stationxml``.
- **Revised defaults and methods** (IMPACT on results): MWCS dt/t limits
  back to their 1.6 values, WCT time smoothing (``wct_nt`` 0.25) and a
  RAMN window, sub-sample
  alignment without taper. Details in the changelog.
- **MWCS at low SNR** (IMPACT on results): dv/v was underestimated on
  noisy stacks (about 2/3 recovered at SNR 1 on a long lag window). The
  coherence is now smoothed over 7 independent frequencies
  (``mwcs.mwcs_coh_smoothing``: pure noise ≈ 0.4 instead of 0.8, so
  ``dtt_mincoh`` 0.65 rejects noise windows), the delay is the one that best
  aligns the phases (``mwcs.mwcs_delay = coherent``, no unwrapping) and
  dt/t is a robust Huber fit (``mwcs_dtt.dtt_fit = huber``): 94 % at SNR 1.
  The 1.x behaviour: ``mwcs_coh_smoothing 0``, ``mwcs_delay unwrap``,
  ``dtt_fit ls``.
- **dv/v errors are standard deviations** (IMPACT on errors and on
  ``dvv_weighted_mean``): stretching ``Error`` is the standard error of
  Weaver et al. (2011) (was the half-width of the correlation peak, 10–300×
  the scatter); WCT errors account for the correlation of the samples along
  lag (were 5–12× too small) and the band error for the independent
  frequencies. Checked by Monte Carlo and on real stacks (reported /
  actual scatter 0.8–1.5). Re-run the stretching and wavelet steps to update
  stored errors. MWCS: window errors ``EM`` account for the correlated
  frequency bins (were 3–4× too small), dt/t errors for overlapping
  windows and few windows (were 1.3–2.5× too small).
- **Band and sampling rate** (IMPACT with whitening_type PSD or
  cc_sampling_rate ≠ 20 Hz): the CC whitening taper is 10 % of the filter
  band (was sampling_rate/200 Hz); PSD whitening now smooths the spectrum
  (±10 % of the band; it was unsmoothed, i.e. brutal). New config checks
  for ramn_window, pws_timegate, wiener_nlen and response_prefilt against
  the filter band.
- **MWCS window error: bin correlation** (IMPACT on ``EM``): the
  zero-padding term is the bandwidth of the squared taper, 1.74 *p* bins
  (was 1.5 *p*); the smoothing term is that of the Hann kernel, 4 *h* / 3
  (was 2.8 *h*, fitted to the median error; *h* = 1 does not smooth); the
  residual variance of *n* correlated bins is corrected by
  (n − 1)/(n − B), at most 2 (was B' = min(B, n)). Calibrated on the mean
  squared error (reported / actual variance 1.04, 0.55–1.28). ``EM``
  changes by −15 to +15 % at the defaults, and is up to 2× larger for
  short windows or strong smoothing (*n* < 2 *B*), where it was too small.
  dt/t errors: within 8 % of before on synthetics (0.70–1.15 of the scatter).
- **dtt_maxerr_cycles** (MWCS dt/t): the limit on the window delay error
  is a phase error, in cycles at the centre of the MWCS band (default 0.2 =
  0.36 s at 0.55 Hz), so it suits any band (replaces ``dtt_maxerr``, s).
- **WCT in periods and octaves** (IMPACT on WCT results): log frequency grid
  only (``wct_vpo`` per octave; ``wct_freq_grid`` and ``wct_nptsfreq``
  removed), scale smoothing in octaves (``wct_ns_octaves``, 0.6; replaces
  ``wct_ns``, in grid rows) with reflected edges: results no longer depend on
  the band, the sampling rate or the grid density; 3–7× faster and smaller
  than the 100-point linear grid at the same accuracy. New check: the largest
  dv/v measurable before the WCT phase wraps (``wavelet_dtt.wrap``).
- **WCT dt/t weights and fit** (IMPACT on WCT results): coherence weights
  sqrt(R²/(1−R²)) on top of the log-amplitude ones and a robust Huber fit
  (``wavelet_dtt.wct_fit``): a dv/v added to real 1-day stacks is
  recovered at 0.84 instead of 0.72 (5-day: 0.98 instead of 0.93); with the
  band median (``wavelet_dtt_dvv.dvv_freq_agg``, now the default) at 0.95.
- **Stretching edges**: a correlation maximum on the first or last stretch
  (dv/v beyond ``stretching_max``, or a peak wider than the range) gives
  NaN instead of ±``stretching_max``. New checks: ``stretching.resolution``
  (peak half width ≈ 0.187 / (f_c t_rms) larger than the range) and
  ``stretching.nsteps`` (step coarser than a tenth of it).
- **Rolling reference as a time span**: ``refstack.ref_begin``/``ref_end``
  also take negative time spans (``-5D`` … ``-1D``, ``-12h`` … ``-1h``):
  the reference is the mean of the stacks in that interval before each one,
  whatever the moving-stack step; a data gap leaves fewer stacks in it, never
  older ones (a gap longer than the span leaves none: the levels on either
  side are then not compared). Negative integers still count windows. The
  dv/v reconstruction uses the same time windows.
- **Rotation: same windows on all nine components** (IMPACT on rotated
  components): with ``cc.rotation_components`` set, the stack and
  reference steps average only the CCF windows present on all nine Z/E/N
  pairs, so a gap on one component no longer mixes time spans in the
  rotated tensor.
- **MWCS delay search** (IMPACT at high frequency): the coherent search
  covers ±half a window (was ±1/(2 freqmin), 0.25 s at 2 Hz, which clipped
  larger delays without a flag); a maximum on the edge of the search gives
  NaN, and a NaN window no longer turns the whole dt/t row into NaN. New
  check ``mwcs.bandwidth`` on *K* = (freqmax − freqmin) × mwcs_wlen, the
  independent frequencies per window: error below 2.5 (synthetics: dv/v
  0.15–0.8 of the truth, dt/t errors 1.5–20× too small: the windows skip
  cycles), warning below 5 (dv/v 0.75–0.95 at SNR 1–3); was a warning
  below 3.
- **MWCS dt/t error with intercept** (``em``): calibrated as ``em0`` on
  the mean squared error (reported / actual variance 0.8–1.5 for both,
  0.1–8 Hz, SNR 0.5–10). Its median is 0.35–0.65 of the scatter at
  0.1–1 Hz, SNR ≤ 1: rows with 5–8 windows (or all on one lag side) have
  a large scatter and report it; no change.
- **WCT fit on the phase circle** (IMPACT on WCT results;
  ``wct_fit = phasor``, the default): dt/t maximises the von Mises
  likelihood of the phases (from the Huber fit; a distant maximum only when
  clearly higher; NaN on the bound or for an alias), so delays wrapped by a
  large dv/v or by noise no longer pull dv/v to zero. Synthetics 2–8 Hz,
  60-period window, dv/v 1 %: 0.98–1.00 (Huber ~0); 0.1–1 Hz at SNR 1:
  0.87–0.88 (Huber 0.75–0.84). ``auto`` keeps Huber where a delay within
  ``wct_maxdtt`` cannot wrap.
  The ``wavelet_dtt.wrap`` check applies to ``huber``/``ls`` only. The WCT
  time smoothing no longer wraps +maxlag onto −maxlag (zero padding).
- **WCT dv/v band and coherence mask** (IMPACT on WCT dv/v):
  ``wavelet_dtt_dvv.dvv_freqmin``/``dvv_freqmax`` are empty by default and
  then use the band of the WCT dt/t step (the 0.1–1 Hz defaults kept half
  the band, or none, when the filter was changed).
  ``wavelet_dtt_dvv.dvv_quality_min`` is 0 by default (was 0.5).
  Ridgecrest, 1-day stacks, agreement with stretching: correlation 0.65
  and rms 0.027 % over 0.5–2 Hz, against 0.1 over 0.5–1 Hz; the 0.5 mask
  did not change it but raised the scatter on noisy days.
- **Workflow from a YAML** : a ``refstack`` declared ``after`` its filter
  only is also linked after the stacks of that filter, as ``msnoise db
  init`` builds it. ``msnoise config check`` warns about a step that no
  lineage reaches (its parameters were skipped without a word).
- **MWCS effective lags** stay increasing: a window whose effective lag
  would cross a neighbour's keeps its centre.
- **WCT lag window in seconds** (IMPACT on WCT results): new
  ``wavelet_dtt.wct_width`` (30 s, as ``mwcs_dtt.dtt_width``); the window
  is at least ``wct_codacycles`` periods. The 5-period window was 2.5 s of
  coda at 2 Hz: the dv/v scatter was 2–8× that of MWCS and the errors
  0.5–0.8 of the scatter. Now the scatter is 1–1.5× that of MWCS and the
  errors 0.8–1.1 of the scatter (synthetics, 0.1–8 Hz, SNR 0.5–10).
  ``wct_vpo`` default 8 (was 12): same results, faster.
- **MWCS and WCT delays calibrated** (IMPACT on dv/v, about +1–2 %): MWCS
  window lags are effective lags (where the energy is, from the reference
  stretched by 0.01 %); WCT fits use the effective lags t/κ of the same
  calibration (new variable ``KAPPA`` in the WCT files), so ``WXdt`` stays
  phase / 2πf and wraps every 1/f (2–8 Hz, 0.5 %: 0.83 → 0.98–1.01 at
  8 Hz). Noise-free synthetics: MWCS 0.98–0.99
  → 0.99–1.00 of the dv/v, WCT per frequency 0.84–1.17 → 0.96–1.02.
- **WCT band error** (IMPACT on WCT errors, +10–30 %): the number of
  independent frequencies accounts for the scale smoothing
  (``wct_ns_octaves``); the band errors were 0.8–0.9 of the scatter at
  0.6 octave, now 1.0–1.1 (0.1–2 Hz).
- **dt/t needs three degrees of freedom** (IMPACT on MWCS results): ``m0``
  needs 4 valid windows, ``m`` and ``a`` 5, otherwise NaN (with fewer, on
  1-day stacks, ``m`` was far off and its error 5× too small). The Huber
  error with intercept falls back to least squares when the inliers are
  too few or bunched in lag.
- **MWCS: decorrelated time steps are NaN** (IMPACT on MWCS results; new
  MWCS file variables): a phase test (new ``mwcs_dtt.dtt_pmax``, 0.05; 0:
  off) sets ``m``, ``em``, ``a``, ``ea``, ``m0``, ``em0`` to NaN when the
  phases of all windows and frequencies of the lag window agree with one
  dt/t no better than those of a current trace independent of the
  reference. The ``mwcs`` step stores the coherency of each window per
  independent frequency and the reference spectrum (``GRE``, ``GIM``,
  ``RRE``, ``RIM``, ``PREF``, …; about 18 kB per row at 0.5–2 Hz, 12-s
  windows). The null distribution is derived (exact for white noise given
  the reference, window overlap included; Rice formula), no fitted
  constant. Pure noise kept 2.5–6.2 % over 0.1–8 Hz, ``mwcs_wlen`` 6–30 s,
  ``mwcs_step`` 1–6 s, smoothing 1–10, ``mwcs_coh_smoothing`` 0–15 (before:
  up to 59 % with 6-s windows, 75–91 % with ``mwcs_coh_smoothing`` 0);
  SNR 0.5 kept 96–100 %, SNR ≥ 1 and noise-free 100 %, values unchanged.
  Real data (2019, California, 0.5–2 Hz): all pre-event days with a dv/v
  kept; 97–98 % of the decorrelated post-event days fail. About 7 % of the
  MWCS time.
- **Faster MWCS and WCT**: the robust fits use a faster median, the WCT
  smooths all frequencies at once, MWCS smooths only the bins of the band:
  WCT about 2×, MWCS 1.2–2.4× faster at the same settings, same results.
- **Network dv/v** (IMPACT on rolling-reference results and errors): new
  ``mean_err`` and ``weighted_mean_err`` (errors of the mean, with the
  Birge ratio for the weighted one; lower bounds, since pairs sharing a
  station are not independent); without an anchor period, the
  reconstructions use the period common to all pairs (a pair starting
  later added its own constant: 0.06 % on a 0.3 % step); the anchor end
  day is included in full; MWCS dt/t files keep every row (NaN), so the
  reconstruction does not shift after a failed fit.
- **Time labels** (IMPACT when comparing with 1.x): a moving stack is
  labelled at the end of its window; the daily stack of 2024-01-01 is
  labelled 2024-01-02 00:00 (1.x: 2024-01-01), so 2.0 series are one day
  later than 1.x ones. See :ref:`concepts_time_labels`.
- **Autocorrelations on one lag side** (IMPACT on AC errors): with ``*_sides = both``,
  MWCS, stretching and WCT use the positive lags only; both sides are the
  same samples, so the errors were √2 too small.
- **CC step** (IMPACT on CCFs with these options): ``clip_after_whiten``
  band-limits the clipped spectrum again (one-bit
  left a quarter of the power out of band); one channel per component
  (HHZ and BHZ at one location overwrote each other: the highest sampling
  rate is kept, with a warning); ``Decimate`` accepts a header rate off by
  up to 1e-4 (100.0001 Hz); ``refstack.ref_begin = -5.0`` means 5 windows
  (it was 5 ns).
- **Stack step**: ``wiener_mode`` default ``adaptive`` (the 1.x ``scipy``
  mode shifts the output by half a cell: +0.025 s and 15 min with the
  defaults); rolling PWS / tf-PWS computed at the sampled labels only (48×
  faster with 30-min windows and a daily step); the linear REF of
  per-window CCFs is a running sum, 30 days at a time (10 years of 30-min
  windows took ~7 GB per pair).
- **clip_after_whiten with PCC**: CC and SC pairs with ``cc_type`` PCC were
  not normalised at all with ``clip_after_whiten = Y``; they are now
  normalised per filter, after the band-pass, as CC and AC pairs.
- **One-bit / RAMN before the band-pass**: as in Bensen et al. (2007),
  NoisePy and MSNoise 1.x, but one normalisation serves all filters. New
  check ``cc.normalisation_band`` and documented numbers.
- **Fixes from a code review**: the network weighted mean no longer counts
  a pair without dv/v as 0; Lanczos resampling uses 20 lobes (was 1: ~13 %
  error and aliases at 50 → 20 Hz); MULTIPLEX archives are read again (the
  station filter compared ``NET.STA`` with ``NET.STA.LOC``).
- **Autocorrelations** (IMPACT on AC results): PCC by default
  (``cc_type_single_station_AC``). The cross-correlation
  band-pass is order 4 (was 8, whose ringing made a deterministic AC coda).
- **WCT users (earlier 2.0 versions):** the per-point delay limit is now
  ``wavelet_dtt.wct_maxdtt`` (``|dt/t|``, as MWCS); ``wct_maxdt`` (``|dt|``
  in s) is removed (``msnoise db upgrade`` removes it and prints its old
  value). See :mod:`msnoise.s08_compute_wct`.
- **Projects as files**: project YAML (``db init --from-yaml``,
  ``db export-yaml``), project archives, reproducible-paper bundles.
- Python >= 3.10.


Config Sets and Workflow Lineages
----------------------------------

The central innovation in 2.0 is the **config set** system.  Every processing
category (``cc``, ``filter``, ``mwcs``, ``stack``, …) can have multiple
parameterised instances running in parallel.  Each unique path through the DAG
is a *lineage* — encoded as a ``/``-separated string of step names — and
becomes the folder hierarchy under ``OUTPUT/``.

See :ref:`workflow_concepts` for a full explanation.

A new **web interface** (``msnoise admin``, see :ref:`web_interface`) shows
the parameters as the workflow tree, checks them while you type and previews
their effect with interactive plots. ``msnoise config check`` runs the same
checks from the command line (and before ``run_workflow``);
``msnoise config explain NAME`` documents one parameter.

Key consequences:

- **Multiple filter bands** in one project: ``msnoise config add-band FMIN
  FMAX`` adds a filter and the steps after it.  Both branches are processed
  and stored independently.
- **Link scopes**: a link can be limited to some lineages
  (``msnoise config link mwcs_1 mwcs_dtt_2 --via stack_2``, YAML ``via:``),
  so reusing a set does not multiply every combination.
- **Multiple MWCS parameters**: create a second ``mwcs`` config set.
- **Output paths**: ``OUTPUT/preprocess_1/cc_1/filter_1/stack_1/mwcs_1/_output/…``
  — the lineage IS the path.


New CLI commands
-----------------

Config management:

.. code-block:: sh

    msnoise config list-sets
    msnoise config create-set stack
    msnoise config copy-set mwcs 1 mwcs 2
    msnoise config delete-set mwcs 2 --cascade
    msnoise config show-set mwcs 1
    msnoise config get cc.cc_sampling_rate
    msnoise config set mwcs.2.freqmin 1.0
    msnoise config reset mwcs.2.freqmin
    msnoise config add-band 1.0 5.0
    msnoise config check
    msnoise config explain mwcs_wlen
    msnoise config link mwcs_1 mwcs_dtt_2 --via stack_2

Station management:

.. code-block:: sh

    msnoise utils import-stationxml inventory.xml
    msnoise utils import-stationxml https://fdsn.org/.../query
    msnoise utils import-stationxml big.xml -s "BE.UCC,BE.M*" -c "HH?"
    msnoise station add BE.UCC BE.MEM --chan HHZ,HHE,HHN
    msnoise station set "BE.*" used=N
    msnoise station list

Job utilities:

.. code-block:: sh

    msnoise utils create_preprocess_jobs --date 2024-01-01
    msnoise utils create_psd_jobs --date_range 2024-01-01 2024-01-31


PSD pipeline (new)
-------------------

MSNoise 2.0 adds a dedicated PSD quality-control pipeline, independent
of the CC pipeline:

- :mod:`msnoise.s20_psd_compute` — per-day PSD using ObsPy PPSD
- ``msnoise.s21_psd_compute_rms`` — per-frequency-band RMS


WCT fused mode
---------------

The Wavelet Coherence Transform step (:mod:`msnoise.s08_compute_wct`) now
supports a **fused mode** (``wavelet.wct_compute_dtt`` = ``True``, default):
dt/t results are computed and written directly inline, skipping intermediate
WCT file storage (about 175 kB instead of 2.5 GB per pair, component and year).  The standalone
``msnoise.s09_compute_wct_dtt`` step remains available for reprocessing
existing WCT files.


DataSource abstraction
-----------------------

Stations can now be associated with individual data sources (local SDS archive
or FDSN/EIDA remote service) via the ``DataSource`` table.  This enables
mixed local+remote network processing in a single project.


Plugin API
-----------

The plugin system is now fully topology-aware.  Plugins can:

- Register new workflow categories via ``msnoise.plugins.workflow_chains``
  and ``msnoise.plugins.workflow_order`` entry points.  New categories are
  automatically valid in ``msnoise new_jobs --after``, in job propagation,
  and in ``MSNoiseResult``.
- Import from the stable :mod:`msnoise.plugins` surface instead of
  ``msnoise.core.*``.

See :doc:`../plugins` for the full guide.


Removed / renamed
------------------

- ``msnoise/move2obspy.py`` → ``msnoise/core/compute.py``
- ``msnoise/preprocessing.py`` → ``msnoise/core/preprocessing.py``
- ``msnoise/default.py`` → per-category CSV files in ``msnoise/config/``
- ``msnoise/psd_compute.py`` → ``msnoise/s20_psd_compute.py``
- ``msnoise/psd_compute_rms.py`` → ``msnoise/s21_psd_compute_rms.py``
- ``LayeredParams`` class renamed to ``MSNoiseParams``
