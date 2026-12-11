.. include:: ../configs.hrst

MSNoise 2.0
===========

Release type: **major**

.. TODO Thomas: intro and signature

MSNoise 2.0 is a rewrite of the processing model. The pipeline is a
**workflow graph** of config sets, steps and lineages; it replaces the 1.x
single branch of flat files.

1.x projects are not upgraded in place: create a 2.x project and follow
:doc:`../migration_1x` (command map, pitfalls) and :doc:`../getting_started`.

Entries marked **IMPACT** change computed values, compared with 1.x or with
earlier 2.0 development versions. Numbers quoted below come from synthetics
with a known dv/v, or from real data (5 stations, 2019, California); see
:doc:`../benchmarks`. :doc:`../comparison` runs 1.6.5, pre-2.0 and 2.0 on
the same data.

.. contents::
    :local:
    :depth: 1


Highlights
----------

- **Config sets and a workflow graph.** Several bands, moving stacks,
  references and dv/v methods live in one project. Each path through the
  graph (a lineage) is processed and stored separately. See
  :ref:`workflow_concepts`.
- **New steps.** Preprocessing (cached per day), reference stack (fixed or
  rolling), rotation to R/T, stretching, wavelet coherence (WCT) dt/t,
  network dv/v aggregation, PSD and PSD-RMS quality control.
- **NetCDF/xarray results.** Sub-daily CCFs and moving stacks
  (``mov_stack`` as ``(window, step)`` pairs) from CC to dv/v. Read any
  lineage with :class:`~msnoise.results.MSNoiseResult`.
- **Stations and data.** Location codes everywhere. Data sources per
  station: local archives or FDSN/EIDA. Databases: SQLite, MySQL/MariaDB,
  PostgreSQL, MSNoiseDB.
- **One command for the whole workflow.** ``msnoise utils run-workflow``:
  dry run, partial runs, HPC mode, shell-script export. Failed batches are
  marked Failed and the run goes on. New or modified data re-queue exactly
  the results that depend on them (cron).
- **Web interface and checks.** ``msnoise admin`` shows the parameters as
  the workflow tree, checks them while you type and previews their effect.
  ``msnoise config check`` and ``msnoise config explain`` do the same from
  the command line. Every parameter is documented in one place
  (:ref:`config_reference`).
- **dv/v methods revised and tested on known dv/v** (IMPACT). MWCS is no
  longer biased at low SNR. WCT works in octaves with a fit on the phase
  circle. Errors of all methods are calibrated standard deviations.
- **Projects as files.** Project YAML (``msnoise db init --from-yaml``,
  ``msnoise db export-yaml``), project archives, reproducible-paper
  bundles.


Upgrading from 1.x
------------------

Database
~~~~~~~~

- A 1.x database cannot be upgraded. Create a **new project in a new
  folder**, set your parameters again and import the stations again. Keep
  the 1.x folder to compare results. ``msnoise db upgrade`` only upgrades
  2.x projects.
- Python >= 3.10.
- Parallel workers need PostgreSQL, MySQL/MariaDB or MSNoiseDB (a
  PostgreSQL run by the user).

Config names
~~~~~~~~~~~~

- One config table and a ``filters`` table become numbered **config sets**
  per step: ``cc_1``, ``filter_1``, ``filter_2``, ``stack_1``, ``mwcs_1``…
  Parameters are addressed as ``category[.N].name``, e.g.
  ``msnoise config set filter.2.freqmin 1.0``.
- A second frequency band is ``msnoise config add-band FMIN FMAX``, not a
  row in a ``filters`` table.
- A **negative** :confval:`refstack.ref_begin` / :confval:`refstack.ref_end`
  now means a *rolling* reference (in 1.x, ``ref_begin = -100`` meant a
  fixed REF over the last 100 days). For a fixed REF, use dates.
- Parameters renamed or removed during 2.0 development: see
  `Removed / renamed`_.

Outputs
~~~~~~~

- Results are NetCDF files under ``OUTPUT/<lineage>/_output/``. Read them
  with :class:`~msnoise.results.MSNoiseResult`, not by path (see
  :doc:`../results`).
- Station pair names include the location code:
  ``NET.STA.LOC:NET.STA.LOC``.
- The aggregated dv/v is in percent by default (``dvv_output_percent``).
  Per-pair dt/t and stretching files stay fractions.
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
- **One command for the whole workflow**: ``msnoise utils run-workflow``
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
- **Lag window start** (IMPACT on results): station pairs start at
  distance / ``*_v`` (``dtt_minlag``, ``stretching_minlag``, ``wct_minlag``
  now 0, as in 1.x; was +5 s). Single-station pairs start at the new
  ``dtt_ac_minlag``, ``stretching_ac_minlag``, ``wct_ac_minlag`` (5 s).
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
- **WCT errors at high frequency** (IMPACT on WCT errors, −10–60 % at
  2–8 Hz): the residuals of the dt/t fit are taken against the effective
  lag of each sample (new variable ``TEFF`` in the WCT files, from the
  reference stretched by 0.01 %), not t/κ: their difference is a misfit
  proportional to dv/v, the same for every day, and counted as scatter.
  The decorrelation time is 2.7 periods (was 3.3), with a
  degrees-of-freedom correction N/(N−1) for windows of few periods.
  Reported / actual scatter, band median / mean (synthetics, 6
  references, SNR 1–10, dv/v 0.01–0.1 %, phasor and Huber; median of
  cases): 2–8 Hz 1.29 / 1.24 → 1.05 / 1.06, 0.5–2 Hz 1.00 / 0.97 →
  0.98 / 0.98, 0.1–1 Hz 1.05 / 0.87 → 1.06 / 0.97; per frequency 2–8 Hz
  1.17 → 1.03. dv/v of 1 %: 2–8 Hz 2.3 → 1.4, 0.5–2 Hz 1.35 → 1.0. dv/v
  unchanged.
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
  labelled at the **end** of its window. The daily stack of 2024-01-01 is
  labelled 2024-01-02 00:00 (1.x: 2024-01-01), so 2.0 series are one day
  later than 1.x ones. See :ref:`concepts_time_labels`.

Workflow
~~~~~~~~

- Preprocessing is its own step (``msnoise cc preprocess``), before the
  cross-correlation.
- The reference stack is a separate step, run **after** the moving stacks
  (``msnoise cc stack``, then ``msnoise cc stack-refstack``).
- ``msnoise utils run-workflow`` runs every step in order. It is the
  recommended way to process a project (:ref:`run_workflow`).
- Changing which pairs exist (autocorrelations, new components) needs the
  CC jobs recreated from the preprocessing: ``msnoise reset preprocess -a
  -d``.

CLI
~~~

- Commands are grouped by step: ``msnoise cc compute-cc``, ``msnoise cc
  dtt compute-mwcs``, ``msnoise cc dtt dvv plot mwcs-dvv``… The full map is
  in :doc:`../migration_1x`.
- Commands and options are kebab-case only (``scan-archive``,
  ``compute-cc``, ``--pair-type``; Click's default). A snake_case name
  suggests the kebab-case one.

Results that differ from 1.x
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The main changes in computed values (details in the sections below):

- time labels, one day later (above);
- MWCS defaults: coherence smoothing, coherent delay, Huber fit. For the
  1.x behaviour set :confval:`mwcs.mwcs_coh_smoothing` 0,
  :confval:`mwcs.mwcs_delay` ``unwrap`` and :confval:`mwcs_dtt.dtt_fit`
  ``ls``;
- dv/v errors are standard deviations, which also changes
  ``dvv_weighted_mean``;
- autocorrelations: PCC by default, order-4 band-pass;
- Wiener filter of stacks: ``adaptive`` mode by default.

Coming from an earlier 2.0 development version
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- New defaults apply to new projects and new config sets. Existing
  projects keep their stored values (``msnoise config explain NAME`` shows
  both).
- ``msnoise db upgrade`` removes parameters that no longer exist and
  prints their old values.
- Re-run the stretching and wavelet steps to update the stored errors.


Preprocessing
-------------

Step: :mod:`msnoise.s02_preprocessing`.

- Preprocessing is a separate step, cached per day.
- Data sources (``DataSource`` table): each station reads from a local
  archive (SDS or other structures) or from an FDSN/EIDA service (with
  authentication). Local and remote stations can be mixed in one project.
- Sub-sample alignment of misaligned chunks: no more per-chunk demean,
  detrend and taper before the shift. They left offset steps and
  amplitude notches at every join.
- Lanczos resampling uses 20 lobes (was 1: about 13 % error
  and aliases when going from 50 to 20 Hz).
- MULTIPLEX archives are read again (the station filter compared
  ``NET.STA`` with ``NET.STA.LOC``).


Cross-correlation
-----------------

Steps: :mod:`msnoise.s03_compute_no_rotation`, :mod:`msnoise.s04_rotate`.

- Sub-daily CCFs (``corr_duration`` windows, all kept with
  :confval:`cc.keep_all`).
- **IMPACT** (with :confval:`cc.whitening_type` PSD or
  :confval:`cc.cc_sampling_rate` ≠ 20 Hz) — the whitening taper is 10 % of
  the filter band (was sampling_rate/200 Hz). PSD whitening now smooths the
  spectrum over ±10 % of the band (it was not smoothed).
- One-bit and RAMN normalisation are applied before the band-pass, as in
  Bensen et al. (2007), NoisePy and MSNoise 1.x. One normalisation serves
  all filters. New checks ``cc.normalisation_band`` and
  ``cc.normalisation_single`` (one-bit or RAMN on the broadband trace: SNR
  loss, and harmonics of the microseism at its lags, worst for
  autocorrelations), ``cc.time_norm_low`` and ``cc.pcc_band``.
- **IMPACT** — :confval:`cc.ramn_window` default 0: auto, a quarter of the
  longest period of each band (was 10 s).
- Time-domain normalisation at two stages: 1.x ``windsorizing`` is
  :confval:`cc.time_norm_before_whiten` (broadband trace, default clip at
  3σ), and :confval:`cc.time_norm_after_whiten` (per filter, after the
  whitening or the band-pass, default RAMN) normalises again; same values
  (k > 0 clip, -1 one-bit, -2 RAMN, 0 none). **IMPACT**: by default both are
  used, a light clip before keeps transients from setting the whitening,
  RAMN after equalises the band (best of 8 combinations on Ridgecrest, Axial
  Seamount and glitch-injected records). ``cc.time_norm_twice`` warns about one-bit or RAMN at
  both stages. Replaces ``winsorizing`` + ``clip_after_whiten`` of the 2.0
  development versions.
- **IMPACT** — the normalisation after the whitening band-limits the clipped
  spectrum again (one-bit clipping left a quarter of the power out of the
  band).
- **IMPACT** — the normalisation after the whitening with PCC: CC and SC pairs
  with :confval:`cc.cc_type` PCC were not normalised at all. They are now
  normalised per filter, after the band-pass, as CC and AC pairs.
- **IMPACT** — one channel per component: HHZ and BHZ at one location
  overwrote each other. The highest sampling rate is kept, with a warning.
- ``Decimate`` accepts a header sampling rate off by up to 1e-4
  (100.0001 Hz).
- **IMPACT on autocorrelations** — PCC by default
  (:confval:`cc.cc_type_single_station_AC`). The CC band-pass is order 4
  (was 8; its ringing made a deterministic AC coda).
- Rotation to R/T: ``msnoise cc rotate`` rotates the stacked Z/E/N tensor
  (:confval:`cc.rotation_components`). It checks that the processing keeps
  the relative amplitudes of Z, E and N, and refuses otherwise.


Stacking and reference
----------------------

Steps: :mod:`msnoise.s04_stack_mov`, :mod:`msnoise.s04_stack_refstack`.

- Moving stacks are ``(window, step)`` pairs, e.g. ``('5D','1D')`` or
  ``('6h','1h')`` (:confval:`stack.mov_stack`). Labels: see
  `Outputs`_.
- **IMPACT** — :confval:`stack.wiener_mode` default ``adaptive``. The 1.x
  ``scipy`` mode shifts the output by half a cell (+0.025 s and 15 min
  with the defaults).
- **IMPACT with** :confval:`stack.wienerfilt` / :confval:`refstack.wienerfilt`
  — the Wiener filter no longer mixes CCFs across a gap. Each contiguous
  block of windows (or days) is filtered on its own; one missing row
  splits. Before, a gap shorter than :confval:`stack.wiener_mlen` (24 h)
  was bridged: on a synthetic +1 step across a 10-h gap, the last row
  before it read 0.22 and the first after it 0.77 (now 0.00 and 1.00). A
  row with some NaN values is left unfiltered (one NaN turned the whole
  block NaN). Missing rows stay missing.
- Rolling PWS / tf-PWS are computed at the output labels only (48× faster
  with 30-min windows and a daily step).
- The linear REF of per-window CCFs is a running sum, 30 days at a time
  (10 years of 30-min windows took about 7 GB per pair).
- **Rolling reference as a time span**: :confval:`refstack.ref_begin` /
  :confval:`refstack.ref_end` also take negative time spans (``-5D`` …
  ``-1D``, ``-12h`` … ``-1h``). The reference is the mean of the stacks in
  that interval before each one, whatever the moving-stack step. A data
  gap leaves fewer stacks in it, never older ones. A gap longer than the
  span leaves none: the levels on either side are then not compared.
- Negative integers still count windows. **IMPACT**: ``ref_begin = -5.0``
  means 5 windows (it was read as 5 ns).
- **IMPACT on rotated components** — with :confval:`cc.rotation_components`
  set, the stack and reference steps average only the CCF windows present
  on all nine Z/E/N pairs. A gap on one component no longer mixes time
  spans in the rotated tensor.


dv/v methods: common changes
----------------------------

- **IMPACT on errors** — dv/v errors are standard deviations for every
  method, checked by Monte Carlo and on real stacks (reported / actual
  scatter 0.8–1.5). This also changes ``dvv_weighted_mean``. Per-method
  details below.
- **IMPACT on dv/v, about +1–2 %** — MWCS and WCT delays are calibrated on
  the reference: they are measured at *effective* lags (where the energy
  is), from the reference stretched by 0.01 %.
- **IMPACT on autocorrelation errors** — with ``*_sides = both``, MWCS,
  stretching and WCT use the positive lags only. Both sides of an
  autocorrelation are the same samples, so the errors were √2 too small.


MWCS
----

Steps: :mod:`msnoise.s05_compute_mwcs`, :mod:`msnoise.s06_compute_mwcs_dtt`.

- **IMPACT — low SNR.** dv/v was underestimated on noisy stacks (about 2/3
  recovered at SNR 1 on a long lag window). Now 94 % at SNR 1:

  - the coherence is smoothed over 7 independent frequencies
    (:confval:`mwcs.mwcs_coh_smoothing`). Pure noise gives about 0.4
    instead of 0.8, so :confval:`mwcs_dtt.dtt_mincoh` 0.65 rejects noise
    windows;
  - the delay is the one that best aligns the phases
    (:confval:`mwcs.mwcs_delay` ``coherent``, no unwrapping);
  - dt/t is a robust Huber fit (:confval:`mwcs_dtt.dtt_fit` ``huber``).

  1.x behaviour: ``mwcs_coh_smoothing 0``, ``mwcs_delay unwrap``,
  ``dtt_fit ls``.
- **IMPACT — delay search.** The coherent search covers ± half a window
  (was ±1/(2 freqmin), 0.25 s at 2 Hz, which clipped larger delays without
  a flag). A maximum on the edge of the search gives NaN. A NaN window no
  longer turns the whole dt/t row into NaN. New check ``mwcs.bandwidth``:
  (freqmax − freqmin) × :confval:`mwcs.mwcs_wlen` < 3.
- **IMPACT — calibrated delays.** Window lags are effective lags (see
  `dv/v methods: common changes`_). Noise-free synthetics: 0.94–0.99 →
  0.99–1.00 of the dv/v (the window centres are furthest off for long
  windows in a coda that decays fast: 0.94–0.95 with 12-s windows and a 5-s
  decay). Effective lags stay increasing: a window whose
  effective lag would cross a neighbour's keeps its centre.
- **IMPACT — defaults.** dt/t limits back to their 1.6 values
  (:confval:`mwcs_dtt.dtt_mincoh` 0.65, :confval:`mwcs_dtt.dtt_maxdtt`
  0.02). :confval:`mwcs.mwcs_wlen` default 12 s (was 10 s).
- **Delay error limit in cycles**: :confval:`mwcs_dtt.dtt_maxerr_cycles`
  limits the window delay error as a phase error, in cycles at the centre
  of the MWCS band (default 0.2 = 0.36 s at 0.55 Hz). It suits any band and
  replaces ``dtt_maxerr`` (s).
- **IMPACT — three degrees of freedom.** ``m0`` needs 4 valid windows,
  ``m`` and ``a`` need 5, otherwise NaN. With fewer, on 1-day stacks,
  ``m`` was far off and its error 5× too small. The Huber error with an
  intercept falls back to least squares when the inliers are too few or
  bunched in lag.
- **IMPACT — errors.** Window errors ``EM`` account for the correlated
  frequency bins (were 3–4× too small). dt/t errors account for
  overlapping windows and for few windows (were 1.3–2.5× too small).
- dt/t files keep every row (NaN when the fit fails), so the dv/v
  reconstruction does not shift after a failed fit.
- Faster: MWCS smooths only the bins of the band, and the robust fits use
  a faster median (1.2–2.4×, same results).


Stretching
----------

Step: :mod:`msnoise.s10_stretching`.

- New stretching step, with its own dv/v aggregation
  (``stretching_dvv``).
- **IMPACT on errors** — ``Error`` is the standard error of Weaver et al.
  (2011). It was the half-width of the correlation peak, 10–300× the
  scatter.
- **Edges**: a correlation maximum on the first or last stretch (dv/v
  beyond :confval:`stretching.stretching_max`, or a peak wider than the
  range) gives NaN instead of ± ``stretching_max``.
- New checks: ``stretching.resolution`` (peak half width ≈ 0.187 /
  (f_c t_rms) larger than the range) and ``stretching.nsteps`` (step
  coarser than a tenth of it).


Wavelet coherence (WCT)
-----------------------

Steps: :mod:`msnoise.s08_compute_wct`, :mod:`msnoise.s09_compute_wct_dtt`.

- **Fused mode** (:confval:`wavelet.wct_compute_dtt`, default ``Y``): dt/t
  is computed inline and the WCT files are not stored (about 175 kB
  instead of 2.5 GB per pair, component and year). The standalone
  :mod:`msnoise.s09_compute_wct_dtt` step reprocesses existing WCT files.
- **IMPACT — periods and octaves.** Log frequency grid only
  (:confval:`wavelet.wct_vpo` per octave, default 8). Scale smoothing in
  octaves (:confval:`wavelet.wct_ns_octaves`, 0.6) with reflected edges.
  Results no longer depend on the band, the sampling rate or the grid
  density. 3–7× faster and smaller than the 100-point linear grid at the
  same accuracy.
- **IMPACT — time smoothing.** :confval:`wavelet.wct_nt` default 0.25, the
  MATLAB ``wcoherence`` value (was 5, which underestimated dv/v by about
  20 %). The smoothing no longer wraps +maxlag onto −maxlag (zero
  padding).
- **IMPACT — lag window in seconds.** New
  :confval:`wavelet_dtt.wct_width` (30 s, as
  :confval:`mwcs_dtt.dtt_width`); the window is at least
  :confval:`wavelet_dtt.wct_codacycles` periods. The old 5-period window
  was 2.5 s of coda at 2 Hz. dv/v scatter relative to MWCS: 2–8× before,
  1–1.5× now. Errors relative to the scatter: 0.5–0.8 before, 0.8–1.1 now
  (synthetics, 0.1–8 Hz, SNR 0.5–10).
- **Delay limit**: each point is limited by
  :confval:`wavelet_dtt.wct_maxdtt` (``|dt/t|``, as MWCS). It replaces
  ``wct_maxdt`` (``|dt|`` in s).
- **IMPACT — fit on the phase circle.** :confval:`wavelet_dtt.wct_fit`
  ``phasor`` (default) maximises the von Mises likelihood of the phases,
  starting from the Huber fit. A distant maximum is kept only when clearly
  higher. NaN on the search bound or for an alias. Delays wrapped by a
  large dv/v or by noise no longer pull dv/v to zero. Synthetics, 2–8 Hz,
  60-period window, dv/v 1 %: 0.98–1.00 (Huber about 0). 0.1–1 Hz at SNR
  1: 0.87–0.88 (Huber 0.75–0.84). Other values: ``auto`` (Huber where a
  delay within ``wct_maxdtt`` cannot wrap), ``huber``, ``ls``.
- **IMPACT — weights.** dt/t uses coherence weights √(R²/(1−R²)) on top of
  the log-amplitude ones.
- **IMPACT — calibrated delays.** Fits use the effective lags t/κ (new
  variable ``KAPPA`` in the WCT files); ``WXdt`` stays phase / 2πf and
  wraps every 1/f. 2–8 Hz, dv/v 0.5 %: 0.83 → 0.98–1.01 at 8 Hz.
  Noise-free synthetics, per frequency: 0.84–1.17 → 0.96–1.02.
- **IMPACT on errors** — errors account for the correlation of the samples
  along lag (were 5–12× too small). The band error accounts for the
  independent frequencies, including the scale smoothing: 0.8–0.9 of the
  scatter before, 1.0–1.1 now (0.1–2 Hz).
- **IMPACT — decorrelated time steps are NaN.** A phase-consistency test
  (new :confval:`wavelet_dtt.wct_pmax`, 0.05; 0: off) sets dt/t to NaN
  when the phases of all frequencies agree with one dt/t no better than
  those of a trace independent of the reference. Before, such days gave
  dv/v of ±1 % with errors only 2× the usual ones. The null distribution
  is derived from the Morlet wavelet and the smoothing (no fitted
  constant): pure noise kept 3.5–7.0 % (0.1–8 Hz, ns 0.3–1, nt 0.1–1,
  vpo 4–12, 10–60 s windows); SNR ≥ 0.5 kept 100 %, kept values
  unchanged. Real data (2019, California, 0.5–2 Hz; daily stacks
  decorrelated after the M7.1, stretching and MWCS NaN): 1-day stacks,
  94.6 % of the pre-event days kept (all where stretching gives a value),
  95 % of the post-event days NaN; 5-day: 99 % and 91 %.
- New check ``wavelet_dtt.wrap``: the largest dv/v measurable before the
  phase wraps (for ``wct_fit`` ``huber`` and ``ls`` only).
- Faster: all frequencies are smoothed at once (about 2×, same results).


dv/v aggregation
----------------

Steps: :mod:`msnoise.s07_compute_dvv`; rolling references:
:mod:`msnoise.core.dvv_reconstruct`.

- Network dv/v: mean, weighted mean, trimmed mean, percentiles, per pair
  type and per component (``mwcs_dtt_dvv``, ``stretching_dvv``,
  ``wavelet_dtt_dvv``).
- **IMPACT — errors of the mean.** New ``mean_err`` and
  ``weighted_mean_err`` (the weighted one with the Birge ratio). They are
  lower bounds: pairs sharing a station are not independent.
- The weighted mean no longer counts a pair without dv/v as 0.
- **Rolling references**: the dv/v steps turn each pair's measurements
  (changes relative to the previous windows) into a dv/v series, as a
  fixed reference would give, then aggregate
  (:confval:`mwcs_dtt_dvv.dvv_reconstruct`, ``dvv_reconstruct_smooth``,
  ``dvv_reconstruct_anchor``). The reconstruction uses the same time
  windows as the reference.
- **IMPACT on rolling-reference results** — without an anchor period, the
  reconstructions use the period common to all pairs (a pair starting
  later added its own constant: 0.06 % on a 0.3 % step). The anchor end
  day is included in full.
- **IMPACT — WCT dv/v band.** :confval:`wavelet_dtt_dvv.dvv_freqmin` /
  :confval:`wavelet_dtt_dvv.dvv_freqmax` are empty by default and then use
  the band of the WCT dt/t step (the 0.1–1 Hz defaults kept half the band,
  or none, when the filter was changed).
- **IMPACT — WCT coherence mask and frequency average.**
  :confval:`wavelet_dtt_dvv.dvv_quality_min` default 0 (was 0.5);
  :confval:`wavelet_dtt_dvv.dvv_freq_agg` default ``wmedian`` (1/ERR²
  weighted median; 1-day stacks, 0.1–1 Hz: scatter 0.126 % against 0.163 %
  with the plain median, which let the noisy frequencies below 0.3 Hz
  dominate). Plain median against the mean, real data
  (5 stations, 2019, California), 1-day stacks, agreement with
  stretching: correlation 0.65 and rms 0.027 % over 0.5–2 Hz, against 0.1
  over 0.5–1 Hz. The 0.5 mask did not improve it but raised the scatter on
  noisy days.


Workflow, CLI and web interface
-------------------------------

Config sets and lineages
~~~~~~~~~~~~~~~~~~~~~~~~

Every step category (``cc``, ``filter``, ``stack``, ``mwcs``…) can have
several numbered config sets. Each path through the graph is a *lineage*,
written as ``/``-separated step names, and is also the output folder:
``OUTPUT/preprocess_1/cc_1/filter_1/stack_1/mwcs_1/_output/…``. See
:ref:`workflow_concepts`.

- Several filter bands: ``msnoise config add-band FMIN FMAX`` adds a
  filter and every step after it. Branches are processed and stored
  separately.
- Several MWCS (or other) parameter sets: create a second config set.
- **Link scopes**: a link can be limited to some lineages (``msnoise config
  link mwcs_1 mwcs_dtt_2 --via stack_2``, YAML ``via:``), so reusing a set
  does not multiply every combination.
- **Project YAML**: a ``refstack`` declared ``after`` its filter only is
  also linked after the stacks of that filter, as ``msnoise db init``
  builds it (:ref:`workflow_project_yaml`).

Checks and parameter documentation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- ``msnoise config check`` runs before ``run-workflow`` and from the
  command line; ``msnoise config explain NAME`` documents one parameter.
- Each parameter has a description, unit, level and "used when" condition
  in the config CSVs. Parameters without effect for the current values are
  greyed out in the web forms and flagged by the CLI.
- New checks against the filter band: :confval:`cc.ramn_window`,
  ``pws_timegate``, ``wiener_nlen``, :confval:`preprocess.response_prefilt`.
  Other new checks are listed with their step above.
- ``msnoise config check`` warns about a step that no lineage reaches (its
  parameters were skipped silently).

Web interface
~~~~~~~~~~~~~

``msnoise admin`` (:ref:`web_interface`) shows the parameters as the
workflow tree, checks them while you type and previews their effect with
interactive plots. It also shows the workflow, jobs and results.

Running
~~~~~~~

- ``msnoise utils run-workflow`` (:ref:`run_workflow`): ``--dry-run``,
  ``--from`` / ``--until``, HPC mode, export as a shell script. Failed
  jobs are reported and the run carries on with the other pairs; it exits
  1 at the end.
- New or modified data re-queue exactly the results that depend on them
  (cron).
- With a rolling reference, a stack day added or recomputed later
  (backfill) also re-queues the dv/v rows after it whose reference uses it
  (the next ``|ref_begin|`` windows, or days for a time span, +1 day).
  Before, only that day was recomputed and the later rows kept the old
  reference until a manual ``msnoise reset``.
- Logging: one format for every command and worker,
  ``2026-12-08 21:36:29 INFO    [cc 13716] job cc_1: 2019-06-20, 3 jobs``.
  The tag is ``main`` for the command and ``<step> <pid>`` for a worker.
  Every step logs ``start <step>``, one ``job`` line per batch and
  ``end <step>: N jobs in T s, K failed``. ``-q`` and ``-v`` now apply to
  every message (``-q`` printed info lines from the job helpers). The job
  bookkeeping is at DEBUG, per-window lines at TRACE (below DEBUG). Standard
  ``logging`` replaces logbook (10–17 times cheaper per filtered call); the
  messages of the core modules are no longer dropped.
- Progress bars: in a terminal, ``msnoise utils run-workflow`` and every step
  command (``msnoise cc compute-cc``…) draw one bar per step (jobs done,
  rate, ETA, failed) from the job counts of the database. The log lines go
  to ``logs/<step>_<time>.log``, the warnings (5 per step) and errors are
  printed above the bars. ``msnoise utils watch`` shows the same bars from
  another terminal, for any workers. ``--no-progress``, ``-v``,
  ``MSNOISE_PROGRESS=0`` or an output to a file keep the plain log lines.
  New dependency: ``rich``.
- PSD: stations with an empty location code were all marked Failed ("No
  files in DataAvailability"): the worker looked for location ``""`` where
  the archive scan stores ``--``.
- Dependencies: ``tables`` (PyTables), ``click-plugins`` and ``markdown``
  are no longer required (nothing used them). ``msnoise utils bugreport``
  lists MSNoise's actual requirements and extras.
- Autocorrelations with ``cc_type_single_station_AC = CC`` and
  a normalisation after the band-pass are band-limited again after the clip, as the
  cross-correlations already were: the clip harmonics outside the band are
  removed (Ridgecrest demo: in-band shape unchanged, correlation ≥ 0.998;
  out-of-band power 21 → 13 %, one-bit 32 → 18 %; on 130 days of 5 stations
  the dv/v scatter is equal or lower). Other CCFs are bit-identical.
- ``/admin/`` keeps only the raw table editors (stations, data sources,
  availability, workflow steps and links, jobs, config rows). Its custom
  pages (configuration sets, workflow builder, StationXML import,
  dashboard, JSON job routes) are removed: the web interface (``/``) and the
  CLI cover them. ``flask-admin>=2`` is required.
- The hidden 1.x command stubs (``msnoise compute_cc``, ``plot dvv``,
  ``config gui``, ``cc compute_cc_rot``…) and ``cc stack -m/-r/-s`` are
  removed (``cc stack`` computes the moving stacks), as is the deprecated
  ``make_same_length``. :doc:`../migration_1x` maps 1.x to 2.x.
- Removed unused functions: ``set_station_source``, ``set_network_source``,
  ``set_all_stations_source`` (use ``msnoise station add --source`` or the
  web UI), ``xr_open_ccf_mfdataset``, ``psd_ppsd_to_dataframe``, the
  ``Config``/``WorkflowStep`` helper methods and the module-level
  ``get_config``/``set_config`` of ``msnoise_table_def`` (use
  :mod:`msnoise.core.config`).
- Table prefix (several projects in one database): ``msnoise db init
  --prefix NAME``; every command now uses the prefixed tables (before, only
  ``db init`` created them and the rest of MSNoise used the plain names).
  Index and constraint names are prefixed too. ``db dump`` writes only the
  tables of the project, as ``jobs.csv``…; ``db import`` loads them back into
  the prefixed tables. ``declare_tables()`` now returns the module classes
  (it built a new set on every call).
- New jobs: a duplicate in a batch of new jobs dropped the whole batch (and
  the batches before it) while counting them as created. Duplicates are now
  removed first; rows inserted meanwhile by another worker are skipped one
  by one.
- ``msnoise populate --fromDA`` keeps the coordinates of known stations
  (#463). ``utils test`` exits non-zero when tests fail. ``qc plot-psd-rms``
  follows ``-v``/``-q``. ``utils jupyter`` listens on localhost only.
- Removed: ``msnoise db clean_duplicates`` (it deleted valid jobs of other
  lineages; the unique index already prevents duplicates), the no-op
  ``--dttname`` of ``plot mwcs-dvv``, the ``used`` argument of
  ``get_station_pairs`` (ignored), and the 1.x index creation in ``db init``
  and ``db upgrade`` (always failed silently).
- ``msnoise utils create-jobs preprocess|psd`` (``--date``,
  ``--date-range``, ``--set-number``) replaces ``create_preprocess_jobs``
  and ``create_psd_jobs``. Removed: ``config show-set`` (use ``config list
  mwcs.1``), ``config sync`` and ``config create-workflow-step(s)``
  (``config create-set`` wires new steps).
- MWCS, MWCS dt/t, WCT, WCT dt/t and stretching: jobs of a pair type
  switched off in the filter (``CC``/``SC``/``AC`` = N) stayed In progress;
  they are now marked Done.
- WCT (``wct_compute_dtt = N``): each batch overwrote the pair's WCT file,
  so new days dropped the earlier ones; results are now merged like the
  other steps.
- dv/v aggregation: a dt/t file that cannot be read (other than missing)
  fails the dv/v job instead of leaving the pair out of the average
  silently.
- New jobs after a moving stack: a single-pair ``mov_stack`` such as
  ``('10D','1D')`` was read as one day, so too few stack jobs were created
  after new CC results; an unreadable value now raises instead.
- A stored config value that cannot be read as its type (edited in the
  database) emptied its whole set silently; it now raises with the name.
- ``config check``: a check that cannot run is reported (``check.skipped``)
  instead of being skipped silently.
- Recomputing a day that now gives NaN (stricter cut, decorrelated stack)
  kept the old stored value: the update refilled NaN from the file. The
  recomputed values now replace the stored ones, NaN included (every
  output: stacks, MWCS, dt/t, stretching, WCT).
- Stretching: a pair whose best stretch hits the edge of
  ``±stretching_max`` on more than 10 % of the days now logs a warning (the
  values are NaN; a dv/v beyond the range was silent). Axial Seamount,
  2015 eruption: +4 to +8 % at 1–2 Hz, all NaN with the default 2 %.
- CC step, large arrays: with a linear daily stack and no ``keep_all``, the
  day's windows are summed as they come (one running sum per pair) instead of
  kept until the end of the day; the pair index is built once per channel set
  instead of for every window and filter (and the pair lookup is a set).
  Same CCFs. Synthetic 1-day array, 20 Hz: N = 50 stations, peak memory
  2.8 → 0.8 GB; N = 100 (4 950 pairs) ran out of memory on 8 GB, now
  1.6 GB.
- CC step, linear daily stack (no ``keep_all``, ``cc_type`` CC,
  ``cc_normalisation`` NO or POW): the day's cross-spectra are summed (on the
  filter band's bins when whitened) and inverted once per pair, instead of
  one inverse FFT per pair and window. Same CCFs. Synthetic 1-day array:
  CC CPU N = 50: 45 → 20 s; N = 100: 190 → 61 s.
- New :confval:`cc.max_distance`, :confval:`cc.min_distance` (km) and
  :confval:`cc.virtual_sources` (one-to-all): the station pairs kept when the
  CC jobs are created. For dense arrays (nodes, DAS) they cut the jobs, files
  and computation before anything is correlated (synthetic 25-station grid:
  300 pairs → 105 within 0.5 km, 24 for one virtual source).
- ``cc compute-cc --chunk-size``: a day is split into station tiles (the pairs
  between two blocks of ~sqrt(chunk size) stations) instead of runs of
  consecutive pairs, which needed most of the array in every batch. Same
  CCFs. Synthetic 100-station day, chunks of 300 pairs: CPU 321 → 273 s,
  peak memory 1.6 → 0.7 GB.
- New :confval:`cc.output_layout` = ``tile`` (opt-in, ``pair`` default) and
  :confval:`cc.tile_blocks`: stations are hashed into blocks and the CC step
  writes one file per tile (all pairs between two blocks), day, component and
  filter, instead of one per pair and day. A CC batch is one tile of a day,
  so each file has a single writer (any number of workers or HPC nodes, no
  locks). Files are written to a temp file then renamed (a killed worker
  leaves no partial file); a re-run writes a new part, the newest holding a
  pair wins. The stack, reference and results readers find the pairs in
  either layout. The stack and reference steps claim one tile at a time
  (each tile-day file opened once for all its pairs, kept open while the
  batch runs); their outputs stay one file per pair. Same CCFs and stacks.
- Large arrays from FDSN/EIDA: ``cc preprocess --chunk-size K`` (opt-in;
  ``run-workflow --chunk-size`` passes it on) takes at most K stations of a
  day per batch, so one bulk request and the memory cover K stations, not
  the whole array. New :confval:`global.fdsn_bulk_channels` (60): the
  channels of a batch are requested in parts of at most that many (servers
  limit the request size; a part without data no longer drops the others).
  ``config check`` warns when ``output_layout = tile`` is combined with
  ``preprocess_store = N`` (each station downloaded tile_blocks times a day).
- Disk and database estimates: ``msnoise config check`` / ``run-workflow``
  warn when the outputs still to write (estimated per step from stations,
  pairs, days, lags, moving stacks; uncompressed upper bound) exceed 80 % of
  the free space of the output folder's device, and when the SQLite file is
  on a network file system. The web overview shows the estimate per step, the
  free space and file system, and the job rows (UnderVolc 2009-2011: 22 GB
  estimated, 16 GB on disk; 717 k job rows, 108 MB estimated, 110 MB).
  Before the first job it is a simulation; *What if* (overview) recomputes
  it for another number of stations or days, and every step page shows the
  change of volume and jobs of the values being typed. ``new-jobs --init``
  prints the estimate and stops when it exceeds 1.5 x the free space
  (``--force``). Parameter loading no longer calls ``pydoc.locate`` per
  value (project checks 80 ms faster).
- Job creation after a pair's batch (refstack, stack) read the jobs of every
  pair for those days, for each pair: O(pairs²). It now reads only the
  batch's pairs. Synthetic 100 stations x 7 days, 100 refstack jobs: 94 → 22 s
  (job creation 76 → 6 s); the whole refstack step was 2 400 s.
- NetCDF outputs: zstd level 1 with byte shuffle instead of zlib level 4
  (new :confval:`global.netcdf_compression`: zstd, zlib or none; zlib when
  the HDF5 zstd plugin is missing). The float coordinates (lag axis) are
  compressed too: a daily CCF file is 34 kB instead of 64 kB, the lag axis
  (float64, uncompressed) was larger than the CCF. A 560 x 4801 moving stack:
  19 ms instead of 165 ms to write, 16 ms instead of 21 ms to read, 10.1 MB
  instead of 8.5 MB. Opt-in lossy :confval:`global.netcdf_bitround` (16 bits:
  relative error < 1e-5, 8.7 MB). Results bundles stay zlib (portable).
- ``run-workflow`` runs ``msnoise cc rotate`` between the stacks and the dv/v
  steps when :confval:`cc.rotation_components` is set (the R/T components
  were missing, with a warning per pair, unless rotate was run by hand).
- PSD step: a channel without instrument response gives one warning and no
  PSD (it gave one ObsPy warning per hour of data).
- Red-team fixes (large arrays, tile layout, FDSN):

  - stack/refstack tile claims: at most 5000 jobs per batch and ``IN`` lists
    in chunks (a tile's pairs x days exceeded SQLite's 32766 variables);
    tile and station-tile claims re-check ``flag = T`` under the lock (a
    worker that lost the race took Done jobs again).
  - A CC write in the other layout than the files present is refused
    (tile <-> pair switch served stale tiles or hid the pair files).
  - ``preprocess --chunk-size``: each chunk creates / re-queues only the CC
    pairs with one of its stations (it re-queued every CC job of the day,
    Done ones included, and upserted N²/2 pairs per chunk).
  - FDSN: a server error after the retries fails the batch (it returned
    nothing and the stations' day was marked Done without data).
  - Volume estimate: CC counts every filter; UTM distances in metres;
    ``new-jobs --init`` compares what is still to write (not the total) with
    the free space.
  - ``config check``: an unparsable ``wavelet.wavelet_type`` is an error
    (each WCT batch failed on it).
- **IMPACT** CC with :confval:`cc.keep_all` N crashed (broadcast error) on a
  day where every station stops in the middle of a window (common
  digitizer gap): the shorter window has another FFT length. Its
  cross-spectra are now summed apart and the CCFs averaged by number of
  windows (same daily CCF as with keep_all Y). Found on the Salton Sea
  (EN) data.
- Math/physics red-team fixes:

  - **IMPACT** Autocorrelation components with :confval:`filter.AC` N and
    :confval:`filter.SC` Y were computed as cross-components (whitened);
    they are now skipped.
  - **IMPACT** WCT dv/v error: the number of independent frequencies is
    capped by the frequencies actually measured (a time with one valid
    frequency had its error divided by up to 3), and a median over
    frequency carries the sqrt(pi/2) factor of a median's standard error.
  - **IMPACT** Network dv/v: single-station ZE and EZ (the same measurement)
    count once when pooling components.
  - PWS: a time gate longer than the CCF no longer fails; edges use the
    nearest coherence instead of a zero-padded boxcar.
  - ``config check``: a sub-day moving stack with :confval:`cc.keep_all` N
    is an error (only one CCF per day is stored).
  - MWCS step rounded to the nearest sample (was truncated).
  - Docs: SC means same station and different components; WCT coherence is
    the squared coherence; PSD whitening clips ~40 % of the bins; stretching
    :math:`\varepsilon` vs :math:`\varepsilon/(1+\varepsilon)`; Weaver
    error at low ``Coeff``; Z12 cannot be rotated.
- New :confval:`preprocess.preprocess_store` (Y default). N: the preprocessed
  days are not written; the CC step preprocesses each day in memory (local
  archive or FDSN/EIDA, same code), like 1.x. Same CCFs (bit-identical on
  Ridgecrest). Saves ~7 MB per station-day at 20 Hz, and the write/read
  (Ridgecrest, 7 days: 321 → 87 MB, preprocess + CC 40 → 36 s).
- ``config check``: warns when single-station autocorrelations or
  cross-components are listed in
  :confval:`cc.components_to_compute_single_station` but
  :confval:`filter.AC` / :confval:`filter.SC` is N (``filter.AC_off``,
  ``filter.SC_off``): the CC step skipped them and the reference step only
  logged "No data found".
- ``config check``: warns when the MWCS dt/t lag window holds fewer than 6
  MWCS windows (``dtt_width``, ``mwcs_wlen``, ``mwcs_step``, sides).
- MWCS dt/t: ``m0`` needs 2 valid windows, ``m`` and ``a`` 3 (were 4 and 5);
  errors keep the floor propagated from the window errors. With the
  settings of Lee et al. (2024) on Axial Seamount, the stricter minimum
  left 9 of 10 days NaN.
- ``msnoise utils download`` stopped with a TypeError after the waveforms,
  when fetching the StationXML (callback signature of ObsPy's
  MassDownloader).
  It now points the stations to the downloaded archive (adding a local
  data source if needed); before, ``scan-archive`` found nothing.
- ``--help``: the example commands of a command were reflowed into one
  paragraph; they are now shown line by line.
- WCT dt/t (``wavelet_dtt``) skipped the rotated components (RR, TT…)
  that the WCT step writes; it now processes them like the other steps.
- ``dvv_cc_error``, ``dvv_sc_error``, ``dvv_ac_error``: removed. The error
  column follows the dv/v column (``em`` for ``m``, ``em0`` for ``m0``).
- Plots: ``--show/--no-show`` only (``-s BOOL`` removed). ``utils
  export-dvv`` and ``export-params`` take the lineage (``-l``) only; the
  per-step ID options are removed (their short names differed between the
  two commands).
- Unreadable output files: reading (``MSNoiseResult``, plots, workers
  reading upstream results) deleted a corrupt NetCDF file and returned an
  empty array; it now raises. ``MSNoiseResult`` skips the file with a
  warning and flags Failed the jobs that wrote it (``msnoise reset``
  re-runs them); it silently dropped it before.

New CLI commands
~~~~~~~~~~~~~~~~

Config management:

.. code-block:: sh

    msnoise config list-sets
    msnoise config create-set stack
    msnoise config copy-set mwcs 1 mwcs 2
    msnoise config delete-set mwcs 2 --cascade
    msnoise config get cc.cc_sampling_rate
    msnoise config set mwcs.2.freqmin 1.0
    msnoise config reset mwcs.2.freqmin
    msnoise config add-band 1.0 5.0
    msnoise config check
    msnoise config explain mwcs_wlen
    msnoise config link mwcs_1 mwcs_dtt_2 --via stack_2

Station management (``msnoise station`` also lets you scan only a few
stations of a large archive):

.. code-block:: sh

    msnoise utils import-stationxml inventory.xml
    msnoise utils import-stationxml https://fdsn.org/.../query
    msnoise utils import-stationxml big.xml -s "BE.UCC,BE.M*" -c "HH?"
    msnoise station add BE.UCC BE.MEM --chan HHZ,HHE,HHN
    msnoise station set "BE.*" used=N
    msnoise station list
    msnoise station remove BE.MEM

Job utilities:

.. code-block:: sh

    msnoise utils create-jobs preprocess --date 2024-01-01
    msnoise utils create-jobs psd --date-range 2024-01-01 2024-01-31

PSD quality control
~~~~~~~~~~~~~~~~~~~

A PSD pipeline, independent of the CC pipeline:

- :mod:`msnoise.s20_psd_compute`: per-day PSD with ObsPy PPSD;
- :mod:`msnoise.s21_psd_compute_rms`: RMS per frequency band.

Plugins
~~~~~~~

The plugin system follows the workflow graph (:doc:`../plugins`). Plugins
can:

- register new workflow categories with the ``msnoise.plugins.workflow_chains``
  and ``msnoise.plugins.workflow_order`` entry points. New categories work
  with ``msnoise new-jobs --after``, job propagation and ``MSNoiseResult``;
- import from the stable :mod:`msnoise.plugins` module instead of
  ``msnoise.core.*``.


Documentation
-------------

- :ref:`workflow_concepts`: config sets, lineages, jobs, time labels.
- :doc:`../migration_1x`: command map and pitfalls for 1.x users.
- :ref:`config_reference`: every parameter, generated from the config
  CSVs.
- :doc:`../benchmarks`: one notebook per step, with synthetics of known
  dv/v.
- :doc:`../comparison`: 2.0 against 1.6.5 and pre-2.0 on real data.
- :ref:`web_interface`, :doc:`../results`, :doc:`../project`,
  :doc:`../papers`.


Removed / renamed
-----------------

Parameters (``msnoise db upgrade`` removes the old ones from a 2.x project
and prints their values):

- ``mwcs_dtt.dtt_maxerr`` (s) → :confval:`mwcs_dtt.dtt_maxerr_cycles`
  (cycles).
- ``wavelet.wct_ns`` (grid rows) → :confval:`wavelet.wct_ns_octaves`
  (octaves).
- ``wavelet.wct_freq_grid`` and ``wavelet.wct_nptsfreq``: removed (log grid
  only, :confval:`wavelet.wct_vpo`).
- ``wavelet_dtt.wct_maxdt`` (``|dt|``, s) →
  :confval:`wavelet_dtt.wct_maxdtt` (``|dt/t|``).
- ``filter.used``: removed.
- The ``filters`` table → ``filter`` config sets.

Modules and classes:

- ``msnoise/move2obspy.py`` → ``msnoise/core/compute.py``
- ``msnoise/preprocessing.py`` → ``msnoise/core/preprocessing.py``
- ``msnoise/default.py`` → per-category CSV files in ``msnoise/config/``
- ``msnoise/psd_compute.py`` → ``msnoise/s20_psd_compute.py``
- ``msnoise/psd_compute_rms.py`` → ``msnoise/s21_psd_compute_rms.py``
- ``LayeredParams`` → ``MSNoiseParams``

Commands: the 1.x names print the 2.x command to use (see
:doc:`../migration_1x`). ``msnoise config set name=value`` (1.x form) is
removed: use ``msnoise config set NAME VALUE``, where NAME is ``name``,
``category.name`` or ``category.N.name``.
``msnoise -c/--custom`` (custom plot scripts in the project folder) is
removed: read the results with ``MSNoiseResult`` and plot them yourself.


Contributors
------------

.. TODO Thomas: confirm the 2.0 contributor list (copied from
   CONTRIBUTORS.txt) and add the signature.

Xavier Béguin, Laure Brenot, Corentin Caudron, Clare Donaldson, Raphaël De
Plaen, Robert Green, Damiam Kula, Thomas Lecocq, Aurélien Mordret, Lukas E.
Preiswerk, Carmelo Sammarco, Arnaud Watlet, Alec Yates, Julien Govoorts,
Hong-Mao Huang.
