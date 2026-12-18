.. include:: ../configs.hrst

MSNoise 2.0
===========

Release type: **major**

Since 1.6.5: over
2300 commits and about 80 000 lines of code, tests and documentation added or
changed. MSNoise 2.0 is a rewrite of the processing model. A project is now a
**workflow graph**: several frequency bands, moving stacks, references and
dv/v methods live side by side, each path through the graph (a lineage)
computed and stored on its own. The dv/v methods were revised and tested on
synthetics with a known dv/v, and their errors are calibrated. The same data
run through 1.6.5, the last pre-2.0 version and 2.0 are compared in
:doc:`../comparison`.

Besides dv/v, MSNoise now covers the single-station side of ambient noise:
PSDs and noise levels, band envelopes and noise classes, H/V curves, and a
time-series analysis toolbox for all these results. The method pages say
what was tested and how, and the example notebooks
(:doc:`../notebooks/index`) run on real and synthetic data each time the
documentation is built.

1.x projects are not upgraded in place: create a 2.x project and follow
:doc:`../migration_1x`. **IMPACT** marks a change of computed values.

Thanks to everyone who tested the development versions. Please tell us how
you use MSNoise, and cite it (:footcite:t:`Lecocq2014`)!

*Thomas*

.. include:: ../workflow_graphs.hrst

.. contents::
    :local:
    :depth: 1


Highlights
----------

- Config sets and a workflow graph. Bands, moving stacks, references
  and dv/v methods in one project (:ref:`workflow_concepts`).
- New steps. Preprocessing (cached per day), reference stack (fixed or
  rolling), rotation to R/T, stretching, wavelet coherence (WCT) dt/t,
  network dv/v aggregation, PSD and PSD-RMS quality control, amplitude
  (band envelopes for RSAM/DSAR/SARA, noise classes of Groos & Ritter
  2009; opt-in).
- Spectroscopy (df/f), a fourth dv/v method (opt-in): the relative
  frequency shift of the spectral fluctuations of the CCFs
  (Sens-Schönfelder 2026).
- H/V and window QC from the results. H/V curves from the
  autocorrelations or the PSDs, peak tracking in time, and window power to
  flag transients and loud or quiet periods.
- Time-series analysis (:doc:`../tsa`): daily and weekly cycles,
  seasons, breaks, robust trends with recoveries, relations between series;
  the same for directions (circular statistics).
- Plots in one style: ``msnoise`` plot themes (light, dark, bright) and
  colour maps with uniform lightness (:ref:`plot_themes`).
- NetCDF/xarray results, sub-daily CCFs and moving stacks
  (``(window, step)`` pairs), read with
  :class:`~msnoise.results.MSNoiseResult` (:doc:`../results`).
- Stations and data. Location codes everywhere; per-station data
  sources (local archives, FDSN/EIDA); SQLite, MySQL/MariaDB, PostgreSQL,
  MSNoiseDB.
- One command for the whole workflow: ``msnoise utils run-workflow``
  (dry run, partial runs, HPC mode, script export). New or modified data
  re-queue exactly the results that depend on them (cron).
- Checks and a web interface. ``msnoise config check`` finds parameters
  that are valid alone but wrong together; ``msnoise admin`` shows the
  workflow tree with live checks and previews. Every parameter is documented
  in one place (:ref:`config_reference`).
- dv/v methods revised and tested on known dv/v (IMPACT). MWCS is no
  longer biased at low SNR, WCT works in octaves with a fit on the phase
  circle, and the errors of all methods are calibrated standard deviations
  (:ref:`methods_errors`, :ref:`methods_tests`).
- Projects as files: project YAML (``msnoise db init --from-yaml``,
  ``msnoise db export-yaml``) and project archives (:doc:`../project`).


Upgrading from 1.x
------------------

- A 1.x database cannot be upgraded: create a new project in a new folder,
  set the parameters and import the stations again; keep the 1.x folder to
  compare. ``msnoise db upgrade`` only upgrades 2.x projects.
- Python ≥ 3.13 (SPEC 0). Minimum versions of the core dependencies follow SPEC 0,
  like ObsPy (see :ref:`supported_versions`).
- Parameters are grouped in numbered **config sets** per step (``cc_1``,
  ``filter_1``, ``filter_2``…), set with ``msnoise config set
  category[.N].name VALUE``. A second band is ``msnoise config add-band FMIN
  FMAX``.
- The MWCS, wavelet, wavelet-dt/t and dv/v bands are empty by default and
  follow the filter band: change the filter and the dv/v steps after it
  measure in the new band. A band set by hand is listed by
  ``msnoise config check``; ``msnoise config follow-band STEP`` (or a button
  on the step page of the web admin) empties it again.
- The parameters in seconds of the dv/v steps (``mwcs_wlen``, ``mwcs_step``,
  ``dtt_width``, ``stretching_width``, ``wct_width``, …) are empty by default
  and scale with the band (value at 0.1 Hz × 0.1 / ``freqmin``, with the
  floors of ``msnoise config check``). Unchanged at the default 0.1–1 Hz.
- A **negative** :confval:`refstack.ref_begin` / :confval:`refstack.ref_end`
  now means a *rolling* reference (1.x: a fixed REF over the last days). Use
  dates for a fixed REF.
- Commands are grouped by step and kebab-case (``msnoise cc compute-cc``,
  ``msnoise cc dtt compute-mwcs``…); ``qc`` is now ``stats`` (``msnoise
  stats compute-psd``); a 1.x name prints the 2.x one. Full
  map: :doc:`../migration_1x`.
- Results are NetCDF under ``OUTPUT/<lineage>/_output/``; pair names include
  the location (``NET.STA.LOC:NET.STA.LOC``); network dv/v is in percent by
  default.
- Parallel workers need PostgreSQL, MySQL/MariaDB or MSNoiseDB.


Results that differ from 1.x
----------------------------

- Time labels. A moving stack is labelled at the end of its window: the
  daily stack of 2024-01-01 is labelled 2024-01-02 (1.x: 2024-01-01), so 2.0
  series are one day later (:ref:`concepts_time_labels`; the dv/v files say
  ``time_label = window_end``).
- MWCS (IMPACT): coherence smoothing, coherent delay search and a Huber
  fit recover 94 % of the dv/v at SNR 1 (1.x: about 2/3). 1.x behaviour:
  :confval:`mwcs.mwcs_coh_smoothing` 0, :confval:`mwcs.mwcs_delay`
  ``unwrap``, :confval:`mwcs_dtt.dtt_fit` ``ls``.
- Errors (IMPACT): dv/v errors of every method are standard deviations
  of the estimate (calibrated on synthetics), which also changes the
  weighted mean.
- Lag windows (IMPACT): station pairs start after the direct wave
  (distance / ``*_v`` + ``*_minlag``; ``*_lag = static`` for 1.x).
- Cross-correlation (IMPACT): time normalisation in two stages, before
  and after the whitening (:confval:`cc.time_norm_before_whiten`,
  :confval:`cc.time_norm_after_whiten`; default: clip at 3 × RMS, then RAMN);
  autocorrelations use PCC and an order-4 band-pass.
- Stacks (IMPACT when used): the Wiener filter (:confval:`stack.wienerfilt`,
  off by default, as in 1.x) works in :confval:`stack.wiener_mode`
  ``adaptive`` by default.


Changes per step
----------------

One line per change; the step pages give the method, the defaults and how
each was tested.

- Preprocessing (:mod:`~msnoise.s02_preprocessing`): separate step,
  cached per day; local and FDSN/EIDA stations mixed; sub-sample alignment
  without per-chunk taper; Lanczos with 20 lobes; one channel per component
  (HHZ or BHZ, not both).
- FDSN/EIDA sources: with :confval:`global.fdsn_keep_raw` the raw days go
  to one cache (``_raw/<date>/``) that every step reads (preprocess, psd,
  amplitude): a step downloads only what the cache lacks. ``msnoise config
  check`` warns when a remote source is read by several steps without it.
- Cross-correlation (:mod:`~msnoise.s03_compute_no_rotation`): two-stage
  time normalisation; RAMN window from the band (:confval:`cc.ramn_window`
  0); sub-daily windows kept (:confval:`cc.keep_all`) or daily stacks only;
  tile layout for large arrays (:confval:`cc.output_layout`); pair selection
  by distance or virtual sources.
- Rotation (:mod:`~msnoise.s04_rotate`): ``msnoise cc rotate`` makes ZR,
  ZT, RR, RT, TT from the stacked Z/E/N tensor.
- Stacks and reference (:mod:`~msnoise.s04_stack_mov`,
  :mod:`~msnoise.s04_refstack`): moving stacks as ``(window, step)``; the
  reference is its own step (fixed dates, or rolling: a number of windows or
  a time span); Wiener filter in ``adaptive`` mode, block by block across
  gaps.
- MWCS (:mod:`~msnoise.s05_compute_mwcs`,
  :mod:`~msnoise.s06_compute_mwcs_dtt`): unbiased at low SNR (above); delay
  search ± half a window; effective lags; delay-error limit in cycles
  (:confval:`mwcs_dtt.dtt_maxerr_cycles`); phase test of each time step;
  errors account for correlated frequency bins.
- Stretching (:mod:`~msnoise.s10_stretching`): a full step with its own
  jobs (1.x had ``compute_stretching``, without the workflow); Weaver et al.
  (2011) errors; a maximum on the edge of the stretching range is NaN.
- Wavelet coherence (:mod:`~msnoise.s08_compute_wct`,
  :mod:`~msnoise.s09_compute_wct_dtt`): dt/t computed in the same pass by
  default (no WCT file); log frequency grid and smoothing in octaves; fit on
  the phase circle; coherence weights; decorrelated time steps are NaN.
- dv/v aggregation (:mod:`~msnoise.s07_compute_dvv`): median, means,
  trimmed mean and percentiles over pairs, per pair type and component,
  with errors of the mean; a rolling reference is inverted into a dv/v
  series (:ref:`rolling_reference`).
- Spectroscopy (:mod:`~msnoise.s11_spectro`): new opt-in step
  (``spectro`` and ``spectro_dvv`` config sets); df/f of each moving stack
  against the reference from the fluctuations of their amplitude spectra,
  stored as ``Delta`` (1 + df/f), ``Coeff`` and ``Error``; aggregated to
  dv/v like the other methods. ``msnoise config check`` notes when whitening
  or PCC change the spectral amplitudes.
- PSD (:mod:`~msnoise.s20_psd_compute`,
  :mod:`~msnoise.s21_psd_compute_rms`): per-day PPSD and band RMS,
  independent of the CC pipeline.
- Amplitude (:mod:`~msnoise.s22_amplitude_compute`): new opt-in step;
  band envelopes (RSAM, DSAR, SARA) and noise classes.


Results, analysis and plots
---------------------------

- Readers (:doc:`../results`): ``MSNoiseResult.get_*`` for every step,
  including ``get_spectro``; ``get_psd`` reads lazily, so years of PSDs fit
  in memory.
- H/V (``get_hvsr``, :mod:`msnoise.core.hvsr`): diffuse-field H/V
  √((P_E + P_N) / P_Z) from the ZZ, EE, NN autocorrelations (moving stacks,
  or windows selected by time of day and cleaned of transients) or from the
  PSD windows; mean or median, octave smoothing, grouped by day or any
  period. Processed in blocks, in parallel (``n_jobs``).
  The autocorrelation lags are tapered by a Parzen window: a Bartlett
  window leaked the microseism into the higher bands (H/V −14 % at 5.5 Hz
  on a synthetic, a peak at 0.8 Hz flattened). Benchmarked against Geopsy
  and hvsrpy on a synthetic and on four BE stations: same f0; Geopsy and
  hvsrpy are biased up by 17 % and 6 % (see :mod:`msnoise.core.hvsr`).
  PSD windows are matched across components to the second (their start
  times can differ by a microsecond, which left no common window).
- Peak tracking (:func:`msnoise.core.peaks.track_peak`): follows one
  peak (an H/V f0, a spectral line) through time with a Viterbi path, with
  sub-sample positions.
- Window QC (``get_window_power``, :mod:`msnoise.core.qc`): the power of
  every window from the autocorrelations or the PSDs;
  ``flag_windows`` flags transients and loud or quiet periods,
  ``daily_summary`` lists the days to check.
- Time-series analysis (:mod:`msnoise.core.tsa`,
  :mod:`msnoise.core.tsa_circular`): cycles, decomposition, group tests,
  period comparisons, change points, periodograms, lagged correlations and
  Granger tests. ``robust_trend``: Huber fit with HAC errors, seasonal
  harmonics, steps, slope changes, exponential or logarithmic recoveries
  with a profile interval on their time constant (``tau_bounds``), drops.
  Circular versions for directions (phasor statistics, rolling means,
  unwrapping).
- Plots (:doc:`../plotting`): ``msnoise ... plot`` commands for each
  step; the time-series plots in :mod:`msnoise.plots.tsa` and
  :mod:`msnoise.plots.tsa_circular`; ``--theme`` (or
  ``MSNOISE_THEME``, ``set_theme``) picks one of the four ``msnoise``
  themes or ``light``, ``dark``, ``paper``, ``matplotlib``
  (:ref:`plot_themes`).
- Notebooks (:doc:`../notebooks/index`): tutorials, benchmarks, case
  studies and published results, executed when the documentation is built.


Workflow, CLI and web interface
-------------------------------

- Config sets, lineages, link scopes (:ref:`workflow_concepts`):
  ``msnoise config list-sets | create-set | copy-set | delete-set |
  add-band | link``.
- Running (:ref:`run_workflow`): ``msnoise utils run-workflow`` runs
  every step in order, in HPC mode (next jobs created once per step;
  ``--no-hpc`` to opt out); failed batches are marked Failed and the run goes
  on; ``--export-script`` for clusters.
- Progress bars in a terminal for the workers, ``run-workflow`` and
  ``scan-archive`` (folders scanned); the log goes to ``logs/`` meanwhile
  (``-v`` or ``MSNOISE_PROGRESS=0``: plain log lines).
- Checks: ``msnoise config check`` (also before every run and live in
  the web interface; :ref:`project_checks`) and ``msnoise config explain
  NAME``.
- Stations: ``msnoise utils import-stationxml`` (files or FDSN URLs,
  with filters) and ``msnoise station list | add | set | remove``.
- Web interface (:ref:`web_interface`): ``msnoise admin``, opened with
  the access token it prints. Stations and data sources are edited on the
  Stations & data page (the 1.x table editors are gone).
- Plugins (:doc:`../plugins`): ``msnoise plugin`` commands and a config
  table; import from :mod:`msnoise.plugins`. The workflow topology is fixed
  (the 1.x ``jobtypes`` entry point is removed).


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
- ``filter.used``: removed. The ``filters`` table → ``filter`` config sets.

Modules and classes:

- ``msnoise/api.py`` (one file in 1.x) → ``msnoise/core/``, one module per
  topic: ``db``, ``config``, ``workflow``, ``stations``, ``io``, ``signal``,
  ``compute``, ``preprocessing``, ``rotation``, ``fdsn``, ``checks``, … (see
  :doc:`../core`). ``from msnoise.api import …`` still works (it re-exports
  ``msnoise.core``), but many functions changed: they take the database
  session first, and config sets or lineages instead of single parameters.
  Read results with ``MSNoiseResult`` rather than the ``core.io`` functions.
- ``msnoise/move2obspy.py`` → ``msnoise/core/compute.py``
- ``msnoise/preprocessing.py`` → ``msnoise/core/preprocessing.py``
- ``msnoise/default.py`` → per-category CSV files in ``msnoise/config/``
- ``msnoise/psd_compute.py`` → ``msnoise/s20_psd_compute.py``
- ``msnoise/psd_compute_rms.py`` → ``msnoise/s21_psd_compute_rms.py``
- ``LayeredParams`` → ``MSNoiseParams``

Commands: the 1.x names print the 2.x command to use (see
:doc:`../migration_1x`). ``msnoise config set name=value`` (1.x form) is
removed: use ``msnoise config set NAME VALUE``. ``msnoise -c/--custom``
(custom plot scripts in the project folder) is removed: read the results
with ``MSNoiseResult`` and plot them yourself.


Contributors
------------

Code contributors since 1.6: Thomas Lecocq, Alec Yates, Laure Brenot,
Hong-Mao Huang, Dylan Pulver, Jannik Kuehn, Omry Volk.

Thanks to Laure Brenot, Corentin Caudron and Raphaël De Plaen, and to
everyone who tested the development versions and reported problems.

.. footbibliography::
