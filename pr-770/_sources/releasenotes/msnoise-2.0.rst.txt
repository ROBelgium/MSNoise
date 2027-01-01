.. include:: ../configs.hrst

MSNoise 2.0
===========

Release type: **major**

.. TODO Thomas: edit the intro below (draft) and add the signature.

MSNoise 2.0 is a rewrite of the processing model. A project is now a
**workflow graph**: several frequency bands, moving stacks, references and
dv/v methods live side by side, each path through the graph (a lineage)
computed and stored on its own. The dv/v methods were revised and tested on
synthetics with a known dv/v, and their errors are calibrated. The same data
run through 1.6.5, the last pre-2.0 version and 2.0 are compared in
:doc:`../comparison`.

1.x projects are not upgraded in place: create a 2.x project and follow
:doc:`../migration_1x`. **IMPACT** marks a change of computed values.

.. graphviz::
   :align: center
   :caption: 1.x ran one chain of commands with one set of parameters.
   :alt: Six boxes in one line: scan_archive, new_jobs, compute_cc, stack,
         compute_mwcs, compute_dtt.

   digraph v1 {
     rankdir=LR; bgcolor="transparent"; nodesep=0.2; ranksep=0.3;
     node [shape=box, style="rounded,filled", fillcolor="#f2f2f2", color="#9a9a9a",
           fontname="Helvetica", fontsize=11];
     edge [color="#9a9a9a", arrowsize=0.6];
     scan_archive -> new_jobs -> compute_cc -> stack -> compute_mwcs -> compute_dtt;
     compute_dtt [label="compute_dtt\n(dv/v)"];
   }

.. graphviz::
   :align: center
   :caption: 2.0: a workflow graph. Here two bands, two references (before and
             after an event) and three dv/v methods give twelve lineages, each
             computed and stored on its own; the single-station statistics
             (PSD, amplitude) run next to it.
   :alt: A graph from global, preprocess and cc to two filters, each with moving
         stacks and two references, each reference feeding MWCS, stretching
         and wavelet coherence, each ending in a dv/v step; PSD and amplitude
         branches from global.

   digraph v2 {
     rankdir=LR; bgcolor="transparent"; nodesep=0.12; ranksep=0.32;
     node [shape=box, style="rounded,filled", fillcolor="#e8f0fa", color="#4a7ab5",
           fontname="Helvetica", fontsize=10, height=0.3];
     edge [color="#4a7ab5", arrowsize=0.5];
     pre [label="preprocess_1"]; cc [label="cc_1"];
     psd [label="psd_1"]; rms [label="psd_rms_1"];
     amp [label="amplitude_1\n(opt-in)", style="rounded,filled,dashed"];
     g [label="global_1", fillcolor="#ffffff"];
     g -> pre -> cc; g -> psd -> rms; g -> amp;
     f1 [label="filter_1\n0.1–1 Hz"]; f2 [label="filter_2\n1–2 Hz"];
     cc -> f1; cc -> f2;
     node [fillcolor="#ffffff"];
     s1 [label="stack_1"]; s2 [label="stack_1"];
     f1 -> s1; f2 -> s2;
     r11 [label="refstack_1\nbefore"]; r12 [label="refstack_2\nafter"];
     r21 [label="refstack_1\nbefore"]; r22 [label="refstack_2\nafter"];
     s1 -> r11; s1 -> r12; s2 -> r21; s2 -> r22;
     node [fillcolor="#e8f0fa"];
     {rank=same; m11; m12; m21; m22}
     m11 [label="MWCS · stretching · WCT"]; m12 [label="MWCS · stretching · WCT"];
     m21 [label="MWCS · stretching · WCT"]; m22 [label="MWCS · stretching · WCT"];
     r11 -> m11; r12 -> m12; r21 -> m21; r22 -> m22;
     node [fillcolor="#24467f", fontcolor="white"];
     d11 [label="dv/v ×3"]; d12 [label="dv/v ×3"]; d21 [label="dv/v ×3"]; d22 [label="dv/v ×3"];
     m11 -> d11; m12 -> d12; m21 -> d21; m22 -> d22;
   }

.. contents::
    :local:
    :depth: 1


Highlights
----------

- **Config sets and a workflow graph.** Bands, moving stacks, references
  and dv/v methods in one project (:ref:`workflow_concepts`).
- **New steps.** Preprocessing (cached per day), reference stack (fixed or
  rolling), rotation to R/T, stretching, wavelet coherence (WCT) dt/t,
  network dv/v aggregation, PSD and PSD-RMS quality control, amplitude
  (band envelopes for RSAM/DSAR/SARA, noise classes of Groos & Ritter
  2009; opt-in).
- **NetCDF/xarray results**, sub-daily CCFs and moving stacks
  (``(window, step)`` pairs), read with
  :class:`~msnoise.results.MSNoiseResult` (:doc:`../results`).
- **Stations and data.** Location codes everywhere; per-station data
  sources (local archives, FDSN/EIDA); SQLite, MySQL/MariaDB, PostgreSQL,
  MSNoiseDB.
- **One command for the whole workflow**: ``msnoise utils run-workflow``
  (dry run, partial runs, HPC mode, script export). New or modified data
  re-queue exactly the results that depend on them (cron).
- **Checks and a web interface.** ``msnoise config check`` finds parameters
  that are valid alone but wrong together; ``msnoise admin`` shows the
  workflow tree with live checks and previews. Every parameter is documented
  in one place (:ref:`config_reference`).
- **dv/v methods revised and tested on known dv/v** (IMPACT). MWCS is no
  longer biased at low SNR, WCT works in octaves with a fit on the phase
  circle, and the errors of all methods are calibrated standard deviations
  (:ref:`methods_errors`, :ref:`methods_tests`).
- **Projects as files**: project YAML (``msnoise db init --from-yaml``,
  ``msnoise db export-yaml``) and project archives (:doc:`../project`).


Upgrading from 1.x
------------------

- A 1.x database cannot be upgraded: create a new project in a new folder,
  set the parameters and import the stations again; keep the 1.x folder to
  compare. ``msnoise db upgrade`` only upgrades 2.x projects.
- Python ≥ 3.14. Minimum versions of the core dependencies follow SPEC 0,
  like ObsPy (see :ref:`supported_versions`).
- Parameters are grouped in numbered **config sets** per step (``cc_1``,
  ``filter_1``, ``filter_2``…), set with ``msnoise config set
  category[.N].name VALUE``. A second band is ``msnoise config add-band FMIN
  FMAX``.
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

- **Time labels.** A moving stack is labelled at the end of its window: the
  daily stack of 2024-01-01 is labelled 2024-01-02 (1.x: 2024-01-01), so 2.0
  series are one day later (:ref:`concepts_time_labels`; the dv/v files say
  ``time_label = window_end``).
- **MWCS** (IMPACT): coherence smoothing, coherent delay search and a Huber
  fit recover 94 % of the dv/v at SNR 1 (1.x: about 2/3). 1.x behaviour:
  :confval:`mwcs.mwcs_coh_smoothing` 0, :confval:`mwcs.mwcs_delay`
  ``unwrap``, :confval:`mwcs_dtt.dtt_fit` ``ls``.
- **Errors** (IMPACT): dv/v errors of every method are standard deviations
  of the estimate (calibrated on synthetics), which also changes the
  weighted mean.
- **Lag windows** (IMPACT): station pairs start after the direct wave
  (distance / ``*_v`` + ``*_minlag``; ``*_lag = static`` for 1.x).
- **Cross-correlation** (IMPACT): time normalisation in two stages, before
  and after the whitening (:confval:`cc.time_norm_before_whiten`,
  :confval:`cc.time_norm_after_whiten`; default: clip at 3 × RMS, then RAMN);
  autocorrelations use PCC and an order-4 band-pass.
- **Stacks** (IMPACT): Wiener filter :confval:`stack.wiener_mode`
  ``adaptive`` by default.


Changes per step
----------------

One line per change; the step pages give the method, the defaults and how
each was tested.

- **Preprocessing** (:mod:`~msnoise.s02_preprocessing`): separate step,
  cached per day; local and FDSN/EIDA stations mixed; sub-sample alignment
  without per-chunk taper; Lanczos with 20 lobes; one channel per component
  (HHZ or BHZ, not both).
- **Cross-correlation** (:mod:`~msnoise.s03_compute_no_rotation`): two-stage
  time normalisation; RAMN window from the band (:confval:`cc.ramn_window`
  0); sub-daily windows kept (:confval:`cc.keep_all`) or daily stacks only;
  tile layout for large arrays (:confval:`cc.output_layout`); pair selection
  by distance or virtual sources.
- **Rotation** (:mod:`~msnoise.s04_rotate`): ``msnoise cc rotate`` makes ZR,
  ZT, RR, RT, TT from the stacked Z/E/N tensor.
- **Stacks and reference** (:mod:`~msnoise.s04_stack_mov`,
  :mod:`~msnoise.s04_refstack`): moving stacks as ``(window, step)``; the
  reference is its own step (fixed dates, or rolling: a number of windows or
  a time span); Wiener filter in ``adaptive`` mode, block by block across
  gaps.
- **MWCS** (:mod:`~msnoise.s05_compute_mwcs`,
  :mod:`~msnoise.s06_compute_mwcs_dtt`): unbiased at low SNR (above); delay
  search ± half a window; effective lags; delay-error limit in cycles
  (:confval:`mwcs_dtt.dtt_maxerr_cycles`); phase test of each time step;
  errors account for correlated frequency bins.
- **Stretching** (:mod:`~msnoise.s10_stretching`): new step; Weaver et al.
  (2011) errors; a maximum on the edge of the stretching range is NaN.
- **Wavelet coherence** (:mod:`~msnoise.s08_compute_wct`,
  :mod:`~msnoise.s09_compute_wct_dtt`): dt/t computed in the same pass by
  default (no WCT file); log frequency grid and smoothing in octaves; fit on
  the phase circle; coherence weights; decorrelated time steps are NaN.
- **dv/v aggregation** (:mod:`~msnoise.s07_compute_dvv`): median, means,
  trimmed mean and percentiles over pairs, per pair type and component,
  with errors of the mean; a rolling reference is inverted into a dv/v
  series (:ref:`rolling_reference`).
- **PSD** (:mod:`~msnoise.s20_psd_compute`,
  :mod:`~msnoise.s21_psd_compute_rms`): per-day PPSD and band RMS,
  independent of the CC pipeline.


Workflow, CLI and web interface
-------------------------------

- **Config sets, lineages, link scopes** (:ref:`workflow_concepts`):
  ``msnoise config list-sets | create-set | copy-set | delete-set |
  add-band | link``.
- **Running** (:ref:`run_workflow`): ``msnoise utils run-workflow`` runs
  every step in order, in HPC mode (next jobs created once per step;
  ``--no-hpc`` to opt out); failed batches are marked Failed and the run goes
  on; ``--export-script`` for clusters.
- **Progress bars** in a terminal for the workers, ``run-workflow`` and
  ``scan-archive`` (folders scanned); the log goes to ``logs/`` meanwhile
  (``-v`` or ``MSNOISE_PROGRESS=0``: plain log lines).
- **Checks**: ``msnoise config check`` (also before every run and live in
  the web interface; :ref:`project_checks`) and ``msnoise config explain
  NAME``.
- **Stations**: ``msnoise utils import-stationxml`` (files or FDSN URLs,
  with filters) and ``msnoise station list | add | set | remove``.
- **Web interface** (:ref:`web_interface`): ``msnoise admin``, opened with
  the access token it prints.
- **Plugins** (:doc:`../plugins`): ``msnoise plugin`` commands and a config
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

.. TODO Thomas: signature.

Code contributors since 1.6: Thomas Lecocq, Alec Yates, Laure Brenot,
Hong-Mao Huang, Dylan Pulver, Jannik Kuehn, Omry Volk.

Thanks to Laure Brenot, Corentin Caudron and Raphaël De Plaen, and to
everyone who tested the development versions and reported problems.
