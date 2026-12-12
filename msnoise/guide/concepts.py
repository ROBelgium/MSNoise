# Documentation module: the text below is the page "Workflow concepts" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _workflow_concepts:

*****************
Workflow concepts
*****************

This page explains the four ideas behind an MSNoise project: config sets,
workflow steps, lineages and jobs. The rest of the documentation uses them
everywhere.

.. contents::
    :local:
    :depth: 2


.. _concepts_configsets:

Config sets
===========

A *config set* is a named group of parameters for one processing category.
Every category (``cc``, ``mwcs``, ``filter``, ``stack``, …) can have one or
more config sets, numbered from 1.

A config set is one choice of parameters for one processing step.

Creating and inspecting config sets
-----------------------------------

.. code-block:: sh

    # List all config sets
    msnoise config list-sets

    # A second stretching set with default values, added to the workflow
    # next to stretching_1 (same inputs and outputs)
    msnoise config create-set stretching

    # Or a copy of an existing set (also added next to it)
    msnoise config copy-set mwcs 1 mwcs 3

    # Inspect and edit
    msnoise config list mwcs          # all mwcs sets
    msnoise config list mwcs.3        # mwcs set 3 only
    msnoise config set mwcs.3.mwcs_wlen 20
    msnoise config explain mwcs_wlen  # meaning, unit, values per set, checks
    msnoise config check              # check the whole project

Parameter notation uses dots: ``category.set_number.param_name``.
For set 1 (the default), the set number can be omitted: ``mwcs.freqmin``.

Some parameters only matter for some values of another one of the same set:
``pws_power`` only with ``stack_method`` = pws or tfpws, ``dtt_minlag`` only
with ``dtt_lag`` = static, the reference stack method only for a fixed
reference. The parameter reference says "Used when …"; the web form greys
these parameters out, ``config list`` and ``config explain`` mark them "no
effect", ``config set`` says when a change turns others on or off, and
``config check --all`` lists changed values that have no effect.

The rules are in the ``depends`` column of ``msnoise/config/config_*.csv``
(plugins can use it too): ``stack_method=pws|tfpws`` (equals one of),
``whitening!=N`` (none of), ``rotation_components!=`` (is set), ``!ref_begin<0``
(not negative); ``;`` joins conditions that must all hold.

Example: two filter bands
-------------------------

A frequency band is more than a filter: the MWCS and wavelet sets after it
have their own band too. ``add-band`` copies the filter and every step after
it, sets the new band on the copies and links them as a new branch:

.. code-block:: sh

    msnoise config add-band 1.0 5.0          # filter_2, mwcs_2, wavelet_2, …
    msnoise config check

Both bands share the preprocessed data and the cross-correlation step (a cc
job computes all filters at once). They give separate stacked CCFs, MWCS
results and dv/v curves, written to separate folders under ``OUTPUT/``. The web
interface does the same from its Workflow page ("Add a frequency band").


.. _concepts_steps_links:

Workflow steps and links
========================

Every config set becomes a workflow step in the database (table
``WorkflowStep``). Workflow links (table ``WorkflowLink``) connect the steps
into the processing graph.

The default graph is:

.. graphviz::
   :align: center
   :alt: The default workflow graph. global_1 leads to preprocess_1, cc_1 and
         filter_1, and to psd_1 then psd_rms_1. filter_1 leads to stack_1 and
         refstack_1; stack_1 is paired with refstack_1. refstack_1 leads to
         mwcs_1, stretching_1 and wavelet_1, each followed by its dt/t and
         dv/v steps. The lineage of mwcs_dtt_dvv_1 is drawn thicker.
   :caption: The default workflow. Dashed boxes are pass-through steps
             (parameters only, no jobs); the dashed arrow pairs the moving
             stacks with a reference. The thick path is one lineage: its
             MWCS results are in
             OUTPUT/preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1/.

   digraph workflow {
     rankdir=LR; bgcolor="transparent"; nodesep=0.18; ranksep=0.32;
     node [shape=box, style="rounded,filled", fillcolor="#e8f0fa", color="#4a7ab5",
           fontname="Helvetica", fontsize=10, height=0.3, margin="0.08,0.04"];
     edge [color="#4a7ab5", arrowsize=0.55];
     global_1 [style="rounded,dashed", fillcolor="#ffffff"];
     filter_1 [style="rounded,dashed", fillcolor="#ffffff"];
     node [fillcolor="#e8f0fa"];
     preprocess_1 [color="#24467f", penwidth=2];
     cc_1 [color="#24467f", penwidth=2];
     stack_1 [color="#24467f", penwidth=2];
     refstack_1 [color="#24467f", penwidth=2];
     mwcs_1 [color="#24467f", penwidth=2];
     mwcs_dtt_1 [color="#24467f", penwidth=2];
     mwcs_dtt_dvv_1 [fillcolor="#24467f", fontcolor="white", color="#24467f"];
     global_1 -> preprocess_1;
     preprocess_1 -> cc_1 -> filter_1 [color="#24467f", penwidth=2];
     filter_1 -> stack_1 [color="#24467f", penwidth=2];
     filter_1 -> refstack_1;
     stack_1 -> refstack_1 [style=dashed, color="#24467f", penwidth=2, label=" paired", fontsize=9, fontname="Helvetica", fontcolor="#555e6d"];
     refstack_1 -> mwcs_1 [color="#24467f", penwidth=2];
     mwcs_1 -> mwcs_dtt_1 -> mwcs_dtt_dvv_1 [color="#24467f", penwidth=2];
     refstack_1 -> stretching_1 -> stretching_dvv_1;
     refstack_1 -> wavelet_1 -> wavelet_dtt_1 -> wavelet_dtt_dvv_1;
     global_1 -> psd_1 -> psd_rms_1;
   }

``stack_N`` and ``refstack_M`` are both computed from the daily CCFs of the
filter: the reference is built once per filter and shared. The link from
``stack_N`` to ``refstack_M`` is a *pairing*: it says "compare the moving
stacks of stack_N with the reference of refstack_M". The dv/v steps then
work on that pair, and their results are stored under
``…/filter_1/stack_1/refstack_1/mwcs_1/…``.

Lineages and link scopes
------------------------

A *lineage* is one path through the graph, e.g.
``preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1/mwcs_dtt_1``. Results
are stored per lineage, so branches never overwrite each other.

By default every link is used by every lineage that reaches it, so the number
of results is the product of the branches: 2 stacks × 2 ``mwcs_dtt`` sets
give 4 dv/v. When only some combinations make sense, give the link a
*scope*: it is then used only by lineages that go through one of the scope
steps.

.. code-block:: sh

    # mwcs_dtt_1 only after stack_1, mwcs_dtt_2 only after stack_2: 2 dv/v
    msnoise config link mwcs_1 mwcs_dtt_1 --via stack_1
    msnoise config link mwcs_1 mwcs_dtt_2 --via stack_2
    msnoise config links                     # list links and their scopes
    msnoise config link mwcs_1 mwcs_dtt_1 --all   # remove the scope

The same is available on the web Workflow page (click an arrow) and in the
project YAML (``via: [stack_1]`` next to ``after:``). Jobs of lineages a
scope excludes are deleted when the scope is set; result files stay on disk.

Steps are created from the config sets. The web interface
(``msnoise admin``) shows the workflow graph and lets you edit it.

Pass-through categories
-----------------------

Some categories (``filter``, ``global``) are *pass-through* steps: they have
no worker and no jobs. They only hold parameters. When jobs are created for
the next steps, MSNoise goes through them to the steps after them.


.. _concepts_lineages:

Lineages
========

A *lineage* is the path from the first step of the graph to the current
step. It is stored as step names separated by ``/``:

.. code-block:: text

    preprocess_1/cc_1/filter_1/refstack_1                  # refstack (next to stack)
    preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1   # mwcs: both parents

Every job has a lineage ID that points to this string. The lineage has two
uses:

1. Output path: the lineage becomes the folder tree under ``OUTPUT/``. For
   example, the MWCS results of the ``filter_1`` branch are written to::

       OUTPUT/preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1/_output/

   and the same step on the ``filter_2`` branch writes to::

       OUTPUT/preprocess_1/cc_1/filter_2/stack_1/refstack_1/mwcs_1/_output/

   Two branches therefore never overwrite each other.

2. Parameters: a worker reads the parameters of every step in its lineage,
   in one ``MSNoiseParams`` object. ``params.mwcs.freqmin`` is therefore the
   value of the config set of this branch.

Reading lineages
----------------

.. code-block:: python

    from msnoise.plugins import connect, get_next_lineage_batch

    db = connect()
    batch = get_next_lineage_batch(db, "mwcs", group_by="pair_lineage")
    print(batch["lineage_str"])        # e.g. "preprocess_1/.../mwcs_1"
    print(batch["lineage_names"])      # ["preprocess_1", "cc_1", ..., "mwcs_1"]
    print(batch["params"].mwcs.freqmin)   # correct for this branch


.. _concepts_jobs:

Jobs
====

A *job* is one unit of work: ``(day, pair, step, lineage)``. Jobs are stored
in the ``Job`` table, with a flag:

.. list-table::
   :header-rows: 1
   :widths: 10 90

   * - Flag
     - Meaning
   * - ``T``
     - Todo: ready for a worker
   * - ``I``
     - In progress: taken by one worker (never by two)
   * - ``D``
     - Done: finished without error
   * - ``F``
     - Failed: the worker raised an error

Job life cycle
--------------

.. code-block:: text

    msnoise new-jobs          ->  creates T jobs for preprocess and psd
    worker takes a job        ->  T to I   (one worker per job, safe in parallel)
    worker finishes           ->  I to D
    worker finishes           ->  creates T jobs for the next step(s)
    worker raises an error    ->  I to F

    msnoise reset cc_1        ->  I and F jobs back to T    (step name)
    msnoise reset cc          ->  all cc_N steps            (category name)
    msnoise reset cc_1 --all  ->  all cc_1 jobs to T, also D
    msnoise reset cc -a -d    ->  cc_1 and every step after it

Run the whole workflow
~~~~~~~~~~~~~~~~~~~~~~

After creating the jobs, run every step in order with one command:

.. code-block:: sh

    msnoise utils run-workflow              # sequential, 1 worker
    msnoise utils run-workflow -t 8         # 8 parallel workers per step
    msnoise utils run-workflow --dry-run    # show the plan, run nothing
    msnoise utils run-workflow --export-script run.sh   # write a shell script

See :ref:`run_workflow` in the how-to recipes for all options.

HPC mode
--------

When :confval:`global.hpc` is ``Y``, the workers do not create the jobs of
the next step. You run ``msnoise new-jobs --after X`` between steps instead.
``msnoise utils run-workflow --hpc`` does this for you.


.. _concepts_output_paths:

Output paths
============

All output files follow the same folder tree::

    OUTPUT / lineage_names_upstream / step_name / _output / mov_stack / component / pair.nc

where ``lineage_names_upstream`` is the lineage without the current step.

Examples:

.. code-block:: text

    OUTPUT/preprocess_1/cc_1/filter_1/_output/all/ZZ/YA.UV05.00_YA.UV06.00/2024-01-01.nc
    OUTPUT/preprocess_1/cc_1/filter_1/stack_1/_output/1D_1D/ZZ/YA.UV05.00_YA.UV06.00.nc
    OUTPUT/preprocess_1/cc_1/filter_1/refstack_1/_output/REF/ZZ/YA.UV05.00_YA.UV06.00.nc   # refstack folder (no stack_N)
    OUTPUT/preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1/_output/1D_1D/ZZ/YA.UV05.00_YA.UV06.00.nc   # mwcs: both parents
    OUTPUT/psd_1/_output/daily/YA.UV05.00.HHZ/2024-01-01.nc
    OUTPUT/psd_1/psd_rms_1/_output/YA.UV05.00.HHZ.nc


.. _concepts_time_labels:

Time labels and lag windows
===========================

**CC windows.** Each day is cut into windows of exactly ``corr_duration``
seconds of samples, on a grid from 00:00 (``overlap`` sets the step): the
windows of a station that starts recording at 03:17 are the 03:30, 04:00…
windows of the others. A window is labelled by its
nominal end (start + ``corr_duration``) and stored in the file of the
day it starts in: the last window of 2024-01-01 is labelled
2024-01-02 00:00.

**Moving stacks** ``(rolling, step)`` are labelled at the end of their
window, on a fixed grid (multiples of ``step`` since 1970-01-01): the stack
labelled ``L`` holds the CC windows ending in ``(L - rolling, L]``. The
daily stack of 2024-01-01 is labelled 2024-01-02 00:00; the ``('2h','1h')``
stack labelled 06:00 holds the data of 04:00–06:00. MWCS, stretching, WCT
and dv/v keep these labels. MSNoise 1.x labelled the daily stack of
2024-01-01 as 2024-01-01: compared with 1.x, a 2.0 series is one day later.
The dv/v files say so in their ``time_label`` attribute (``window_end``).
A job for day ``d`` recomputes every label whose
window contains part of ``d`` (``d < L < d + 1 day + rolling``).

**PSD and RMS** keep ObsPy's PPSD convention: a time is the start of
its PSD window.

**Lag axis.** ``2 · round(maxlag · cc_sampling_rate) + 1`` lags, spaced
``1/cc_sampling_rate``, zero lag in the middle.

**Lag windows** (MWCS dt/t, stretching, WCT) keep
``start ≤ |lag| ≤ start + width`` on both sides (or one side with
``*_sides``; autocorrelations use the positive lags only, their two sides
being the same samples). ``start`` is ``*_minlag`` (``*_lag = static``) or, by
default, ``*_minlag`` after the direct wave: interstation distance /
``*_v`` + ``*_minlag`` (``dynamic``; ``*_minlag`` is 0 by default).
Single-station pairs (autocorrelations and cross-components of one station)
start at ``*_ac_minlag`` (5 s by default) in both modes. MWCS uses the windows lying entirely in that range; WCT
starts each frequency one period later, so that its wavelet lies in the
coda.

**Sample grid.** Preprocessed traces have their samples on whole multiples
of ``1/cc_sampling_rate`` (since 1970-01-01), so the samples of all stations
are simultaneous.


.. _whitening_dvv:

Whitening before dv/v
=====================

With ``mwcs_whiten``, ``stretching_whiten`` or ``wct_whiten`` = Y (off by
default), the REF and every moving stack are whitened just before the dv/v
measurement: each trace is divided, in the frequency domain, by its own
amplitude spectrum, smoothed over ``*_whiten_smooth`` × the band (default
10 %), inside the band of the method (MWCS and WCT bands; the filter band
for stretching).

*Why the result is not changed.* The operator is real and positive at
every frequency (zero phase): a delay or a dilation of the coda is kept
exactly; only the spectral shape is removed.

*Why it helps.*

* MWCS and WCT measure a phase in a short window (taper, wavelet). That
  window mixes neighbouring frequencies; with a peaked or sloped spectrum
  the mix is dominated by the energetic ones, and the phase read at
  frequency *f* belongs to another frequency: dt is underestimated (about
  20 % on synthetic CCFs peaked at 0.17 Hz with 12 s windows). A flat
  spectrum removes this.
* Stretching compares waveforms: a change of the noise spectrum changes
  the dominant period of the coda and looks like a dilation
  :footcite:p:`Zhan2013`. On synthetics, a spectral tilt with no velocity
  change gave ±1 % of spurious dv/v; ±0.01 % once whitened. On real
  correlations with a known dv/v added (:ref:`test data <test_data>`), the
  day-to-day error of stretching fell from 0.17 % to 0.01 %.

.. figure:: /.static/benchmarks/unit_08_spectral_change.png
   :width: 100%
   :alt: Spurious dv/v over 60 days without whitening (left), up to 0.58 % for
         stretching, and with whitening (right), near zero.

   No dv/v, but the noise spectrum tilts with a seasonal cycle over 60 days
   (Benchmark 08). Left: spurious dv/v without whitening, up to 0.579 % for
   stretching. Right: with ``*_whiten = Y``, 0.002 % for stretching, 0.045 % for
   WCT.

*Single-station pairs* (autocorrelations, cross-components): their
zero-lag peak is the source and instrument spectrum, not coda. It is muted
before whitening (lags shorter than ``mwcs_whiten_mute``, the stretching
lag start, or the earliest WCT lag start), otherwise it sets the spectrum
and, whitened, rings into the lag window.

*Limits.* Whitening removes spectral changes that affect the whole coda
alike; changes in the noise source distribution remain
:footcite:p:`Daskalakis2016`. Every frequency of the band gets the same
weight: keep the band where the correlations have signal. Cross-correlations
are often whitened already at the CC step (``whitening``); whitening the
stacks again keeps them flat after stacking and is needed for
autocorrelations, which are never whitened at the CC step.

*Low signal-to-noise.* Where the coda is below the noise, an MWCS window
holds a random delay of zero mean. If such windows pass
:confval:`mwcs_dtt.dtt_mincoh`, they pull the dt/t fit towards 0, most with
long lag windows, whose late windows have the largest weight. Before 2.0 the
coherence of pure noise was about 0.8 (smoothed over about one independent
frequency): dv/v was underestimated at low SNR (synthetic coda, true dv/v
0.3 %, 15–95 s lag window: 68 % recovered at SNR 1, 37 % at SNR 0.5; on real
one-day stacks, about 65 %). The defaults now measure the
coherence over 7 independent frequencies (:confval:`mwcs.mwcs_coh_smoothing`;
noise ≈ 0.4), the delay without unwrapping (:confval:`mwcs.mwcs_delay`) and
fit robustly (:confval:`mwcs_dtt.dtt_fit`): 94 % at SNR 1, 82 % at SNR 0.5
in the same test (:ref:`step_mwcs`). The gain is there when the lag window
reaches the noise level; with a lag window in good coda (the default 30 s)
the old and new settings give the same result. Stretching stays unbiased at
these SNRs. At very low SNR, stack longer.

.. footbibliography::


.. _concepts_reading_results:

Reading the results
===================

Read every output with :class:`~msnoise.results.MSNoiseResult` (one object per
lineage, ``get_*`` methods returning xarray objects): see
:ref:`msnoise_result`.

.. _test_data:

How the numbers in this documentation were obtained
===================================================

*Synthetics*: correlations from :mod:`msnoise.demo.synth` (band-limited
coda with an exponential decay, a known stretch, band-limited noise at a
given signal-to-noise ratio in the lag window), 60–480 realisations per
case.

*Real data* (the test data): two weeks of 1-day and 5-day stacks of five
stations in California (2019, 0.5–2 Hz, before a large earthquake), with a known
dv/v (a 0.3 % sine over the period) added to the stacks. The dv/v measured
with and without it gives the recovered fraction. This tests the
measurement, not the medium: stretching the whole correlation also
stretches what does not come from the medium.

The numbers hold for these tests; other data, bands or windows can give
other values. The synthetic tests are in the notebooks of the documentation.
'''
