# Documentation module: the text below is the page "MSNoise 2 workflow concepts" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _workflow_concepts:

***************************
MSNoise 2 workflow concepts
***************************

This page explains the four ideas behind an MSNoise project: config sets,
workflow steps, lineages and jobs. The rest of the documentation uses them
everywhere. You do not need them for a first project
(:doc:`getting_started`); come back when you add a band or a method.
Link scopes, parameter rules and the plugin API are in :doc:`advanced`.

.. include:: workflow_graphs.hrst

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

Some parameters only matter for some values of another one (``pws_power``
only with ``stack_method`` = pws): the parameter reference says "Used when …"
and ``msnoise config check --all`` lists changed values that have no effect
(rules: :ref:`advanced_depends`).

Example: two filter bands
-------------------------

A frequency band is more than a filter: the MWCS and wavelet sets after it
have their own band, empty by default so that they follow the filter.
``add-band`` copies the filter and every step after it, sets the new band on
the filter (and on the copies whose band was set by hand) and links them as
a new branch:

.. code-block:: sh

    msnoise config add-band 1.0 5.0          # filter_2, mwcs_2, wavelet_2, …
    msnoise config check

Both bands share the preprocessed data and the cross-correlation step (a cc
job computes all filters at once). They give separate stacked CCFs, MWCS
results and dv/v curves, written to separate folders under ``OUTPUT/``. The web
interface does the same from its Workflow page ("Add a frequency band").

:doc:`/workflow_000/005_configsets` walks through it on a real project: a
second band, a second MWCS set, the jobs to reset, and a whole project in one
YAML file.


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
   :caption: The default workflow (opt-in steps, amplitude and
             spectroscopy, are not shown). Dashed boxes are pass-through steps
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


.. _concepts_lineages:

Lineages
========

A *lineage* is the path from the first step of the graph to the current
step. It is stored as step names separated by ``/``:

.. code-block:: text

    preprocess_1/cc_1/filter_1/refstack_1                  # the reference itself
    preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1   # mwcs: both parents

The reference is computed once per filter, so its own files sit next to
``stack_1`` (first line). The steps after it need both the moving stacks and
the reference, so their lineage holds both (second line).

Every job has a lineage ID that points to this string. The lineage has two
uses:

1. Output path: the lineage becomes the folder tree under ``OUTPUT/``. For
   example, the MWCS results of the ``filter_1`` branch are written to::

       OUTPUT/preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1/_output/

   and, when ``stack_1`` is also linked after ``filter_2``, the same step on
   that branch writes to::

       OUTPUT/preprocess_1/cc_1/filter_2/stack_1/refstack_1/mwcs_1/_output/

   (``msnoise config add-band`` instead copies the whole branch, so its
   outputs land under ``filter_2/stack_2/…``; see :doc:`/workflow_000/005_configsets`.)
   Two branches therefore never overwrite each other.

2. Parameters: a worker reads the parameters of every step in its lineage,
   in one ``MSNoiseParams`` object. ``params.mwcs.freqmin`` is therefore the
   value of the config set of this branch.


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

Running
-------

``msnoise utils run-workflow`` runs every step in order (``-t N`` workers,
``--dry-run``, ``--export-script``) in HPC mode: its workers do not create
the next jobs and ``msnoise new-jobs --after X`` runs once between steps.
:confval:`global.hpc` = ``Y`` does the same for workers started by hand. All options:
:ref:`run_workflow`.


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
start at ``*_ac_minlag`` (5 s at 0.1 Hz, 1 s at 2 Hz by default) in both modes. MWCS uses the windows lying entirely in that range; WCT
starts each frequency one period later, so that its wavelet lies in the
coda.

**Sample grid.** Preprocessed traces have their samples on whole multiples
of ``1/cc_sampling_rate`` (since 1970-01-01), so the samples of all stations
are simultaneous.



.. _concepts_reading_results:

Reading the results
===================

Read every output with :class:`~msnoise.results.MSNoiseResult` (one object per
lineage, ``get_*`` methods returning xarray objects): see
:ref:`msnoise_result`. Whitening the stacks before dv/v (``*_whiten``) is
explained in :ref:`whitening_dvv`.

'''
