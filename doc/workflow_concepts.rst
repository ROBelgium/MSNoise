.. include:: configs.hrst

.. _workflow_concepts:

*******************************
Workflow Concepts (MSNoise 2.x)
*******************************

MSNoise 2.x introduced a fundamentally different architecture from 1.x.
This page explains the key concepts — **config sets**, **workflow steps**,
**lineages**, and **jobs** — that underpin everything else.

.. contents::
    :local:
    :depth: 2


.. _concepts_configsets:

Config Sets
===========

A *config set* is a named collection of parameters for one processing category.
Every category (``cc``, ``mwcs``, ``filter``, ``stack``, …) can have **one or more**
config sets, numbered starting at 1.

You can think of a config set as "one specific parameterisation of one processing step".

Creating and inspecting config sets
------------------------------------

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
    msnoise config check              # validate the whole project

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

Practical example: two filter bands
-------------------------------------

A frequency band is more than a filter: the MWCS and wavelet sets after it
have their own band too. ``add-band`` copies the filter **and every step after
it**, sets the new band on the copies and wires them as a new branch:

.. code-block:: sh

    msnoise config add-band 1.0 5.0          # filter_2, mwcs_2, wavelet_2, …
    msnoise config check

Both bands share the preprocessed data and the CC computation (CC jobs compute
all filters at once), but produce independent stacked CCFs, MWCS results and
dv/v curves, written to separate folders under ``OUTPUT/``. The web
interface does the same from its Workflow page ("Add a frequency band").


.. _concepts_steps_links:

Workflow Steps and Links
=========================

Every config set becomes a **WorkflowStep** in the database (table
``WorkflowStep``).  Steps are then wired together by **WorkflowLinks**
(table ``WorkflowLink``), which form the processing DAG.

The topology follows the canonical order:

.. code-block:: text

    global_1
    ├── preprocess_1 → cc_1 → filter_1 ─┬─ stack_1 ┄┄ paired with ┄┄┐
    │                                   └─ refstack_1 ──────────────┴─→ mwcs_1       → mwcs_dtt_1    → mwcs_dtt_dvv_1
    │                                                                   stretching_1 → stretching_dvv_1
    │                                                                   wavelet_1    → wavelet_dtt_1 → wavelet_dtt_dvv_1
    └── psd_1 → psd_rms_1

``stack_N`` and ``refstack_M`` are both computed from the daily CCFs of the
filter: the reference is built **once** per filter and shared. The
``stack_N → refstack_M`` link is a *pairing*: it says "compare the moving
stacks of stack_N with the reference of refstack_M". The dv/v steps then
work on that pair, and their results are stored under
``…/filter_1/stack_1/refstack_1/mwcs_1/…``.

Lineages and link scopes
------------------------

A **lineage** is one path through the graph, e.g.
``preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1/mwcs_dtt_1``. Results
are stored per lineage, so branches never overwrite each other.

By default every link is used by every lineage that reaches it, so the number
of results is the product of the branches: 2 stacks × 2 ``mwcs_dtt`` sets
give 4 dv/v. When only some combinations make sense, give the link a
**scope**: it is then used only by lineages that go through one of the scope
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

Steps are created automatically from config sets.  The admin web UI
(``msnoise admin``) lets you view and edit the workflow graph.

Pass-through categories
------------------------

Some categories (``filter``, ``global``) are *pass-through* nodes: they have
no worker script and no jobs.  They exist purely as parameter namespaces.
``propagate_downstream`` recurses through them transparently.


.. _concepts_lineages:

Lineages
=========

A *lineage* encodes the full path from the root of the DAG to the current step.
It is stored as a ``/``-separated string of step names:

.. code-block:: text

    preprocess_1/cc_1/filter_1/refstack_1          ← refstack (sibling of stack)
    preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1   ← mwcs encodes both parents

Every job carries a lineage ID that resolves to this string.  The lineage
serves two purposes:

1. **Output path**: the lineage string becomes the folder hierarchy under
   ``OUTPUT/``.  For example, MWCS results for the ``filter_1`` branch land at::

       OUTPUT/preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1/_output/

   while the same step on the ``filter_2`` branch lands at::

       OUTPUT/preprocess_1/cc_1/filter_2/stack_1/refstack_1/mwcs_1/_output/

   This means two config set branches never overwrite each other.

2. **Parameter resolution**: when a worker loads its parameters, it reads the
   config for every step in its lineage, building a layered ``MSNoiseParams``
   object.  ``params.mwcs.freqmin`` therefore always refers to the *correct*
   config set for this particular branch.

Reading lineages
-----------------

.. code-block:: python

    from msnoise.plugins import connect, get_next_lineage_batch

    db = connect()
    batch = get_next_lineage_batch(db, "mwcs", group_by="pair_lineage")
    print(batch["lineage_str"])        # e.g. "preprocess_1/.../mwcs_1"
    print(batch["lineage_names"])      # ["preprocess_1", "cc_1", ..., "mwcs_1"]
    print(batch["params"].mwcs.freqmin)   # correct for this branch


.. _concepts_jobs:

Jobs
=====

A *job* is one unit of work: ``(day, pair, step, lineage)``.  Jobs are stored
in the ``Job`` table with a flag:

.. list-table::
   :header-rows: 1
   :widths: 10 90

   * - Flag
     - Meaning
   * - ``T``
     - **T**\odo — ready to be claimed by a worker
   * - ``I``
     - **I**\n progress — claimed atomically by one worker
   * - ``D``
     - **D**\one — completed successfully
   * - ``F``
     - **F**\ailed — worker raised an exception

Job lifecycle
--------------

.. code-block:: text

    msnoise new_jobs          →  creates T jobs for preprocess and psd
    worker claims job         →  T → I   (atomic, safe for parallel workers)
    worker finishes           →  I → D
    propagate_downstream      →  creates T jobs for the next step(s)
    worker raises exception   →  I → F

    msnoise reset cc_1        →  resets I/F jobs back to T  (step name)
    msnoise reset cc          →  resets all cc_N steps      (category name)
    msnoise reset cc_1 --all  →  resets ALL cc_1 jobs to T (including D)
    msnoise reset cc -a -d    →  resets cc_1 + all downstream steps

Run the full pipeline
~~~~~~~~~~~~~~~~~~~~~~

After seeding jobs, run every step in dependency order with one command:

.. code-block:: sh

    msnoise utils run_workflow              # sequential, 1 worker
    msnoise utils run_workflow -t 8         # 8 parallel workers per step
    msnoise utils run_workflow --dry-run    # preview without executing
    msnoise utils run_workflow --export-script run.sh   # write a shell script

See :ref:`run_workflow` in the how-to guide for the full option reference.

HPC mode
---------

When ``global.hpc`` is ``Y``, ``propagate_downstream`` is **not** called
inline by workers.  Instead, the operator runs ``msnoise new_jobs --after X``
manually between steps to trigger downstream job creation.
``msnoise utils run_workflow --hpc`` handles this automatically.


.. _concepts_output_paths:

Output Paths
=============

All output files follow a predictable hierarchy::

    OUTPUT / lineage_names_upstream / step_name / _output / mov_stack / component / pair.nc

where ``lineage_names_upstream`` is the lineage *excluding* the current step.

Examples:

.. code-block:: text

    OUTPUT/preprocess_1/cc_1/filter_1/_output/all/ZZ/YA.UV05.00_YA.UV06.00/2024-01-01.nc
    OUTPUT/preprocess_1/cc_1/filter_1/stack_1/_output/1D_1D/ZZ/YA.UV05.00_YA.UV06.00.nc
    OUTPUT/preprocess_1/cc_1/filter_1/refstack_1/_output/REF/ZZ/YA.UV05.00_YA.UV06.00.nc   ← refstack folder (no stack_N prefix)
    OUTPUT/preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1/_output/1D_1D/ZZ/YA.UV05.00_YA.UV06.00.nc   ← mwcs encodes both
    OUTPUT/psd_1/_output/daily/YA.UV05.00.HHZ/2024-01-01.nc
    OUTPUT/psd_1/psd_rms_1/_output/YA.UV05.00.HHZ.nc


.. _concepts_time_labels:

Time labels and lag windows
===========================

**CC windows.** Each day is cut into windows of exactly ``corr_duration``
seconds of samples (``overlap`` sets the step). A window is labelled by its
nominal **end** (start + ``corr_duration``) and stored in the file of the
day it starts in: the last window of 2024-01-01 is labelled
2024-01-02 00:00.

**Moving stacks** ``(rolling, step)`` are labelled at the **end** of their
window, on a fixed grid (multiples of ``step`` since 1970-01-01): the stack
labelled ``L`` holds the CC windows ending in ``(L - rolling, L]``. The
daily stack of 2024-01-01 is labelled 2024-01-02 00:00; the ``('2h','1h')``
stack labelled 06:00 holds the data of 04:00–06:00. MWCS, stretching, WCT
and dv/v keep these labels. A job for day ``d`` recomputes every label whose
window contains part of ``d`` (``d < L < d + 1 day + rolling``).

**PSD and RMS** keep ObsPy's PPSD convention: a time is the **start** of
its PSD window.

**Lag axis.** ``2 · round(maxlag · cc_sampling_rate) + 1`` lags, spaced
``1/cc_sampling_rate``, zero lag in the middle.

**Lag windows** (MWCS dt/t, stretching, WCT) keep
``start ≤ |lag| ≤ start + width`` on both sides (or one side with
``*_sides``). ``start`` is ``*_minlag`` (``*_lag = static``) or, by
default, ``*_minlag`` after the direct wave: interstation distance /
``*_v`` + ``*_minlag`` (``dynamic``; autocorrelations start at
``*_minlag``). MWCS uses the windows lying entirely in that range; WCT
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
  correlations (Ridgecrest 2019, a known dv/v injected), the day-to-day
  error of stretching fell from 0.17 % to 0.01 %.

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

*Low signal-to-noise.* MWCS underestimates dv/v when the moving stacks are
noisy: noise uncorrelated with the REF adds its own random delay to the
phase slope of each window, and the estimate is pulled towards 0 (synthetic
coda, true dv/v 0.3 %: exact down to SNR 3, 97 % at SNR 1.5, 81 % at SNR 1,
57 % at SNR 0.7; on real one-day stacks at Ridgecrest, about 65 %).
Stretching stays unbiased at all these SNRs, WCT within about 10 %.
With MWCS, use moving stacks long enough for a high coherence, or a
higher ``dtt_mincoh`` (0.8 instead of 0.65: 88 % instead of 81 % at SNR 1).

.. footbibliography::


.. _concepts_reading_results:

Reading Results: MSNoiseResult
==============================

Once the pipeline has run you do not need to know the on-disk path layout or
call low-level ``core.io`` functions.  The recommended interface is
:class:`MSNoiseResult <msnoise.results.MSNoiseResult>`, a single object that:

* knows which lineage branch it covers;
* exposes **only** the ``get_*`` methods valid for that branch (invalid ones
  raise ``AttributeError`` and are hidden from tab-completion);
* returns :mod:`xarray` Dataset or DataArray objects that you can slice,
  plot, or convert to pandas with one call.

.. code-block:: python

    from msnoise.results import MSNoiseResult
    from msnoise.core.db import connect

    db = connect()

    # Stacked CCFs
    r = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1, stack=1)
    da = r.get_ccf("BE.UCC.00:BE.MEM.00", "ZZ", ("1D", "1D"))

    # Raw (pre-stack) CC outputs — only cc in lineage needed
    r_cc = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1)
    da = r_cc.get_ccf_raw("BE.UCC.00:BE.MEM.00", "ZZ",
                           date="2023-01-01", kind="all")

    # dv/v via MWCS
    r_dvv = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1,
                                   stack=1, refstack=1,
                                   mwcs=1, mwcs_dtt=1, mwcs_dtt_dvv=1)
    ds = r_dvv.get_dvv(pair_type="CC", components="ZZ", mov_stack=("1D", "1D"))

    # PSDs
    r_psd = MSNoiseResult.from_ids(db, psd=1, psd_rms=1)
    ds = r_psd.get_psd("BE.UCC..HHZ", day="2023-01-01")

Every workflow step page links back to the full guide.

.. seealso::

   :ref:`msnoise_result` — full ``MSNoiseResult`` guide with all methods,
   the ``kind="all"``/``"daily"`` CC output modes, branch navigation, and
   dv/v export with provenance.


Common recipes
==============

Two filter frequency bands
--------------------------

.. code-block:: sh

    msnoise config add-band 1.0 5.0
    msnoise reset cc -a -d && msnoise utils run_workflow

    msnoise config remove-band 2          # delete it again (filter_2 and its own steps)

Two MWCS window lengths
-----------------------

.. code-block:: sh

    msnoise config copy-set mwcs 1 mwcs 3    # mwcs_3, next to mwcs_1
    msnoise config set mwcs.3.mwcs_wlen 20
    msnoise reset refstack -a -d && msnoise utils run_workflow

Multiple moving stack windows
------------------------------

Moving stacks are configured within a single ``stack`` config set as a
tuple-of-tuples.  No additional config set is needed:

.. code-block:: sh

    msnoise config set stack.mov_stack "(('1D','1D'),('7D','1D'),('30D','1D'))"

Checking the workflow graph
----------------------------

.. code-block:: sh

    msnoise admin   # opens the web UI at http://localhost:5000
    # → Workflow → Steps / Links

or from Python:

.. code-block:: python

    from msnoise.plugins import connect, get_workflow_steps, get_workflow_chains
    db = connect()
    for step in get_workflow_steps(db):
        print(step.step_name, step.category, step.set_number)
    print(get_workflow_chains())   # full topology (plugin-aware)
