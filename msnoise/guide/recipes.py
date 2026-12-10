# Documentation module: the text below is the page "How-to recipes" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _how_tos:

How-to recipes
==============

Compute only the power spectral densities
-----------------------------------------

A quick look at the noise content of the data:

.. code-block:: sh

    msnoise db init --tech 1 -y
    msnoise datasource set local --uri /path/to/archive --structure SDS
    msnoise utils import-stationxml /path/to/stationxml/*.xml   # responses are needed

    msnoise config set global.startdate 2019-01-01
    msnoise config set global.enddate 2019-02-01

    msnoise scan-archive --init
    msnoise new-jobs --init
    msnoise qc compute-psd
    msnoise qc compute-psd-rms

The PSD results are read with
:meth:`MSNoiseResult.get_psd <msnoise.results.MSNoiseResult.get_psd>`.


The shortest complete run
-------------------------

A quick first look at the data (see :doc:`getting_started` for the explained
version):

.. code-block:: sh

    msnoise db init --tech 1 -y
    msnoise datasource set local --uri /path/to/archive --structure SDS
    msnoise utils import-stationxml /path/to/stationxml/*.xml

    msnoise config set global.startdate 2019-01-01
    msnoise config set global.enddate 2019-02-01
    msnoise config set cc.overlap 0.5
    msnoise config set stack.mov_stack "(('1D','1D'),('5D','1D'),('10D','1D'))"
    msnoise config set filter.freqmin 0.1
    msnoise config set filter.freqmax 1.0

    msnoise scan-archive --init
    msnoise new-jobs --init

    # Option A: run all steps automatically (recommended)
    msnoise utils run-workflow

    # Option B: step by step (this order)
    msnoise cc preprocess
    msnoise cc compute-cc
    msnoise cc stack
    msnoise cc stack-refstack
    msnoise cc dtt compute-mwcs
    msnoise cc dtt compute-mwcs-dtt
    msnoise cc dtt dvv compute-mwcs-dtt-dvv
    msnoise cc dtt dvv plot mwcs-dvv


.. _run_workflow:

Run the whole workflow
----------------------

After creating jobs (``msnoise new-jobs``) or resetting steps, run all the
steps with one command:

.. code-block:: sh

    msnoise utils run-workflow              # run everything, 1 worker
    msnoise utils run-workflow -t 8         # 8 parallel workers per step
    msnoise utils run-workflow -t 8 --chunk-size 50   # + 50 pairs/day for CC/PSD
    msnoise utils run-workflow --from stack            # resume from stack onwards
    msnoise utils run-workflow --until mwcs_dtt        # stop after mwcs_dtt
    msnoise utils run-workflow --on-failure continue   # keep going if a step fails
    msnoise utils run-workflow --dry-run               # preview plan without running
    msnoise utils run-workflow --export-script run.sh  # write a portable shell script

The command reads the active steps from the database and sorts them so that
each step runs after the steps it depends on (the CC branch before the PSD
branch). Then it runs the worker of each category in turn. A summary lists
the failed steps. ``--export-script`` writes an executable ``.sh`` file, to
submit to an HPC scheduler or to share with colleagues.

In HPC mode (``global.hpc`` = Y), pass ``--hpc`` to insert
``msnoise new-jobs --after <category>`` calls automatically between steps:

.. code-block:: sh

    msnoise utils run-workflow --hpc -t 20

Large arrays (hundreds of stations, nodes)
------------------------------------------

The pairs grow as N²: 100 stations give 4 950 pairs, 1 000 give ~500 000.
In order of impact:

* Fewer pairs: :confval:`cc.max_distance` / :confval:`cc.min_distance` (km)
  or :confval:`cc.virtual_sources` (one-to-all), applied when the CC jobs
  are created.
* Linear daily stacks (:confval:`cc.stack_method` linear, ``cc_type`` CC,
  :confval:`cc.cc_normalisation` NO or POW, no ``keep_all``): the day's
  cross-spectra are summed, one inverse FFT per pair (automatic).
* ``--chunk-size`` (pair layout): a CC day is split into station tiles,
  so a worker reads and FFTs two blocks of stations, not the whole array.
* :confval:`cc.output_layout` = ``tile``: one file per tile of stations and
  day instead of one per pair and day.

Tile layout
~~~~~~~~~~~

.. code-block:: sh

    msnoise config set cc.output_layout tile
    msnoise config set cc.tile_blocks 16

Set it before the first CC run. Stations are hashed into
:confval:`cc.tile_blocks` blocks (B); a tile holds every pair between two
blocks: B(B+1)/2 tiles, each a CC batch of one day and one file per
component and filter::

    filter_N/_output/tiles/<daily|all>/<comp>/T<bi>_<bj>/<YYYY-MM-DD>__<part>.nc

* **Files**: 1 000 stations, B = 16: 136 files per day instead of 500 000.
* **Workers**: each file has a single writer (one tile per batch), so any
  number of workers or HPC nodes can run at once, without locks.
* **Crash safety**: a file is written to a temp file, then renamed; a killed
  worker leaves no partial file (its temp file is removed later). A re-run
  of some pairs writes a new part; the newest part holding a pair wins.
* **Stack and reference**: they claim one tile at a time and read each
  tile-day file once for all its pairs. Their outputs (and everything after)
  stay one file per pair. Results and plots read either layout.
* **Choosing B**: about N/B stations per block, N²/(2B²) pairs per tile.
  Each station is read and FFT'd in B batches per day: aim for about 50
  stations per block (B ≈ N/50; 16 for ~800 stations), more blocks only
  for less memory per worker or more parallel jobs. Use the tile layout
  with stored preprocessed days (:confval:`preprocess.preprocess_store` = Y).

  Synthetic 200 stations, 1 day, 20 Hz (19 900 pairs), CC step, same CCFs:

  ============================  ========  ===========  ========
  layout                        CPU       peak memory  files
  ============================  ========  ===========  ========
  pair, whole day               224 s     3.9 GB       19 900
  pair, ``--chunk-size 2500``   292 s     1.6 GB       19 900
  tile, B = 4 (50 st./block)    223 s     1.6 GB       10
  tile, B = 8 (25 st./block)    388 s     1.2 GB       36
  ============================  ========  ===========  ========

  With 100 stations at 5 Hz and B = 8 (12 stations per block) the CC step
  took twice the pair layout's time: blocks were too small.
* ``tile_blocks`` cannot change once tiles are written (the stations would
  be looked up in the wrong tiles): reset the CC step and remove the folder.

Large arrays from FDSN / EIDA
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A preprocess batch is one day of all the stations, fetched in one bulk
request: for 1 000 stations, tens of GB in memory, and more than servers
accept. Two ways:

* Download first, process locally: ``msnoise utils download`` writes the raw
  data to an SDS archive (ObsPy MassDownloader), then the project reads it
  like any local archive. Needs the disk space of the raw data.
* Fetch in the preprocess step, in chunks of stations, and keep only the
  preprocessed days (:confval:`preprocess.preprocess_store` = Y; at 20 Hz
  float32 about 7 MB per station and day):

  .. code-block:: sh

      msnoise -t 4 cc preprocess --chunk-size 50

  Each batch is 50 stations of a day; their channels are requested in parts
  of :confval:`global.fdsn_bulk_channels` (60). Keep the number of workers
  modest (a few per data centre): every worker sends its own requests.

With the tile layout, keep ``preprocess_store = Y``: with N, every station
is downloaded once per tile it is in (``tile_blocks`` times a day);
``msnoise config check`` warns about it.

Run MSNoise on many cores of an HPC cluster
-------------------------------------------

Less database traffic with the ``hpc`` parameter
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The workers read their parameters once, not at each call. This lets MSNoise
run on an HPC cluster with one remote MySQL database.

The parameter ``global.hpc`` tells MSNoise that it runs on such a cluster.
With ``hpc = Y``, the jobs of a step are marked Done when finished, but the
jobs of the next step are not created. This removes many SELECT, UPDATE and
INSERT queries: you create the next jobs with one command instead.

Commands and actions with ``hpc`` = N :

* ``msnoise new-jobs``: creates the preprocess (and PSD) jobs
* ``msnoise cc preprocess``: processes them and creates the CC jobs
* ``msnoise cc compute-cc``: processes the CC jobs and creates the STACK and
  REF jobs
* ``msnoise cc stack``: processes the STACK jobs
* ``msnoise cc stack-refstack``: computes the references (after the stacks)
  and creates the MWCS / stretching / wavelet jobs
* etc…

.. tip::

    With ``hpc = N``, :ref:`run_workflow` runs all the steps in order:
    ``msnoise utils run-workflow -t 16``.

Commands and actions with ``hpc`` = Y :

* ``msnoise new-jobs``: creates the preprocess (and PSD) jobs
* ``msnoise cc preprocess``, then ``msnoise new-jobs --after preprocess``:
  creates the CC jobs
* ``msnoise cc compute-cc``, then ``msnoise new-jobs --after cc``: creates
  the STACK + REF jobs
* ``msnoise cc stack``, then ``msnoise new-jobs --after stack``
* ``msnoise cc stack-refstack`` (after the stacks), then
  ``msnoise new-jobs --after refstack``: creates the MWCS / stretching /
  wavelet jobs
* ``msnoise cc dtt compute-mwcs``, then ``msnoise new-jobs --after mwcs``…
* … (or ``msnoise utils run-workflow --hpc``, or ``--export-script`` to get
  this sequence as a shell script for the scheduler)

Set up the HPC
~~~~~~~~~~~~~~

MSNoise does not use MPI or other parallel computing tools: it runs many
independent workers. You need a MySQL server that accepts hundreds or
thousands of connections. In our setup, the MySQL server runs on a computing
blade, and its ``my.cnf`` allows 1000 users or connections and listens on all
its IP addresses.

A simple setup (check with your system administrator) is to:

* install miniconda on your home directory and make miniconda's python
  executable your default python (I add the paths to .profile).
* Then install the requirements and finally MSNoise.
* As usual, create a project folder and ``msnoise db init`` there, choose MySQL
  and provide the hostname of the machine running the MySQL server.

The project is then ready. Run ``msnoise populate`` and
``msnoise scan-archive`` on an interactive node of the cluster. With the PBS
scheduler, this command

.. code-block:: sh

    qsub -I -l walltime=02:00:00 -l select=1:ncpus=16:mem=1g

requests an interactive node with 16 CPUs and 1 GB of RAM for 2 hours. Once
connected, check the Python version (or source ``.profile`` again). With 16
cores, run ``msnoise -t 16 scan-archive --init``.

Depending on the server, you may run ``msnoise admin`` on the login node and
open ``<hostname>:5000`` in your browser. Otherwise, set the parameters with
``msnoise config set <parameter> <value>`` and add frequency bands with
``msnoise config add-band FMIN FMAX``.

Then test the processing on an interactive node.

The jobs of one step are independent: for example, each CC job is one day.
You can therefore request an array of single cores. Such arrays are usually
easy to get on a cluster: most users request many connected cores, while
MSNoise runs on shared ones.

With PBS, the job file to compute the CCFs looks like this:

.. code-block:: sh

    #!/bin/bash
    #PBS -N MSNoise_PDF_CC
    #PBS -l walltime=01:00:00
    #PBS -l select=1:ncpus=1:mem=1g
    #PBS -l place=shared
    #PBS -J 1-400
    cd /scratch/user/myproject
    source /home/user/.profile
    msnoise cc compute-cc

This requests 400 cores with 1 GB of RAM each. The ``.profile`` file
contains:

.. code-block:: text

    # added by Miniconda3 installer
    export PATH="/home/user/miniconda3/bin:$PATH"
    export MPLBACKEND="Agg"

The last line matters: compute nodes usually have no display, and Matplotlib
fails if it expects one.

Submit the job with ``qsub qc.job``. The scheduler usually writes stdout and
stderr to files in the current folder: read them if jobs seem to fail.
Running ``msnoise info -j`` from the login or interactive node then shows the
Todo, In progress and Done jobs.

.. note:: This setup is simple, and it works. Suggestions from HPC experts
    are welcome.


Reprocess data
--------------

MSNoise processes what is new: changing a parameter does not recompute the
results already Done. Reset the step whose parameters changed, with the steps
after it (``-a``: also the Done jobs; ``-d``: every step after it), then run
the workflow:

.. code-block:: sh

    msnoise reset <step> -a -d
    msnoise utils run-workflow

``<step>`` is a category (``mwcs``: all ``mwcs_N``) or one step (``mwcs_2``).
The web Jobs page does the same ("Recompute", with "+ downstream").

What to reset after a change:

.. list-table::
   :header-rows: 1
   :widths: 45 25

   * - Changed
     - Reset
   * - ``preprocess.*``, ``cc.*``, a new filter (``config add-band``)
     - ``cc`` (a cc job computes all filters at once)
   * - ``filter.*`` (band, lags), ``stack.*`` (``mov_stack``, Wiener, …)
     - ``cc`` for the band and lags; ``stack`` for stacking only
   * - ``refstack.*`` (``ref_begin``/``ref_end``, …)
     - ``refstack``
   * - ``mwcs.*`` / ``stretching.*`` / ``wavelet.*``
     - ``mwcs`` / ``stretching`` / ``wavelet``
   * - ``mwcs_dtt.*`` / ``wavelet_dtt.*``
     - ``mwcs_dtt`` / ``wavelet_dtt``
   * - ``*_dvv.*``
     - ``mwcs_dtt_dvv`` / ``stretching_dvv`` / ``wavelet_dtt_dvv``

Always add ``-a -d``. ``msnoise config check`` tells you when parameters
disagree before you spend time recomputing.

New or modified data (cron mode)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``msnoise scan-archive --crondays 2`` flags new and modified files;
``msnoise new-jobs`` then puts their days back to Todo (also when they
were Done), and the workflow recomputes the CCs, stacks, references and dv/v
that depend on them:

.. code-block:: sh

    msnoise scan-archive --crondays 2
    msnoise new-jobs
    msnoise utils run-workflow

Recompute only some days
~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: sh

    msnoise reset cc --rule="day>='2019-01-01'"   # from a date
    msnoise reset cc --rule="day='2019-01-15'"    # one day

Failed or stuck jobs
~~~~~~~~~~~~~~~~~~~~

``msnoise info -j`` lists jobs per step and flag (T: Todo, I: In progress,
D: Done, F: Failed). After fixing the cause, ``msnoise reset <step>`` (without
``-a``) puts the Failed and In progress jobs back to Todo. Do this only when
no worker is running.


Define your own archive structure
---------------------------------

The file ``data_structure.py`` lists the known archive structures. To define
another one, write it in the ``custom.py`` file of the project folder.

.. seealso:: :doc:`workflow_000/002_populate`.


Use several archives in one project
-----------------------------------

Declare one data source per archive, and assign stations to them:

.. code-block:: sh

    msnoise datasource add archive2 --uri /path/to/archive2 --structure SDS
    msnoise datasource list
    msnoise scan-archive --init

Stations use the default data source (``local``) unless set otherwise:
``msnoise station set "XX.*" source=archive2``.


Copy or dump the MSNoise configuration
--------------------------------------

To export all tables of the current database, run

.. code-block:: sh

    msnoise db dump

This creates one CSV file per table of the database.

Then, in another place, create a new MSNoise project and import the tables
one by one:

.. code-block:: sh

    msnoise db init
    msnoise db import config --force
    msnoise db import stations --force
    msnoise db import data_availability --force
    msnoise db import jobs --force


Check if my response file works
-------------------------------

MSNoise can use a response file that ObsPy reads and that contains the
response information. Check it in a Python shell:

.. code-block:: python

    from obspy.core import UTCDateTime, read_inventory, read
    st = read("/path/to/a/file/for/station/XX.BBB")
    inv = read_inventory("/path/to/the/response/for/station/XX.BBB")
    print(inv)
    response = inv.get_response(st[0].id, st[0].stats.starttime)
    print(response)


If ``global.response_path`` points to the response files, you can also use
the MSNoise API:

.. code-block:: python

    from msnoise.api import connect, preload_instrument_responses
    st = read("/path/to/a/file/for/station/XX.BBB")
    db = connect()
    inv = preload_instrument_responses(db, return_format="inventory")
    response = inv.get_response(st[0].id, st[0].stats.starttime)
    print(response)

.. _testing:

Testing the dependencies
------------------------

``msnoise utils bugreport`` checks that the required packages are installed
and prints their versions, with system information:

.. code-block:: sh

    msnoise utils bugreport -s -m     # system + modules
    msnoise utils bugreport -a        # everything, incl. environment variables

Paste its output when you report an issue.

.. _recipe_onebit:

One-bit or RAMN normalisation
-----------------------------

MSNoise normalises in time at two stages: ``cc.time_norm_before_whiten``
on the pre-processed broadband trace, once for all the filters (default:
clip at 3σ), and ``cc.time_norm_after_whiten`` per filter, after the
whitening or the band-pass (default: RAMN, ``-2``). Both take ``-1``
(one-bit), ``-2`` (RAMN), ``k > 0`` (clip at k σ) or 0. If the microseism
dominates the record and the filter is above it (e.g. 1–5 Hz), one-bit on
the broadband trace keeps the sign of the microseism, not of the signal of
the band. Keep the clip before and put one-bit after, if one-bit is
wanted:

.. code-block:: sh

    msnoise config set cc.time_norm_before_whiten 3
    msnoise config set cc.time_norm_after_whiten -1

On synthetics (1–5 Hz signal, microseism 3, 10 and 30 times stronger), the
stacked SNR with one-bit on the broadband trace was 2, 7 and 24 times
lower; with one-bit after the whitening it was as good as with one-bit
after a band-pass. RAMN lost 1.1–1.2 times, clipping at 3σ (the default)
nothing. On the Axial Seamount OBS records (1–2 Hz), MWCS measured 749
of 750 days with one-bit after the whitening, 396 with one-bit on the
broadband trace. For RAMN, ``ramn_window`` then follows the band
(:ref:`recipe_band`); ``ramn_eqfilt`` applies to the broadband stage only.
One-bit on the broadband trace also *rings*: it copies the microseism
into the band above it as harmonics (3f₀, 5f₀, …), at the microseism's
lags. For station pairs far apart this is small; for autocorrelations,
same-station cross-components and close stations it dominates the first
seconds of the CCF, and these CCFs look *more* stable from day to day
while their dv/v is that of the microseism. One-bit after the band-pass
removes it (autocorrelations are not whitened: their "after" stage
follows the band-pass). The same holds for one-bit after a band-pass that
still holds the microseism (e.g. 0.1–2 Hz) when the filter is above it.

The clip before the whitening still matters with one-bit after it: the
whitening is a long filter in time, and spreads a spike or an earthquake
over its window, where the later one-bit no longer sees it as an outlier.

``msnoise config check`` flags these cases (``cc.normalisation_band``,
``cc.normalisation_single``, ``cc.time_norm_low``, ``cc.time_norm_twice``,
``cc.pcc_band``). The
effect, in time and frequency, on synthetics and on Ridgecrest records:
:doc:`notebooks/nb_tutorial_preprocessing`; the ringing, its theory and its
effect on dv/v: :doc:`notebooks/nb_tutorial_onebit`.

.. _recipe_band:

Work in another frequency band
------------------------------

The defaults are set for 0.1–1 Hz (microseism) at 20 Hz. The parameters in
seconds do not follow the band: change them with it. Starting points
(check them on your CCFs and with the benchmark notebooks):

.. list-table::
   :header-rows: 1

   * - band (Hz)
     - ``cc_sampling_rate`` / ``preprocess_lowpass`` (Hz)
     - ``mwcs_wlen`` / ``mwcs_step`` (s)
     - ``dtt_ac_minlag`` (s)
     - ``dtt_width``, ``stretching_width`` (s)
     - ``ramn_window`` (s)
   * - 0.02–0.2
     - 5 / 1.5
     - 60 / 10
     - 25
     - 200
     - 12–25
   * - 0.1–1 (defaults)
     - 20 / 8
     - 12 / 2
     - 5
     - 30
     - 2.5–5
   * - 0.5–2
     - 20 / 8
     - 6 / 1
     - 4
     - 30
     - 0.5–1
   * - 1–4
     - 20 / 8
     - 4 / 0.7
     - 2
     - 20
     - 0.25–0.5
   * - 2–8
     - 40 / 15
     - 3 / 0.5
     - 1
     - 15
     - 0.1–0.25

Rules behind the table:

- sampling rate ≥ 2.5 × ``freqmax``, ``preprocess_lowpass`` between
  ``freqmax`` and the Nyquist frequency;
- ``mwcs_wlen`` ≥ 1 period of ``mwcs.freqmin`` (3 is safer), ``mwcs_step``
  ≈ ``mwcs_wlen`` / 6;
- lag window: after the direct wave (``dtt_lag = dynamic`` starts at
  distance / ``dtt_v``; at the default 1 km/s that is already after the
  surface waves, so ``dtt_minlag`` = 0; autocorrelations start at
  ``dtt_ac_minlag``), as long as the coda is above the noise
  (``msnoise cc plot interferogram``), at least 3 periods of ``freqmin`` and
  3 MWCS windows;
- ``ramn_window`` ≈ a quarter of the longest period (Bensen et al., 2007),
  which ``ramn_window = 0`` (auto) uses for each filter band;
- ``maxlag`` ≥ the end of the lag window, ``corr_duration`` ≥ 2 ×
  ``maxlag``.

What follows the band without change: the WCT (grid ``wct_vpo`` per octave, smoothing in
octaves and wavelet scales; only its minimum lag window,
``wct_codacycles``, is in periods),
``dtt_maxerr_cycles``, ``dtt_maxdtt`` / ``stretching_max`` (fractions), the
whitening tapers (fractions of the band) and all error estimates.
``msnoise config check`` flags the parameters that do not fit the band.

.. _recipe_large_earthquake:

dv/v across a large earthquake
------------------------------

Example: Ridgecrest 2019 (M6.4 on July 4, M7.1 on July 6), 5 CI stations
10–50 km from the rupture, 0.5–2 Hz, June to October 2019.

**The aftershocks replace the noise source.** After the M7.1 the daily CCFs
no longer look like the pre-event reference, in every lag window (direct
waves included): correlation 0.6–0.8 before, about 0 after. They are stable
from day to day, with new arrivals: the CCFs of the aftershock wavefield.

.. figure:: /.static/howto/rc_daily_ccfs.png
   :width: 90%

   Daily CCFs of two pairs. One-bit normalisation after the band-pass
   lifts the match with the pre-event reference from about 0 to 0.1–0.3,
   not more. Stacking methods (pws, tfpws, median, window selection) do
   not change it.

- With the pre-event reference, MSNoise returns NaN for most of these days
  (quality gates of MWCS and stretching, phase-consistency test of the
  WCT): the CCFs are not a stretched version of the reference.
- The clustering example (:doc:`notebooks/nb_clustering_ridgecrest`) shows
  the switch from the noise cluster to aftershock clusters, window by
  window.

**A reference after the event.** dv/v within the aftershock period is
measurable against a reference taken in that period (here 07-09 → 07-20,
``refstack.ref_begin`` / ``ref_end``). All methods and normalisations then
agree:

.. figure:: /.static/howto/rc_post_event_dvv.png
   :width: 100%

   Network dv/v (median of 10 pairs) against a post-event reference: 5-day
   stacks (solid) and 1-day stacks (dotted), with the default
   normalisation, one-bit and RAMN.

**Two references, "back in time".** A second reference late after the event
(here October) is set in a second ``refstack`` config set, each with its own
dv/v steps (:ref:`workflow_configsets`):

.. code-block:: yaml

    refstack_1: {after: filter_1, ref_begin: '2019-06-20', ref_end: '2019-07-03'}
    refstack_2: {after: filter_1, ref_begin: '2019-10-01', ref_end: '2019-10-31'}
    wavelet_2: {after: refstack_2}
    wavelet_dtt_2: {after: wavelet_2}
    wavelet_dtt_dvv_2: {after: wavelet_dtt_2}

.. figure:: /.static/howto/rc_two_references.png
   :width: 90%

   Top: similarity of the 5-day stacks with each reference. Bottom: WCT
   dv/v against each reference, and stretching against the late one.

- Against the late reference, the WCT dv/v drops by 0.7 % after the M7.1
  and recovers over about a month. Stretching gives a similar trend where
  its quality gates pass (from mid-August), with a larger amplitude and a
  jump in late September (not in the WCT): check such features pair by
  pair.
- The two WCT curves differ by about 0.45 % at every date: the pre-event
  medium was faster than in October. Against the pre-event reference only
  1–4 of the 10 pairs pass the WCT phase test after the M7.1 (3–10 against
  the October one): read ``n_pairs`` in the dv/v files with the curve.
- Those WCT values are not false alarms: with the reference of another pair
  (no shared signal) the phase test passes 4 % of the pair-days, as
  expected from :confval:`wavelet_dtt.wct_pmax`. They come from the low end
  of the band: after the M7.1, 35 % of the frequency bins pass at 0.5–0.9 Hz,
  16 % at 2 Hz. The low frequencies keep more of the noise wavefield; a lower
  band, or the WCT per frequency (``msnoise cc dtt dvv plot wavelet-dvv -v
  heatmap``), sees more. All three methods give 0.25–0.5 %
  between the two references.
- Even in October the stacks correlate with the pre-event reference at only
  0.1–0.15 (0.6 with the October one): the wavefield has not returned to its
  pre-event state. Compare the two references
  (``msnoise cc plot interferogram``) before trusting the offset.

Config-set recipes
------------------

Two filter frequency bands
~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: sh

    msnoise config add-band 1.0 5.0
    msnoise reset cc -a -d && msnoise utils run-workflow

    msnoise config remove-band 2          # delete it again (filter_2 and its own steps)

Two MWCS window lengths
~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: sh

    msnoise config copy-set mwcs 1 mwcs 3    # mwcs_3, next to mwcs_1
    msnoise config set mwcs.3.mwcs_wlen 20
    msnoise reset refstack -a -d && msnoise utils run-workflow

Multiple moving stack windows
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

All moving stacks are set in one ``stack`` config set, as a tuple of tuples.
No other config set is needed:

.. code-block:: sh

    msnoise config set stack.mov_stack "(('1D','1D'),('7D','1D'),('30D','1D'))"

Checking the workflow graph
~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: sh

    msnoise admin   # opens the web interface at http://localhost:5000
    # then Workflow, Steps / Links

or from Python:

.. code-block:: python

    from msnoise.plugins import connect, get_workflow_steps, get_workflow_chains
    db = connect()
    for step in get_workflow_steps(db):
        print(step.step_name, step.category, step.set_number)
    print(get_workflow_chains())   # all categories and links, with plugins
'''
