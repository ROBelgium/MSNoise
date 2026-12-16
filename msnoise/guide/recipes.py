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
    msnoise stats compute-psd
    msnoise stats compute-psd-rms

The PSD results are read with
:meth:`MSNoiseResult.get_psd <msnoise.results.MSNoiseResult.get_psd>`.


.. _recipe_volcano_amplitude:

Follow a volcano: RSAM, DSAR, SARA and noise classes
----------------------------------------------------

Band envelopes and amplitude statistics of the raw data, next to (or without)
the dv/v workflow:

.. code-block:: sh

    msnoise config create-set amplitude               # opt-in step amplitude_1
    msnoise config set amplitude.amp_components Z
    msnoise config set amplitude.amp_remove_response Y      # m/s
    msnoise config set amplitude.amp_envelope_integrate Y   # displacement (DSAR)
    msnoise utils create-jobs amplitude --date-range 2019-01-01 2019-12-31
    msnoise stats compute-amplitude

Then in Python:

.. code-block:: python

    from msnoise.results import MSNoiseResult
    r = MSNoiseResult.from_ids(db, amplitude=1)
    rsam = r.get_rsam("NZ.WIZ.10.HHZ", "1-5", window="10min")
    dsar = r.get_dsar("NZ.WIZ.10.HHZ", "4.5-8", "8-16").resample(times="1D").median()
    sara = r.get_sara_ratio("NZ.WIZ.10.HHZ", "NZ.WSRZ.10.HHZ", "5-15", window="10min")
    classes = r.get_noise_class_counts("NZ.WIZ.10.HHZ")    # fraction per class and day

Details: :mod:`msnoise.s22_amplitude_compute`.

The shortest complete run
-------------------------

:doc:`getting_started` gives the commands, from ``db init`` to the dv/v
plot; :ref:`run_workflow` runs all the steps.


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

run-workflow runs in HPC mode, whatever ``global.hpc`` says: the workers do
not create the jobs of the next step, and ``msnoise new-jobs --after
<category>`` runs once between steps, only for the steps that finished jobs.
``--no-hpc``: each batch creates the next jobs as it ends.

.. code-block:: sh

    msnoise utils run-workflow -t 20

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
run on an HPC cluster with one remote database server (PostgreSQL, e.g. through
MSNoiseDB, or MySQL).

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
* ``msnoise cc refstack``: computes the references (after the stacks)
  and creates the MWCS / stretching / wavelet jobs
* etc…

.. tip::

    :ref:`run_workflow` runs all the steps in order in either case
    (``msnoise utils run-workflow -t 16``): it always works as with
    ``hpc = Y`` and runs ``msnoise new-jobs --after <step>`` between steps.

Commands and actions with ``hpc`` = Y :

* ``msnoise new-jobs``: creates the preprocess (and PSD) jobs
* ``msnoise cc preprocess``, then ``msnoise new-jobs --after preprocess``:
  creates the CC jobs
* ``msnoise cc compute-cc``, then ``msnoise new-jobs --after cc``: creates
  the STACK + REF jobs
* ``msnoise cc stack``, then ``msnoise new-jobs --after stack``
* ``msnoise cc refstack`` (after the stacks), then
  ``msnoise new-jobs --after refstack``: creates the MWCS / stretching /
  wavelet jobs
* ``msnoise cc dtt compute-mwcs``, then ``msnoise new-jobs --after mwcs``…
* … (or ``msnoise utils run-workflow``, or ``--export-script`` to get
  this sequence as a shell script for the scheduler)

Set up the HPC
~~~~~~~~~~~~~~

MSNoise does not use MPI or other parallel computing tools: it runs many
independent workers. You need a database server that accepts hundreds or
thousands of connections, reachable from the compute nodes: PostgreSQL
(MSNoiseDB, see :doc:`installation`, sets one up in a folder you own) or
MySQL. Run it on a node that stays up for the whole processing (a login or
service node, or a computing blade), allow about 1000 connections
(``max_connections``) and let it listen on the cluster network.

A simple setup (check with your system administrator) is to:

* install miniconda on your home directory and make miniconda's python
  executable your default python (I add the paths to .profile).
* Then install the requirements and finally MSNoise.
* As usual, create a project folder and ``msnoise db init`` there, choose
  PostgreSQL (or MySQL) and give the hostname of the machine running the
  database server.

The project is then ready. Import the stations
(``msnoise utils import-stationxml``, see :doc:`getting_started`) and run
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

Submit the job with ``qsub cc.job``. The scheduler usually writes stdout and
stderr to files in the current folder: read them if jobs seem to fail.
Running ``msnoise info -j`` from the login or interactive node then shows the
Todo, In progress and Done jobs.

.. note:: This setup is simple, and it works. Suggestions from HPC experts
    are welcome.


.. _reprocess_data:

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
The web Jobs page does the same ("Recompute", with "+ downstream"). To add a
band, a reference or a second set of a method to a finished project, see
:doc:`/workflow_000/005_configsets`.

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

Time normalisation runs at two stages: ``cc.time_norm_before_whiten``
(broadband, default clip at 3σ) and ``cc.time_norm_after_whiten`` (per
filter, default RAMN). For one-bit, keep the clip before and put one-bit
after:

.. code-block:: sh

    msnoise config set cc.time_norm_before_whiten 3
    msnoise config set cc.time_norm_after_whiten -1

One-bit on the broadband trace keeps the sign of the microseism and rings
into the band above it. Why, with synthetics and real data:
:mod:`~msnoise.s03_compute_no_rotation`,
:doc:`notebooks/nb_tutorial_preprocessing` and
:doc:`notebooks/nb_tutorial_onebit`. ``msnoise config check`` flags these
cases.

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

Worked example: :doc:`notebooks/nb_case_large_earthquake` (Ridgecrest 2019,
M6.4 and M7.1, 0.5–2 Hz).

- **The aftershocks replace the noise source.** After a large event the
  daily CCFs may no longer look like the pre-event reference, in every lag
  window: at Ridgecrest the correlation drops from 0.6–0.8 to about 0. Then
  MWCS and stretching return NaN against that reference (quality gates): the
  right answer, not a failure. The WCT keeps the frequencies that pass its
  phase test; right after the event its values scatter widely: check them
  pair by pair. Stacking methods and
  one-bit normalisation do not bring the match back; the clustering example
  (:doc:`notebooks/nb_clustering_ridgecrest`) shows the switch of wavefield
  window by window.
- **Add a reference after the event** in a second ``refstack`` config set.
  It is wired like the first one, and every dv/v step then runs once per
  reference (one lineage each):

  .. code-block:: sh

      msnoise config create-set refstack
      msnoise config set refstack.2.ref_begin 2019-07-21
      msnoise config set refstack.2.ref_end 2019-08-10

- **Read the two curves together.** Against the post-event reference dv/v
  shows the recovery. The coseismic change is the offset between the two
  references, meaningful only once the stacks resemble the pre-event
  reference again; with 5 Ridgecrest stations and a reference in October
  the offset is 0.25–0.5 % with all three methods, while the stacks still
  correlate with the pre-event reference at only 0.1–0.15.
- **Count the values.** Read ``n_pairs`` with the network dv/v: right after
  the event few pairs pass the tests (at Ridgecrest 1–4 of 10 against the
  pre-event reference). The low end of the band keeps more of the noise
  wavefield; the WCT per frequency
  (``msnoise cc dtt dvv plot wavelet-dvv -v heatmap``) shows where.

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
    print(get_workflow_chains())   # all categories and their links
'''
