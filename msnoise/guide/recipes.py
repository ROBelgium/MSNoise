# Documentation module: the text below is the page "How-to recipes" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _how_tos:

How-to recipes
==============

Run MSNoise only to have Power Spectral Densities
-------------------------------------------------

This recipe is a kind of "let's check noise content rapidly":

.. code-block:: sh

    msnoise db init --tech 1 -y
    msnoise datasource set local --uri /path/to/archive --structure SDS
    msnoise utils import-stationxml /path/to/stationxml/*.xml   # responses are needed

    msnoise config set global.startdate 2019-01-01
    msnoise config set global.enddate 2019-02-01

    msnoise scan_archive --init
    msnoise new_jobs --init
    msnoise qc compute_psd
    msnoise qc compute_psd_rms

The PSD results are read with
:meth:`MSNoiseResult.get_psd <msnoise.results.MSNoiseResult.get_psd>`.


Run the simplest MSNoise run ever
---------------------------------

This recipe is a kind of "let's check this data rapidly" (see
:doc:`getting_started` for the explained version):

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

    msnoise scan_archive --init
    msnoise new_jobs --init

    # Option A: run all steps automatically (recommended)
    msnoise utils run_workflow

    # Option B: step by step (this order)
    msnoise cc preprocess
    msnoise cc compute_cc
    msnoise cc stack
    msnoise cc stack_refstack
    msnoise cc dtt compute_mwcs
    msnoise cc dtt compute_mwcs_dtt
    msnoise cc dtt dvv compute_mwcs_dtt_dvv
    msnoise cc dtt dvv plot mwcs_dvv


.. _run_workflow:

Run the full workflow automatically
-------------------------------------

After seeding jobs (``msnoise new_jobs``) or resetting steps, you can run
the entire pipeline in one command:

.. code-block:: sh

    msnoise utils run_workflow              # run everything, 1 worker
    msnoise utils run_workflow -t 8         # 8 parallel workers per step
    msnoise utils run_workflow -t 8 --chunk-size 50   # + 50 pairs/day for CC/PSD
    msnoise utils run_workflow --from stack            # resume from stack onwards
    msnoise utils run_workflow --until mwcs_dtt        # stop after mwcs_dtt
    msnoise utils run_workflow --on-failure continue   # keep going if a step fails
    msnoise utils run_workflow --dry-run               # preview plan without running
    msnoise utils run_workflow --export-script run.sh  # write a portable shell script

The command discovers active steps from the database, sorts them by
dependency order (topological sort, CC chain before PSD branch), and
executes each category's worker in sequence. Failed steps are reported in a
summary. ``--export-script`` writes an executable ``.sh`` file suitable for
submission to an HPC scheduler or sharing with collaborators.

In HPC mode (``global.hpc`` = Y), pass ``--hpc`` to insert
``msnoise new_jobs --after <category>`` calls automatically between steps:

.. code-block:: sh

    msnoise utils run_workflow --hpc -t 20

Run MSNoise using lots of cores on a HPC
----------------------------------------

Avoid Database I/O by using the ``hpc`` flag
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With MSNoise 1.6, most of the API calls have been cleaned from calling the
database, for example the ``def stack()`` called a SELECT on the database for
each call, which is useless as configuration parameters are not supposed to
change during the execution of the code. This modification allows running
MSNoise on an HPC infrastructure with a remote central MySQL database.

The new configuration parameter ``hpc`` is used for flagging if MSNoise is 
running High Performance. If True, the jobs processed at each step are marked
Done when finished, but the next jobtype according to the workflow is not
created. This removes a lot of select/update/insert actions on the database
and makes the whole much faster (one INSERT instead of tons of 
SELECT/UPDATE/INSERT).

Commands and actions with ``hpc`` = N :

* ``msnoise new_jobs``: creates the preprocess (and PSD) jobs
* ``msnoise cc preprocess``: processes them and creates the CC jobs
* ``msnoise cc compute_cc``: processes the CC jobs and creates the STACK and
  REF jobs
* ``msnoise cc stack``: processes the STACK jobs
* ``msnoise cc stack_refstack``: computes the references (after the stacks)
  and creates the MWCS / stretching / wavelet jobs
* etc…

.. tip::

    In ``hpc=N`` mode you can let :ref:`run_workflow` orchestrate the full
    pipeline automatically: ``msnoise utils run_workflow -t 16``.

Commands and actions with ``hpc`` = Y :

* ``msnoise new_jobs``: creates the preprocess (and PSD) jobs
* ``msnoise cc preprocess``, then ``msnoise new_jobs --after preprocess``:
  creates the CC jobs
* ``msnoise cc compute_cc``, then ``msnoise new_jobs --after cc``: creates
  the STACK + REF jobs
* ``msnoise cc stack``, then ``msnoise new_jobs --after stack``
* ``msnoise cc stack_refstack`` (after the stacks), then
  ``msnoise new_jobs --after refstack``: creates the MWCS / stretching /
  wavelet jobs
* ``msnoise cc dtt compute_mwcs``, then ``msnoise new_jobs --after mwcs``…
* … (or ``msnoise utils run_workflow --hpc``, or ``--export-script`` to get
  this sequence as a shell script for the scheduler)

Set up the HPC
~~~~~~~~~~~~~~

To avoid having to rewrite MSNoise for using techniques relying on MPI or other
parallel computing tools, I decided to go "simple", and this actually works. The
only limitation of the following is that you need to have a strong MySQL server
machine that accepts hundreds or thousands of connections. In my case, the
MySQL server is running on a computing blade, and its my.cnf is configured to
allow 1000 users/connections, and to listen on all its IPs.

The easiest set up (maybe not your sysadmin's preferred, please check), is to

* install miniconda on your home directory and make miniconda's python
  executable your default python (I add the paths to .profile).
* Then install the requirements and finally MSNoise.
* As usual, create a project folder and ``msnoise db init`` there, choose MySQL
  and provide the hostname of the machine running the MySQL server.

At that point, your project is ready. I usually request an interactive node on
the HPC for doing the ``msnoise populate`` and ```msnoise scan_archive``. Our
jobs scheduler is PBS, so this command

.. code-block:: sh

    qsub -I -l walltime=02:00:00 -l select=1:ncpus=16:mem=1g

requests an Interactive node with 16 cpus, 1GB ram, for 2 hours. Once connected,
check that the python version is correct (or source .profile again). Because
we requested 16 cores, we can ``msnoise -t 16 scan_archive --init``.

Depending on the server configuration, you can maybe run the ``msnoise admin``
on the login node, and access it via its hostname:5000 in your browser. If not,
the easiest way to set up the config is running
``msnoise config set <parameter> <value>`` from the console, and
``msnoise config add-band FMIN FMAX`` to add a frequency band.

Once done, the project is set up and should run. Again, test if all goes OK in
an interactive node.

To run on N cores in parallel, we have the advantage that, e.g. for CC jobs, the
day-jobs are independent. We can thus request an "Array" of single cores, which
is usually quite easy to get on HPCs (most users run heavily parallel codes and
request large number of "connected" cores, while we can run "shared").

The job file in my PBS case looks like this for computing the CC:

.. code-block:: sh

    #!/bin/bash
    #PBS -N MSNoise_PDF_CC
    #PBS -l walltime=01:00:00
    #PBS -l select=1:ncpus=1:mem=1g
    #PBS -l place=shared
    #PBS -J 1-400
    cd /scratch-a/thomas/2019_PDF
    source /space/hpc-home/thomas/.profile
    msnoise cc compute_cc

This requests 400 cores with 1GB of RAM. The content of my .profile file
contains:

.. code-block:: text

    # added by Miniconda3 installer
    export PATH="/home/thomas/miniconda3/bin:$PATH"
    export MPLBACKEND="Agg"

The last line is important as nodes are usually "head-less" and matplotlib and
packages relating to it would fail if they expect a gui-capable system.

For submitting this job, run ``qsub qc.job``. The process usually routes stdout
and stderr to files in the current directory, make sure to check them if jobs
seem to have failed. If all goes well, calling ``msnoise info -j`` repeatedly
from the login or interactive node's console should show the evolution of Todo,
In Progress and Done jobs.

.. note:: HPC experts are welcome to suggest, comment, etc... It's a quick'n'dirty
    solution, but it works for me!


Reprocess data
--------------

MSNoise processes "what's new": changing a parameter does not recompute the
results already Done. Reset the step whose parameters changed, **with its
downstream steps** (``-a`` = also the Done jobs, ``-d`` = and every step after
it), then run the workflow:

.. code-block:: sh

    msnoise reset <step> -a -d
    msnoise utils run_workflow

``<step>`` is a category (``mwcs``: all ``mwcs_N``) or one step (``mwcs_2``).
The web Jobs page does the same ("Recompute", with "+ downstream").

What to reset after a change:

.. list-table::
   :header-rows: 1
   :widths: 45 25

   * - Changed
     - Reset
   * - ``preprocess.*``, ``cc.*``, a new filter (``config add-band``)
     - ``cc`` (CC jobs compute all filters at once)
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

``msnoise scan_archive --crondays 2`` flags new and modified files;
``msnoise new_jobs`` then puts their days back to *To do* (also when they
were Done), and the workflow recomputes the CCs, stacks, references and dv/v
that depend on them:

.. code-block:: sh

    msnoise scan_archive --crondays 2
    msnoise new_jobs
    msnoise utils run_workflow

Recompute only some days
~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: sh

    msnoise reset cc --rule="day>='2019-01-01'"   # from a date
    msnoise reset cc --rule="day='2019-01-15'"    # one day

Failed or stuck jobs
~~~~~~~~~~~~~~~~~~~~

``msnoise info -j`` lists jobs per step and flag (T to do, I in progress,
D done, F failed). After fixing the cause, ``msnoise reset <step>`` (without
``-a``) puts the Failed and In progress jobs back to To do. Do this only when
no worker is running.


Define one's own data structure of the waveform archive
-------------------------------------------------------

The data_structure.py file contains the known data archive formats. If another
data format needs to be defined, it will be done in the ``custom.py`` file
in the current project folder:

.. seealso:: Check the "Populate Station Table" step in the :doc:`workflow_000/002_populate`.


How to have MSNoise work with 2+ data structures at the same time
-----------------------------------------------------------------

Declare one data source per archive, and assign stations to them:

.. code-block:: sh

    msnoise datasource add archive2 --uri /path/to/archive2 --structure SDS
    msnoise datasource list
    msnoise scan_archive --init

Stations use the default data source (``local``) unless set otherwise:
``msnoise station set "XX.*" source=archive2``.


How to duplicate/dump the MSNoise configuration
-----------------------------------------------

To export all tables of the current database, run

.. code-block:: sh

    msnoise db dump

This will create as many CSV files as there are tables in the database.

Then, on a new location, init a new msnoise project and import the tables
one by one:

.. code-block:: sh

    msnoise db init
    msnoise db import config --force
    msnoise db import stations --force
    msnoise db import data_availability --force
    msnoise db import jobs --force


Check if my response file works
-------------------------------

To check if your response file can be used by msnoise, you simply should
check that it is readable with ObsPy and contains the response information.
In a python shell, do the following:

.. code-block:: python

    from obspy.core import UTCDateTime, read_inventory, read
    st = read("/path/to/a/file/for/station/XX.BBB")
    inv = read_inventory("/path/to/the/response/for/station/XX.BBB")
    print(inv)
    response = inv.get_response(st[0].id, st[0].stats.starttime)
    print(response)


alternatively, if you have configured the path to the response files
(``response_path``) correctly you can also call the msnoise api:

.. code-block:: python

    from msnoise.api import connect, preload_instrument_responses
    st = read("/path/to/a/file/for/station/XX.BBB")
    db = connect()
    inv = preload_instrument_responses(db, return_format="inventory")
    response = inv.get_response(st[0].id, st[0].stats.starttime)
    print(response)

.. _testing:

Testing the Dependencies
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

With ``cc.winsorizing = -1`` (one-bit) or ``-2`` (RAMN), the normalisation
acts by default on the pre-processed broadband trace, once for all the
filters. If the microseism dominates the record and the filter is above it
(e.g. 1–5 Hz), one-bit then keeps the sign of the microseism, not of the
signal of the band. Apply it per filter, after the band-pass:

.. code-block:: sh

    msnoise config set cc.winsorizing -1
    msnoise config set cc.clip_after_whiten Y

On synthetics (1–5 Hz signal, microseism 3, 10 and 30 times stronger), the
stacked SNR with one-bit on the broadband trace was 2, 7 and 24 times
lower; with ``clip_after_whiten = Y`` it was as good as with one-bit after
a band-pass. RAMN lost 1.1–1.2 times, clipping at 3σ (the default) nothing.
For RAMN, ``ramn_window`` then follows the band (:ref:`recipe_band`).
``msnoise config check`` flags the broadband case
(``cc.normalisation_band``).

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
     - ``dtt_minlag`` (s)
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
- lag window: from about 2 periods after the direct wave (``dtt_minlag``
  with ``dtt_lag = dynamic``), as long as the coda is above the noise
  (``msnoise cc plot interferogram``), at least 3 periods of ``freqmin`` and
  3 MWCS windows;
- ``ramn_window`` ≈ a quarter to half of the longest period
  (Bensen et al., 2007);
- ``maxlag`` ≥ the end of the lag window, ``corr_duration`` ≥ 2 ×
  ``maxlag``.

What scales by itself: the WCT (grid ``wct_vpo`` per octave, smoothing in
octaves and wavelet scales; only its minimum lag window,
``wct_codacycles``, is in periods),
``dtt_maxerr_cycles``, ``dtt_maxdtt`` / ``stretching_max`` (fractions), the
whitening tapers (fractions of the band) and all error estimates.
``msnoise config check`` flags the parameters that do not fit the band.

Config-set recipes
------------------

Two filter frequency bands
~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: sh

    msnoise config add-band 1.0 5.0
    msnoise reset cc -a -d && msnoise utils run_workflow

    msnoise config remove-band 2          # delete it again (filter_2 and its own steps)

Two MWCS window lengths
~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: sh

    msnoise config copy-set mwcs 1 mwcs 3    # mwcs_3, next to mwcs_1
    msnoise config set mwcs.3.mwcs_wlen 20
    msnoise reset refstack -a -d && msnoise utils run_workflow

Multiple moving stack windows
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Moving stacks are configured within a single ``stack`` config set as a
tuple-of-tuples.  No additional config set is needed:

.. code-block:: sh

    msnoise config set stack.mov_stack "(('1D','1D'),('7D','1D'),('30D','1D'))"

Checking the workflow graph
~~~~~~~~~~~~~~~~~~~~~~~~~~~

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
'''
