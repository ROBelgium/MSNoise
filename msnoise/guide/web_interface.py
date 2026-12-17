# Documentation module: the text below is the page "The web interface" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _web_interface:

The web interface
=================

``msnoise admin``, run from the project folder, serves a web page to set
up, check and follow a project. It changes the same database as the command
line: use whichever is handier, or both.

It prints the address to open, with an access token
(``http://localhost:5000/?token=…``): other users of the machine reach the
port too, but not without the token. Set ``MSNOISE_ADMIN_TOKEN`` to choose
it (a random one otherwise, new at each start).

.. code-block:: sh

    msnoise admin                    # this computer only
    msnoise admin --port 5001
    msnoise admin --host 0.0.0.0     # other machines too: plain HTTP, trusted networks only

Pages
-----

**Overview**
    A checklist for new projects, the parameter checks (see below), the
    progress of every step, and *Disk & database*: the estimated volume of
    every step (uncompressed upper bound, from the stations, pairs, days,
    lags and moving stacks), what is still to write, the free space and file
    system of the output folder and of the SQLite file, and the number of
    job rows. Before the first job it is a simulation from the stations, the
    dates and the parameters; *What if* recomputes it for another number of
    stations or days (planning a larger array or a longer period).

    .. figure:: /.static/web_overview.png
       :width: 100%

       UnderVolc 2009–2011 (21 stations from FDSN): checks and progress per step.

**Stations & data**
    Data sources, a station map, the station list and the number of stations
    with data per day. Add, edit and remove data sources (location, archive
    layout, network and channel filters, credentials prefix) and stations
    (coordinates, used or not, location codes, channels, data source; one
    click to use or drop a station, or all stations matching ``BE.*``), add
    stations by hand, or import StationXML from a file or an FDSN station
    query.

    .. figure:: /.static/web_data.png
       :width: 100%

       Station map, data sources and station list.

**Parameters**
    Every step and its parameter sets, indented as they follow each other in
    the workflow, with the number of changed values, check results and job
    counts. *New set*, *Copy* (added next to the original in the workflow)
    and *Delete* (on a filter: the whole band). Open a set to edit it: what
    the step does, its main parameters (the others are under *Advanced*),
    units, defaults and help, with checks and previews as you type. A
    parameter with no effect for the current values (e.g. ``pws_power`` with
    ``stack_method`` = linear) is greyed out with the reason, updated while
    typing. Its help says when it is used. *Project YAML* shows the project
    as ``msnoise db export-yaml`` writes it (changed or all values), with a
    download, to create a new project with ``msnoise db init --from-yaml``.

    .. figure:: /.static/web_parameters.png
       :width: 100%

       Every step and its parameter sets, as they follow each other in the workflow.

**Workflow**
    The graph of steps. *Add a frequency band* creates a complete branch for
    a new band (same as ``msnoise config add-band``).

    .. figure:: /.static/web_workflow.png
       :width: 100%

       The workflow graph (it scrolls sideways) and which lineages use each link.

**Jobs**
    Job counts per step, *Retry failed/stuck* (``msnoise reset STEP``) and
    *Recompute* (``msnoise reset STEP -a -d``), and the list of jobs.

    .. figure:: /.static/web_jobs.png
       :width: 100%

       Job counts per step, retry and recompute buttons, the list of failed jobs.

**Results**
    The network dv/v curves of every dv/v step.

    .. figure:: /.static/web_results.png
       :width: 100%

       Network dv/v of the MWCS and stretching steps, one curve per moving stack.

Single workflow links are edited with the CLI (``msnoise config link``);
stations and data sources also with ``msnoise station`` and ``msnoise
datasource``.

Checks and previews while you type
----------------------------------

On a step page, every change is checked before it is saved: the
*Checks* panel lists what would not work with the new values, and the
*What these values do* panel redraws interactive plots of their effect:

* preprocessing and filters: the filter responses, the Nyquist frequency
  and the bands used downstream;
* cross-correlation: clipping / 1-bit / RAMN on a synthetic hour with an
  earthquake, the whitened spectrum, the windows of a day;
* MWCS, stretching, wavelet: the lag windows drawn on a reference
  correlation of the project (a synthetic one before the first run), with
  the dynamic lag computed from the real inter-station distances, the MWCS
  windows, the largest tested stretch, the wavelet window at each frequency;
* stacks and reference: which days enter each moving stack (labelled at the
  end of the window), the rolling or fixed reference period over the data
  availability;
* dv/v steps: the network dv/v already computed.

Every step page also shows *Disk & jobs*: the project's estimated outputs
and number of jobs with the saved values and with the values being typed
(e.g. ``keep_all`` = Y, a longer ``maxlag``, more moving stacks).

.. figure:: /.static/web_step_cc.png
   :width: 100%

   The cross-correlation step: parameters with help, checks, and the effect
   of the values (clipping on a synthetic earthquake, whitening, windows).

Nothing is written until *Save changes*. Saved values do not update results
already computed: recompute the step from the *Jobs* page.

Combining parameter sets: which lineages use a link
---------------------------------------------------

One parameter set can be used by several branches: ``mwcs_1`` after
``stack_1`` and ``stack_2``, ``stack_1`` and ``refstack_1`` for two
frequency bands… By default a link is used by every lineage that reaches its
first step, so every combination is computed. To keep only some, limit the
link to lineages through given steps (*Workflow*, then *Which lineages use
each link*, or the command line):

.. code-block:: sh

    # two moving stacks share mwcs_1; one dt/t set per stack
    msnoise config link mwcs_1 mwcs_dtt_1 --via stack_1
    msnoise config link mwcs_1 mwcs_dtt_2 --via stack_2
    # two bands share stack_1 / refstack_1; one MWCS set per band
    msnoise config link refstack_1 mwcs_1 --via filter_1
    msnoise config link refstack_1 mwcs_2 --via filter_2
    msnoise config links                    # list
    msnoise config link mwcs_1 mwcs_dtt_1 --all   # back to every lineage

Several ``--via`` steps mean "any of them". In a project YAML file, the same
is written ``via: {mwcs_1: stack_1}`` in the ``mwcs_dtt_1`` entry.

Checking a project from the command line
----------------------------------------

The same checks run with:

.. code-block:: sh

    msnoise config check          # errors and warnings, exit code 1 on errors
    msnoise config check --all    # also remarks
    msnoise config check --json

``msnoise utils run-workflow`` runs them first and stops on errors
(``--no-check`` to skip). They cover, among others: filter bands against the
sampling rate and the preprocessing band, dv/v bands inside their filter,
lag windows against ``maxlag`` (static and dynamic), MWCS window length,
components needed downstream (autocorrelations, rotation), the reference
period against the processing period, rolling references overlapping the
moving stacks, workflow steps that never get jobs, missing data sources,
stations or responses. ``msnoise config check`` and ``run-workflow`` also
compare the volume still to write with the free disk space, and warn when
the SQLite database sits on a network file system (NFS, Lustre, GPFS…:
unreliable locking for parallel workers).
'''
