# Documentation module: the text below is the page "Bulk waveform download" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _fdsn_download:

Bulk waveform download (FDSN/EIDA)
==================================

When your project uses a remote FDSN or EIDA data source, there are two ways
to get the waveforms:

.. list-table::
   :header-rows: 1
   :widths: 20 40 40

   * - Mode
     - How it works
     - When to use
   * - Bulk download
     - ``msnoise utils download`` fetches all waveforms first, into a local
       SDS archive, with ObsPy's MassDownloader. The next steps read from
       disk, with no network access during processing.
     - Long periods, HPC clusters, datasets of a paper to reproduce, slow or
       unreliable FDSN connections.
   * - On demand (stream)
     - The preprocess step fetches the waveforms of each day from FDSN
       during processing. No local archive is needed.
     - Short date ranges, fast reliable connections, interactive exploration.


Bulk download
-------------

.. code-block:: sh

    # 1. Initialise the project (from a YAML or manually)
    msnoise db init --from-yaml project.yaml

    # 2. Populate station metadata (sets used_location_codes / used_channel_names)
    msnoise utils import-stationxml https://...
    # only some stations: add -s "BE.UCC,BE.M*" -c "HH?"
    # enable/disable later: msnoise station set "BE.*" used=Y

    # 3. Download all raw waveforms into the local SDS archive; the stations
    #    are then read from it (a "local" data source is added if needed)
    msnoise utils download

    # 4. Scan the archive to populate data availability, create the jobs
    msnoise scan-archive --init
    msnoise new-jobs --init

    # 5. Run the whole workflow
    msnoise utils run-workflow

The SDS folder to write to is chosen in this order:

1. The ``--sds-path PATH`` option.
2. The URI of the local SDS data source, if the project has exactly one.
3. ``./SDS``, with a warning, when the project has no local SDS data source
   or more than one.

StationXML files are saved in ``<sds_root>/../stationxml/``. An existing file
is not overwritten. Traces without an instrument response are kept
(``sanitize=False``).

.. code-block:: sh

    # Override the SDS path or restrict the date range:
    msnoise utils download --sds-path /data/SDS
    msnoise utils download --startdate 2013-06-01 --enddate 2013-06-30
    msnoise utils download -c 6     # 6 parallel connections per data source

**Speed.** The time is mostly set by the data volume and the data center: a
100 Hz channel is 5–15 MB per day, so a station-year of three channels is
5–15 GB. The download runs 3 parallel connections per data source by default
(``-c``); more help when the data center limits each connection (on one
test, 1 → 3 connections doubled the rate, 3 → 8 added 10 %). The log gives
the rate reached ("Downloaded ... MB [... KB/sec]"). Check the data center's
usage policy before raising it.


On-demand download (stream)
---------------------------

.. code-block:: sh

    # 1. Initialise the project
    msnoise db init --from-yaml project.yaml

    # 2. Create preprocess jobs directly (no scan-archive needed)
    msnoise utils create-jobs preprocess --date-range 2013-04-01 2014-10-31

    # 3. Run the workflow: preprocess fetches the data from FDSN on demand
    msnoise utils run-workflow


Prompt at ``db init``
---------------------

When ``msnoise db init --from-yaml`` finds a remote data source and the
project sets ``startdate`` and ``enddate``, it asks:

.. code-block:: text

    DataSource(s) 'resif-fdsn' use remote FDSN/EIDA.
      How would you like to proceed?
      [1] Bulk download first  — fetch all raw waveforms into SDS, then run pipeline
      [2] Stream from FDSN     — preprocess fetches on-the-fly (creates jobs now)
      [3] Skip                 — I'll handle it manually
'''
