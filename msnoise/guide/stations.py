# Documentation module: the text below is the page "Managing stations" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _populate:

Managing Stations
=================

Stations are managed with ``msnoise station``, ``msnoise utils
import-stationxml`` or the :ref:`webadmin` (Stations table). Only stations with
``used=Y`` are scanned and processed.

A few stations of a large archive
---------------------------------

Add the stations by hand before scanning: ``scan_archive`` then reads only
their folders, not the whole archive.

.. code-block:: sh

    msnoise station add BE.UCC BE.MEM BE.RCHB --chan HHZ,HHE,HHN --loc 00
    msnoise scan_archive --init
    msnoise station list                 # files found per station

Coordinates are needed for distances and rotation. Import StationXML with
``--only-existing`` (it fills coordinates and keeps your channel and location
choice), or set them:

.. code-block:: sh

    msnoise station set BE.UCC x=4.36 y=50.80 altitude=105

Change or remove stations
-------------------------

``station set`` takes a NET.STA pattern and ``key=value`` pairs. Keys:
``used``, ``loc``, ``chan``, ``x``, ``y``, ``altitude``, ``coordinates``,
``source``. An empty value (``chan=``) means all.

.. code-block:: sh

    msnoise station set "*" used=N          # stop all stations…
    msnoise station set "BE.U*" used=Y      # …then pick some
    msnoise station set BE.UCC source=fdsn_be
    msnoise station remove XX.TEST          # stations without scanned data

A station with scanned data is removed only with ``--force``; ``used=N`` is
usually what you want. Unused stations get no new jobs; existing results are
kept.

Importing station metadata
--------------------------

The preferred way to add stations is to import a StationXML file or
query an FDSN station web service:

.. code-block:: sh

    # From a local inventory file
    msnoise utils import-stationxml inventory.xml

    # From an FDSN URL
    msnoise utils import-stationxml https://eida.ethz.ch/fdsnws/station/1/query?...

    # Only some stations or channels of a large inventory
    msnoise utils import-stationxml big.xml -s "BE.UCC,BE.M*" -c "HH?"

    # Only stations already in the project (e.g. added with 'station add')
    msnoise utils import-stationxml big.xml --only-existing

The inventory is saved to the project's ``global.response_path`` directory
automatically, making instrument responses available to the preprocessing step.

Assigning data sources
-----------------------

Each station can be assigned to a ``DataSource`` (local SDS archive or
remote FDSN/EIDA service).  See :ref:`workflow_concepts` for the full
:ref:`concepts_configsets` explanation.

.. code-block:: sh

    msnoise datasource add fdsn_be --uri fdsn://https://eida.orfeus-eu.org
    msnoise station set "BE.*" source=fdsn_be

.. _populate-expert:

Stations from the scanned files
-------------------------------

Without StationXML, the station table can be filled from the files already
scanned into the data availability table (coordinates are then 0, 0: set them
with ``msnoise station set``, or import StationXML later):

.. code-block:: sh

    msnoise scan_archive --init
    msnoise populate --fromDA
    msnoise db update_loc_chan

``msnoise populate`` (without ``--fromDA``) instead derives station codes from
the archive's file names, for the known archive structures.
'''
