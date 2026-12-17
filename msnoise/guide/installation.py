# Documentation module: the text below is the page "Installation" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _installation:

************
Installation
************

MSNoise requires Python 3.13 or later (see :ref:`supported_versions`) and a database: SQLite for quick
tests, PostgreSQL or MariaDB for real processing. This page follows the path
we recommend, conda-forge and MSNoiseDB. The last sections are for users who
run their own database server.

.. contents::
   :local:
   :depth: 2


Step 1: install MSNoise
=======================

We recommend `Miniconda <https://docs.anaconda.com/free/miniconda/>`_ and a
dedicated conda environment. All dependencies are on conda-forge.

Create the environment
----------------------

Save the following as ``environment.yml`` (the dependencies of
``pyproject.toml``; the tests on GitHub use ``.github/environment.yml``, the
same plus the test tools):

.. code-block:: yaml

    name: msnoise
    channels:
      - conda-forge
    dependencies:
      - numpy>=2.3
      - scipy>=1.15
      - rich
      - obspy>=1.5.2
      - sqlalchemy
      - sqlalchemy-utils
      - flask>=3.1
      - jinja2
      - click
      - pandas>=2.3
      - matplotlib>=3.10
      - folium
      - pymysql
      - xarray>=2025.1
      - netCDF4
      - pooch
      - pyyaml
      - zstandard
      - platformdirs
      - pip

Then create and activate it:

.. code-block:: sh

    conda env create -f environment.yml
    conda activate msnoise

Install MSNoise
---------------

MSNoise 2.x is not on conda-forge yet: ``conda install -c conda-forge
msnoise`` installs 1.6, which does not match this documentation. Until the
2.0 release, install 2.x from GitHub (in the environment created above):

.. code-block:: sh

    pip install git+https://github.com/ROBelgium/MSNoise.git

``msnoise --version`` shows a ``2.0.0aN.devM`` number (development
version after the last 2.0 alpha tag); ``msnoise utils run-workflow
--help`` working means you have 2.x.

Verify the installation:

.. code-block:: sh

    msnoise --version
    msnoise utils bugreport -s -m


Step 2: set up a database with MSNoiseDB
========================================

Setting up MySQL or PostgreSQL from scratch takes time. MSNoiseDB is a
PostgreSQL server that you run as a normal user: no system privileges and no
server administration.

.. note::

   We recommend MSNoiseDB for production projects (many stations, parallel
   workers). SQLite is fine for a first project and quick local tests (see :ref:`sqlite_option` below), but it cannot serve
   many parallel workers.

Install MSNoiseDB
-----------------

MSNoiseDB (0.2 or later) needs the PostgreSQL binaries (``initdb``,
``pg_ctl``, ``psql``) on the ``PATH``. The easiest is conda-forge:

.. code-block:: sh

    conda install -c conda-forge postgresql
    pip install msnoisedb

A system PostgreSQL works too, with its ``bin`` folder on the ``PATH``. See
`github.com/ROBelgium/msnoise-db <https://github.com/ROBelgium/msnoise-db>`_
for the full documentation.

Set up the server (once)
------------------------

Choose a permanent folder for MSNoiseDB, separate from your MSNoise
projects, and run ``setup`` in it:

.. code-block:: sh

    mkdir ~/msnoisedb
    cd ~/msnoisedb
    msnoisedb setup

It asks for the data directory, the port, a password for the ``msnoise``
user and which machines may connect, then starts the server:

.. code-block:: text

    Data directory [/home/me/msnoisedb/postgres_data]:
    Port [5099]:
    Password for the 'msnoise' user:
    Repeat for confirmation:
    Accept connections from:
     [1] this machine only
     [2] the network of this node (10.1.2.0/24), e.g. HPC compute nodes
     [3] another network
    Choice [1]:
    MSNoiseDB started.
    Host     : localhost:5099
    User     : msnoise

Keep ``postgres_data`` on a local disk, not on a network file system (NFS,
GPFS, Lustre).

Start and stop
--------------

.. code-block:: sh

    msnoisedb start
    msnoisedb status
    msnoisedb stop

These work from any folder (MSNoiseDB remembers the data directory). The
server does not restart by itself after a reboot: run ``msnoisedb start``.
``msnoisedb password`` changes the ``msnoise`` password; then update the
``db.ini`` of your projects. ``db.ini`` holds the password in clear (readable
by you only); to keep it out of the file, set ``MSNOISE_DB_PASSWORD`` in the
environment of ``msnoise db init`` and of every later ``msnoise`` command
(workers included): ``db.ini`` then stores an empty password.

HPC: workers on compute nodes connect to the server on the login node. Allow
their network with ``msnoisedb start --allow node`` (this node's /24) or
``--allow 10.1.0.0/16`` (ask your admins which network), and give the login
node's name as the hostname in ``msnoise db init`` (e.g. ``login01:5099``).

Databases
---------

One database per MSNoise project:

.. code-block:: sh

    msnoisedb create-db msnoise_myproject
    msnoisedb list-db
    msnoisedb dump msnoise_myproject backup.dump

Creating the database and initialising the project folder are covered in
:doc:`/workflow_000/000_installer`.


Step 3: check the installation
==============================

Check that all required packages are present:

.. code-block:: sh

    msnoise utils bugreport -s -m

It needs no project folder. Then go to :doc:`/workflow_000/000_installer` to create your
first MSNoise project and connect it to MSNoiseDB.


Next
====

Check the installation on real data: download the
:doc:`Quickstart notebook </notebooks/nb_quickstart_demo>` and run it
(about 5 minutes, ~180 MB of data downloaded once). Then
:doc:`getting_started` with your own data.


.. _sqlite_option:

SQLite (quick local tests only)
===============================

SQLite needs no server. Use it to try MSNoise on a laptop or to run the test
suite without MSNoiseDB:

.. code-block:: sh

    mkdir ~/msnoise_sqlite_test
    cd ~/msnoise_sqlite_test
    msnoise db init   # choose sqlite when prompted

.. warning::

   SQLite does not support concurrent writes. More than one worker
   (``msnoise -t 2 cc compute-cc``) on an SQLite project gives database
   lock errors. Use PostgreSQL with MSNoiseDB for real processing.


Your own MariaDB or PostgreSQL server
=====================================

If your institution already runs a database server, or several users share
one MSNoise database, connect to it directly.

MariaDB / MySQL
---------------

1. Create a database and user on your server:

   .. code-block:: sql

       CREATE DATABASE msnoise;
       CREATE USER 'msnoise'@'localhost' IDENTIFIED BY 'secret';
       GRANT ALL PRIVILEGES ON msnoise.* TO 'msnoise'@'localhost';
       FLUSH PRIVILEGES;

2. Run ``msnoise db init`` and choose **mysql** with your server's host,
   port, user and password.

PostgreSQL
----------

.. code-block:: sh

    createdb msnoise

Then run ``msnoise db init`` and choose **postgresql**.

See :ref:`aboutdbandperformances` for when a dedicated server is worth it
over MSNoiseDB.



Citing the dependencies
=======================

MSNoise builds on open-source scientific Python packages. If you use MSNoise
in published research, please also cite them:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Package
     - Citation
   * - ObsPy
     - :footcite:t:`Beyreuther2010`; :footcite:t:`Megies2011`
   * - NumPy
     - :footcite:t:`Oliphant2006`
   * - SciPy
     - :footcite:t:`Jones2001`
   * - Matplotlib
     - :footcite:t:`Hunter2007`
   * - pandas
     - :footcite:t:`McKinney2012`

.. footbibliography::


.. _supported_versions:

Supported versions (SPEC 0)
===========================

MSNoise follows `SPEC 0 <https://scientific-python.org/specs/spec-0000/>`_,
like ObsPy:

- a **Python** release is supported for **3 years** after its release
  (3.13 and 3.14 in December 2026; CI tests 3.14 on Linux, macOS and
  Windows, 3.13 on Linux);

- a core dependency (NumPy, SciPy, Matplotlib, pandas, xarray) is supported
  for **2 years** after its feature release (e.g. NumPy 2.3.0).

Each MSNoise release raises the minimum versions in ``pyproject.toml`` to
what SPEC 0 allows on its release date. Minimums for MSNoise 2.0:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Package
     - Minimum
     - Note
   * - Python
     - 3.13
     -
   * - NumPy
     - 2.3
     -
   * - SciPy
     - 1.15
     -
   * - Matplotlib
     - 3.10
     - Kept one release longer: the conda 3.11 build on macOS fails to
       render text.
   * - pandas
     - 2.3
     -
   * - xarray
     - 2025.1
     -
   * - ObsPy
     - 1.5.2
     - Not a SPEC 0 core package. 1.5.2 fixes a security issue (PICKLE
       files read through format autodetection could run code).

Other dependencies have no minimum unless MSNoise needs a given feature
(e.g. ``flask>=3.1``). To compute the SPEC 0 minimums for a date (from PyPI):

.. code-block:: sh

    python tools/spec0.py                 # today
    python tools/spec0.py --date 2027-06-01

It also prints the current minimums of ``pyproject.toml`` next to them.


Building this documentation
===========================

See :ref:`writing_docs`.


.. _Miniconda: https://docs.anaconda.com/free/miniconda/
'''
