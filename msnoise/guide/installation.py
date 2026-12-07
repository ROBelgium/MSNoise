# Documentation module: the text below is the page "Installation" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _installation:

************
Installation
************

MSNoise requires Python 3.10 or later and a database: SQLite for quick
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

Save the following as ``environment.yml``. It is the file used by the
MSNoise tests on GitHub:

.. code-block:: yaml

    name: msnoise
    channels:
      - conda-forge
    dependencies:
      - numpy
      - scipy
      - obspy>=1.4.1
      - sqlalchemy
      - sqlalchemy-utils
      - flask
      - flask-admin<2
      - flask-wtf
      - flask-babel
      - markdown
      - wtforms<3.2
      - logbook
      - pytables
      - click
      - click-plugins
      - pandas
      - folium
      - pymysql
      - xarray
      - netCDF4
      - pooch
      - pip
      - pip:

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

``msnoise --version`` shows a ``1.6.2.devN`` number until 2.0 is tagged;
``msnoise utils run_workflow --help`` working means you have 2.x.

Verify the installation:

.. code-block:: sh

    msnoise --version
    msnoise utils bugreport -s -m


Step 2: set up a database with MSNoiseDB
========================================

Setting up MySQL or PostgreSQL from scratch takes time. MSNoiseDB is a
PostgreSQL server that you run as a normal user: no system privileges, no
passwords and no server administration.

.. note::

   We recommend MSNoiseDB for all new MSNoise projects. SQLite is fine for
   quick local tests (see :ref:`sqlite_option` below), but it cannot serve
   many parallel workers.

Install MSNoiseDB
-----------------

.. code-block:: sh

    pip install msnoisedb

or via conda-forge (once available):

.. code-block:: sh

    conda install -c conda-forge msnoisedb

See `github.com/ROBelgium/msnoise-db <https://github.com/ROBelgium/msnoise-db>`_
for the full documentation.

Start the database server
-------------------------

.. important::

   MSNoiseDB creates its database files in the current working directory
   the first time it starts. Always start it from the same folder. If you
   start it from another folder, it creates a new, empty database there.

Choose a permanent folder for MSNoiseDB, separate from your MSNoise
projects:

.. code-block:: sh

    mkdir ~/msnoisedb
    cd ~/msnoisedb
    msnoisedb start

The first run creates the PostgreSQL cluster in ``~/msnoisedb/``. Later
runs only start the server. The command prints the connection details, for
example:

.. code-block:: text

    MSNoiseDB started.
    Host : localhost
    Port : 5099

Keep this terminal open (or run it in the background) while MSNoise is
processing. To stop the server:

.. code-block:: sh

    cd ~/msnoisedb
    msnoisedb stop

You can list or create databases at any time with:

.. code-block:: sh

    msnoisedb list-db
    msnoisedb create-db msnoise_myproject

Creating the database and initialising the project folder are covered in
:doc:`/workflow_000/000_installer`.


Step 3: check the installation
==============================

Check that all required packages are present:

.. code-block:: sh

    msnoise utils bugreport -s -m

It needs no project folder. Then go to :doc:`/workflow_000/000_installer` to create your
first MSNoise project and connect it to MSNoiseDB.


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
   (``msnoise -t 2 cc compute_cc``) on an SQLite project gives database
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


Building this documentation
===========================

See :ref:`writing_docs`.


.. _Miniconda: https://docs.anaconda.com/free/miniconda/
'''
