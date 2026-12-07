# Documentation module: the text below is the page "About databases and performances" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _aboutdbandperformances:

Databases and performance
=========================

MSNoise keeps its configuration, stations, data availability and jobs in a
database. The workers read and update the jobs all the time, so the choice
of database sets how many workers can run at once.

SQLite
    A single file in the project folder, nothing to install. Fine for tests,
    a first project and one or two workers. SQLite lets one process write at
    a time: with more workers, they wait for each other.
MSNoiseDB
    A PostgreSQL server run by your user (no administration, no system
    privileges)
    (:doc:`installation`). We recommend it for real projects: as simple as
    SQLite to set up, and many workers in parallel.
MySQL / MariaDB / PostgreSQL
    Your own server, e.g. shared by several machines on an HPC cluster.

Whatever the database, the CCF, stacks and dv/v results are NetCDF files
in the output folder; the database only holds the bookkeeping.
'''
