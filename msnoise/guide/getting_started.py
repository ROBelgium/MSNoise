# Documentation module: the text below is the page "Getting started" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _getting_started:

Getting started: a first project in 10 steps
=============================================

This page takes you from an empty folder to a dv/v curve with the default
settings, using a local waveform archive (SDS) and StationXML files. Every
command below is run from the project folder. Later pages explain each
step and its parameters in detail.

.. note::

   Coming from MSNoise 1.x? Read :doc:`migration_1x` alongside this page.

1. Install
----------

Follow :doc:`installation`, then check the installation:

.. code-block:: sh

    msnoise --version
    msnoise utils bugreport -s -m

Unknown word? :doc:`glossary` (CCF, lineage, config set, REF…).

2. Create the project
---------------------

One folder per project. This guide uses SQLite (``--tech 1``: a single file
in the project folder, nothing to install), fine for a first project and a
few workers. For many stations or parallel workers use PostgreSQL through
MSNoiseDB (``--tech 3``, see :doc:`installation` and
:ref:`aboutdbandperformances`); the steps below do not change.

.. code-block:: sh

    mkdir myproject && cd myproject
    msnoise db init --tech 1 -y      # 1 = SQLite, 2 = MySQL, 3 = PostgreSQL

``-y`` accepts the defaults and creates the default workflow: preprocess,
cc, filter, stack and refstack, then MWCS, stretching and wavelet dv/v, plus
the PSD branch. ``msnoise config show-workflow-graph`` prints it.

3. Point MSNoise to your waveforms
----------------------------------

.. code-block:: sh

    msnoise datasource set local --uri /path/to/SDS --structure SDS
    msnoise datasource list

Other layouts: ``BUD``, ``IDDS``, ``PDF`` or a custom pattern.

.. admonition:: Data on an FDSN or EIDA server
   :class: tip

   Point the default data source to the web service instead (``fdsn://`` +
   the address of the service; ``eida://`` for EIDA with a token):

   .. code-block:: sh

       msnoise datasource set local --uri fdsn://https://eida.orfeus-eu.org

   Steps 4 and 6 have an FDSN variant below; the rest does not change.
   Details: :doc:`workflow_000/002c_fdsn_download`, credentials in
   :doc:`workflow_000/002_populate`.

4. Import stations and instrument responses
-------------------------------------------

.. code-block:: sh

    msnoise utils import-stationxml /path/to/stationxml/*.xml

This creates the stations (coordinates, location codes, channels) and saves
the responses in the ``response_path`` folder for the preprocessing.

*FDSN*: give the station web-service query instead of files (``level=response``
gives the responses too):

.. code-block:: sh

    msnoise utils import-stationxml "https://eida.orfeus-eu.org/fdsnws/station/1/query?network=BE&station=UCC,MEM&level=response"

Large inventory or archive, few stations: filter the import
(``-s "BE.UCC,BE.M*" -c "HH?"``), or add the stations by hand with
``msnoise station add`` before scanning (see :ref:`populate`).

5. Set the period and the key parameters
----------------------------------------

.. code-block:: sh

    msnoise config set global.startdate 2014-06-20
    msnoise config set global.enddate   2014-06-22
    msnoise config set filter.freqmin 0.1
    msnoise config set filter.freqmax 1.0
    msnoise config set refstack.ref_begin 2014-06-20
    msnoise config set refstack.ref_end   2014-06-22
    msnoise config list filter            # check

Parameter names are ``category.name`` (set 1) or ``category.N.name``.
To use the responses imported at step 4, also set
``msnoise config set preprocess.remove_response Y`` (the default ``N`` keeps
counts). Check the dv/v band of the MWCS step too
(``mwcs.freqmin``/``mwcs.freqmax``): it must lie inside the filter band.

6. Scan the archive and create the jobs
---------------------------------------

.. code-block:: sh

    msnoise scan-archive --init
    msnoise new-jobs --init
    msnoise info -j

*FDSN*: either download everything first into a local SDS archive (long
periods, clusters, reproducibility), then scan it as above:

.. code-block:: sh

    msnoise utils download            # then scan-archive --init, new-jobs --init

or let the preprocessing fetch each day during the run (short periods, no
archive; no ``scan-archive``):

.. code-block:: sh

    msnoise utils create-jobs preprocess --date-range 2014-06-20 2014-06-22

``info -j`` shows the jobs per workflow step (Todo / In progress / Done /
Failed). Only the first steps have jobs now; the others are created as the
processing advances.

7. Run
------

.. code-block:: sh

    msnoise utils run-workflow --dry-run     # what will run, in which order
    msnoise utils run-workflow

Each step runs until it has no job left. A step marked ⚠ finished with
Failed jobs: the worker log says why; fix the cause, then
``msnoise reset <step>`` and run again. Step by step equivalents:
``msnoise cc preprocess``, ``msnoise cc compute-cc``, ``msnoise cc stack``,
``msnoise cc refstack``, ``msnoise cc dtt compute-mwcs``, …

8. Where the outputs are
------------------------

Moving stacks and dv/v are stamped at the end of their window (the
stack of 2014-06-20 is labelled 2014-06-21 00:00).

Everything is written under ``OUTPUT/`` (``global.output_folder``), in one
folder per workflow step, nested by lineage, e.g.
``OUTPUT/preprocess_1/cc_1/filter_1/stack_1/_output/1D_1D/ZZ/NET.STA1.LOC_NET.STA2.LOC.nc``.
Do not parse these paths yourself: use :class:`~msnoise.results.MSNoiseResult`
(step 9).

9. Look at the results
----------------------

.. code-block:: sh

    msnoise cc plot ccftime PF.FJS.00 PF.FOR.00
    msnoise cc dtt dvv plot mwcs-dvv -o dvv.png

.. code-block:: python

    from msnoise.core.db import connect
    from msnoise.results import MSNoiseResult
    r = MSNoiseResult.from_ids(connect(), preprocess=1, cc=1, filter=1,
                               stack=1, refstack=1, mwcs=1, mwcs_dtt=1,
                               mwcs_dtt_dvv=1)
    dvv = r.get_dvv(pair_type="CC", components="ZZ", mov_stack=("1D", "1D"))

Pairs are written ``NET.STA.LOC:NET.STA.LOC``.

10. Change something and run again
----------------------------------

* Change a parameter, then reset the step it belongs to and everything
  downstream: ``msnoise reset cc -a -d`` (``-a`` all jobs, ``-d``
  downstream). Changing which pairs exist (``filter.AC``/``SC``/``CC``,
  ``cc.components_to_compute*``) needs ``msnoise reset preprocess -a -d``.
* Add a second frequency band:

  .. code-block:: sh

      msnoise config add-band 1.0 2.0     # filter_2 + its own stack, REF, MWCS, stretching, WCT, dv/v
      msnoise config check
      msnoise reset cc -a -d              # the cross-correlation step applies the filters
      msnoise utils run-workflow

  ``add-band`` copies the whole branch of ``filter_1`` with the filter at
  1–2 Hz. The MWCS, wavelet and dv/v bands follow the filter unless they
  were set by hand, in which case the copies get 1–2 Hz.
  ``msnoise config remove-band 2`` deletes it again.
* Check the parameters at any time with ``msnoise config check``: it
  reports bands outside their filter, lag windows longer than ``maxlag``,
  missing components, reference periods outside the data, etc.
  ``run-workflow`` runs it first.
* Keep the project as a file: ``msnoise db export-yaml project.yaml``;
  rebuild it elsewhere with
  ``msnoise db init --tech 1 -y --from-yaml project.yaml``
  (see :doc:`workflow_000/005_configsets`).
* Set up, check and follow the project in a browser: ``msnoise admin``
  (http://127.0.0.1:5000, see :doc:`web_interface`).
* Radial / transverse components (R, T): compute the 9 Z/E/N combinations
  (``cc.components_to_compute ZZ,ZE,ZN,EZ,EE,EN,NZ,NE,NN``), list the
  rotated ones in ``cc.rotation_components`` (e.g. ``RR,TT``):
  ``run-workflow`` then runs ``msnoise cc rotate`` (every filter/stack
  branch) between the stack and dv/v steps.

  See the rotation pitfalls in :doc:`migration_1x` (amplitude-changing
  options such as whitening are refused).

Learn more
----------

- Is the curve right? :doc:`choose_dvv_method` (which method for your data),
  :doc:`result_quality` (a checklist for a dv/v curve) and
  :doc:`troubleshooting`.
- :doc:`notebooks/index`: the tutorials (start with Tutorial 1, from noise
  records to a correlation function), then the benchmarks, the methods and
  the case studies.
'''
