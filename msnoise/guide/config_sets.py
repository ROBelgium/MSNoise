# Documentation module: the text below is the page "Setting up a multi-branch project" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _workflow_configsets:

Setting up a multi-branch project
=================================

This page sets up a project with several config sets, to run parallel
processing branches: for example, two filter frequency bands or two MWCS
window lengths.

For the conceptual background, see :ref:`workflow_concepts`.

.. contents::
    :local:


Default project (one branch)
----------------------------

A new project has one config set per category:
``cc_1``, ``filter_1``, ``stack_1``, ``refstack_1``, ``mwcs_1``, etc.
The processing runs as a single chain of steps.


Adding a second filter band
---------------------------

1. Add the band. This copies ``filter_1`` and every step after it (stack,
   refstack, MWCS, …), sets the band on the new filter (the MWCS and wavelet
   bands follow it when they are empty, the default) and wires them as a new
   branch:

   .. code-block:: sh

       msnoise config add-band 1.0 5.0
       msnoise config check
       msnoise config show-workflow-graph

2. Create the jobs and run. A cc job computes every filter at once, so the
   existing days are computed again:

   .. code-block:: sh

       msnoise reset cc -a -d
       msnoise utils run-workflow

   Output files for ``filter_1`` land under::

       OUTPUT/preprocess_1/cc_1/filter_1/stack_1/…

   Output files for ``filter_2`` land under::

       OUTPUT/preprocess_1/cc_1/filter_2/stack_2/…


Adding a second MWCS config set
-------------------------------

.. code-block:: sh

    msnoise config copy-set mwcs 1 mwcs 3    # mwcs_3 next to mwcs_1, same values
    msnoise config set mwcs.3.mwcs_wlen 20
    msnoise reset refstack -a -d && msnoise utils run-workflow

``mwcs_3`` runs on every stack/refstack pair that ``mwcs_1`` runs on. To use
a set only after some steps (e.g. ``mwcs_dtt_2`` only after ``stack_2``), see
:ref:`link scopes <concepts_steps_links>` (``msnoise config link … --via``).


Adding a second reference
-------------------------

A second ``refstack`` set is wired like the first one: every dv/v step then
runs once per reference (one lineage each, ``…/stack_1/refstack_2/…``). Use
it for a reference after a large event (:ref:`recipe_large_earthquake`) or
to compare a fixed and a rolling reference:

.. code-block:: sh

    msnoise config create-set refstack
    msnoise config set refstack.2.ref_begin 2019-07-21
    msnoise config set refstack.2.ref_end 2019-08-10
    msnoise new-jobs --after cc && msnoise utils run-workflow


Checking what was created
-------------------------

.. code-block:: sh

    msnoise config list-sets          # all categories and set numbers
    msnoise admin                     # web interface: Parameters and Workflow pages

From Python:

.. code-block:: python

    from msnoise.plugins import connect, get_workflow_steps
    db = connect()
    for s in get_workflow_steps(db):
        print(f"{s.step_name:25s}  cat={s.category}  set={s.set_number}")


Resetting jobs after a config change
------------------------------------

If you add a config set after the data were processed, create the jobs of
the new branch, then run:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - New set
     - Then
   * - ``filter`` (``config add-band``)
     - ``msnoise reset cc -a -d`` (a cc job computes all filters at once)
   * - ``refstack`` (a second reference)
     - ``msnoise new-jobs --after cc`` (creates its reference jobs; the dv/v
       jobs follow)
   * - ``mwcs``, ``stretching``, ``wavelet``
     - ``msnoise reset refstack -a -d``
   * - ``mwcs_dtt``, ``wavelet_dtt``, ``*_dvv``
     - ``msnoise reset mwcs -a -d`` / ``wavelet`` (the step before it)

then ``msnoise utils run-workflow``. To recompute after a change of
parameters instead: :ref:`reprocess_data`.

.. _workflow_project_yaml:

Initialising from a project YAML
--------------------------------

To reproduce a project, for example the setup of a paper, write its config
sets, workflow links, data source and stations in one project YAML file and
apply it with one command::

    msnoise db init --from-yaml myproject.yaml

The project YAML uses ``category_N`` keys (not bare category names) so that
several config sets of the same category are told apart. Each entry may
have an ``after`` field (string or list). Each name in it becomes one
workflow link: no other links are created, and you do not edit links by hand.

Minimal example::

    msnoise_project_version: 1

    global_1:
      startdate: "2013-04-01"
      enddate:   "2014-10-31"

    preprocess_1:
      after: global_1
      cc_sampling_rate: 20.0

    cc_1:
      after: preprocess_1
      components_to_compute_single_station: ZZ
      cc_type_single_station_AC: PCC
      whitening: "N"

    filter_1:
      after: cc_1
      freqmin: 1.0
      freqmax: 2.0
      AC: "Y"

    filter_2:
      after: cc_1          # fan-out: both filters fed from the same cc step
      freqmin: 0.5
      freqmax: 1.0
      AC: "Y"

    # one branch per band, as ``msnoise config add-band`` builds it
    stack_1:
      after: filter_1
      mov_stack: "(('2D','1D'),)"

    refstack_1:
      after: filter_1               # sibling of stack, not child
      ref_begin: "2013-04-01"
      ref_end:   "2014-10-31"

    mwcs_1:
      after: [stack_1, refstack_1]  # join condition: requires both parents
      freqmin: 1.0                  # = the band of filter_1
      freqmax: 2.0

    mwcs_dtt_1:
      after: mwcs_1
      dtt_minlag: 5.0
      dtt_width:  30.0

    stack_2:
      after: filter_2
      mov_stack: "(('2D','1D'),)"

    refstack_2:
      after: filter_2
      ref_begin: "2013-04-01"
      ref_end:   "2014-10-31"

    mwcs_2:
      after: [stack_2, refstack_2]
      freqmin: 0.5                  # = the band of filter_2
      freqmax: 1.0

    mwcs_dtt_2:
      after: mwcs_2
      dtt_minlag: 5.0
      dtt_width:  30.0

Outputs land under ``filter_1/stack_1/…`` and ``filter_2/stack_2/…``.
One ``stack_1`` after both filters (``after: [filter_1, filter_2]``) is also
valid, but then the MWCS sets after it run on both bands: give MWCS a band
that suits both, or limit each with ``via:`` (below).

List only the values that differ from the defaults. The whole file is checked
before anything is created: an unknown key, an invalid value or an ``after``
missing from the file stops ``msnoise db init`` with the list of problems.

A link can be limited to some lineages with ``via:`` (see
:ref:`link scopes <concepts_steps_links>`)::

    mwcs_dtt_2:
      after: mwcs_1
      via:
        mwcs_1: [stack_2]   # the link mwcs_1 to mwcs_dtt_2 is used only after stack_2

Stations and data sources can be declared in the same file::

    data_sources:
      - name: EPOS-FR
        uri: "fdsn://http://ws.resif.fr"
        data_structure: SDS
        auth_env: MSNOISE

    stations:
      # Fetch all stations with full response (saved to response_path automatically):
      station_endpoint: "http://ws.resif.fr/fdsnws/station/1/query?network=YA&level=response&starttime=2013-04-01&endtime=2014-10-31"

``station_endpoint`` can also be a StationXML file; a relative path is read
next to the project file (e.g. metadata with corrected azimuths shipped with
it, for :confval:`preprocess.rotate_to_zne`).

Or, when data are not on a public FDSN service, list stations explicitly
(same format as the provenance block exported by ``MSNoiseResult``)::

    data_sources:
      - name: local
        uri: ""
        data_structure: SDS
        auth_env: MSNOISE

    stations:
      - net: IV
        sta: ECPN
        X: 14.9905
        Y: 37.7480
        altitude: 2700.0
        coordinates: DEG
        data_source_id: 0
        loc: "00,10"           # optional: location codes used (default: all)
        chan: HHZ,HHE,HHN      # optional: channels used (default: all)

Several sensors on one ``NET.STA`` that differ only by location code are
separate stations in the workflow (pairs ``NET.STA.LOC:NET.STA.LOC``, CC between
them), but share the coordinates of the ``NET.STA`` row: their distance is 0,
so distance limits, dynamic lag windows and RR/TT rotation do not separate
them. Give them different station codes if they are not co-located.

.. note::

   There are two YAML formats. Do not confuse them:

   * Lineage parameters (``msnoise_params_version: 1``, bare ``filter:``
     keys): written by :meth:`~msnoise.params.MSNoiseParams.to_yaml`, read by
     :meth:`~msnoise.params.MSNoiseParams.from_yaml` and
     :class:`~msnoise.results.MSNoiseResult`. It describes one lineage.

   * Project YAML (``msnoise_project_version: 1``, ``filter_1:`` keys):
     written by hand, from a paper template, or exported from a project with
     ``msnoise db export-yaml``. Read by ``msnoise db init --from-yaml``. It
     describes a whole project.

See :func:`~msnoise.core.config.create_project_from_yaml` for the full import API
and :func:`~msnoise.core.config.export_project_to_yaml` for the export API.

Exporting an existing project
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

To save a configured project as a project YAML:

.. code-block:: sh

    msnoise db export-yaml project.yaml               # only non-default values
    msnoise db export-yaml project_full.yaml --all-values

and to rebuild it in an empty folder:

.. code-block:: sh

    msnoise db init --tech 1 --from-yaml project.yaml

.. note::

   When ``--from-yaml`` finds a remote (FDSN/EIDA) data source and the
   project sets ``startdate`` and ``enddate``, it asks what to do: download
   the waveforms first, create preprocess jobs that fetch the data on demand,
   or skip. If the dates keep their defaults (``1970-01-01`` and
   ``2100-01-01``), it skips the question with a warning. See
   :ref:`fdsn_download` for both options.
'''
