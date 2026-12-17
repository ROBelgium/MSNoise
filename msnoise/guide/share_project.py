# Documentation module: the text below is the page "Share a project" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _share_project:

Share a project
===============

Four ways to give a project to someone else, from the lightest to the
heaviest. Pick by what the other person should be able to do.

.. list-table::
   :header-rows: 1
   :widths: 22 34 22 22

   * - They should…
     - Give them
     - Command
     - Details
   * - run the same processing on their data, or on FDSN data
     - the **project YAML**: config sets, links, data sources, stations
       (a few kB)
     - ``msnoise db export-yaml project.yaml``; they run
       ``msnoise db init --from-yaml project.yaml``
     - :ref:`workflow_project_yaml`
   * - read or continue your results without processing again
     - a **project archive** at one level (``stack``, ``dvv``, …):
       project YAML + outputs, ``.tar.zst``
     - ``msnoise project export --level stack``; they run
       ``msnoise project import`` or ``MSNoiseProject.from_archive``
     - :doc:`project`
   * - reproduce a published paper
     - an entry in the **MRP registry**: project YAML(s) and a
       ``bundle_pointer.yaml`` listing the archives (URL + SHA-256 per level)
     - registry pull request
     - :doc:`papers`
   * - take over the working project (jobs, data availability)
     - a **database dump** (one CSV per table), same MSNoise version
     - ``msnoise db dump``; they run ``msnoise db import TABLE``
     - :ref:`db_dump`

``bundle_pointer.yaml`` is the small file that says where the archives of a
project are and how to check them; its format is in
:mod:`msnoise.core.project_io`. A colleague imports a level with
``msnoise project import --from bundle_pointer.yaml --level stack``.

Data are never inside the YAML. Archives hold outputs, not raw waveforms
(except the ``preprocess`` level): for others to reprocess from scratch, the
data must be on an FDSN service or shared separately.
'''
