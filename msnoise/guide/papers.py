# Documentation module: the text below is the page "Reproducible papers" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.papers

MSNoise Reproducible Papers (MRP) client.

Provides programmatic access to the MSNoise Reproducible Papers registry — a
curated collection of project files and optional data bundles that reproduce
published studies with MSNoise, plus examples (case studies, small tests,
tutorial data). Browse the papers, their paper and recommended runs and the
examples on the `registry site
<https://robelgium.github.io/MSNoise_Reproducible_Papers/>`_ (source:
`GitHub <https://github.com/ROBelgium/MSNoise_Reproducible_Papers>`_).

Quick start::

    from msnoise.papers import MRP

    mrp = MRP()
    mrp.list_papers()

    paper = mrp.get_paper("2016_DePlaen_PitonDeLaFournaise")
    paper.info()

    # Downloads the archive on first call; cached locally afterwards.
    project = paper.get_project("stack")
    for result in project.list("stack"):
        ds = result.get_ccf()

The returned :class:`~msnoise.project.MSNoiseProject` is identical to one
obtained via :meth:`~msnoise.project.MSNoiseProject.from_archive` — all
``get_*`` methods work without a database connection.

Browsing available papers
--------------------------

:meth:`MRP.list_papers` prints a table of all papers in the registry::

    mrp = MRP()
    mrp.list_papers()
    # ID                                    Year  Net       Levels          ✓
    # 2016_DePlaen_PitonDeLaFournaise       2016  PF......  stack, dvv      ✅

Loading a paper
---------------

::

    paper = mrp.get_paper("2016_DePlaen_PitonDeLaFournaise")
    paper.info()
    # Paper:   2016_DePlaen_PitonDeLaFournaise
    # journal_abbrev: GRL
    # ...
    # bundle_levels_available: ['stack', 'dvv']

Papers with multiple datasets (e.g. two volcanoes) expose multiple project
files.  Pass ``project=`` to disambiguate::

    paper = mrp.get_paper("2023_Yates_ClusteringCCFs")
    project_pdf     = paper.get_project("dvv", project="pdf")
    project_ruapehu = paper.get_project("dvv", project="ruapehu")

Paper and recommended runs
--------------------------

A paper has up to two project files per dataset: ``project_paper.yaml``, the
paper's processing 1:1, and ``project_recommended.yaml``, the same data,
stations, period and bands with current MSNoise best practice.
:attr:`MRPPaper.runs` lists them with the MSNoise version they were last run
with and their result::

    for run in paper.runs:
        print(run["variant"], run["site"], run.get("result"))
    path = paper.project_file(variant="recommended")
    # msnoise db init --from-yaml <path>

Examples
--------

``examples/`` in the registry holds case studies, small test datasets and
tutorial data that are not paper reproductions::

    mrp.list_examples()
    example = mrp.get_example("2019_Ridgecrest")

Cache management
-----------------

Downloaded archives are stored in the platform user-cache directory
(``~/.cache/msnoise-mrp/`` on Linux).  To free space::

    mrp.clear_cache("2016_DePlaen_PitonDeLaFournaise")  # one paper
    mrp.clear_cache()                                    # all archives

Registry metadata and small paper files are never deleted by
:meth:`MRP.clear_cache`.  To force a fresh registry download::

    mrp = MRP(force_refresh=True)

Contributing a paper
---------------------

See the `CONTRIBUTING guide
<https://github.com/ROBelgium/MSNoise_Reproducible_Papers/blob/main/CONTRIBUTING.md>`_
in the registry repository.  In brief:

1. Fork the repo, create ``papers/<YYYY_Author_Title>/``
2. Add ``project_paper.yaml`` (and optionally ``project_recommended.yaml``),
   ``citation.bib``, ``meta.yaml`` (with its ``projects:`` list), ``README.md``
3. Run ``python scripts/update_registry.py && python scripts/update_readme.py``
4. Open a PR — CI validates schemas and runs ``msnoise db init`` on every
   ``project*.yaml``
'''
