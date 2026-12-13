# Documentation module: the text below is the page "Project archives" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.project

MSNoiseProject — unified entry point for accessing MSNoise results.

:class:`MSNoiseProject` is the single entry point for reading MSNoise results
— regardless of whether data lives in a local live project, a project archive
on disk, or a paper from the `MSNoise Reproducible Papers
registry <https://robelgium.github.io/MSNoise_Reproducible_Papers/>`_.

All three paths converge on the same API::

    # A — live project (cwd contains db.ini)
    from msnoise.project import MSNoiseProject
    project = MSNoiseProject.from_current()

    # B — local project archive
    project = MSNoiseProject.from_archive("level_stack.tar.zst")

    # C — MSNoise Reproducible Papers (auto-download)
    from msnoise.papers import MRP
    project = MRP().get_paper("2016_DePlaen_PitonDeLaFournaise").get_project("stack")

    # identical from here — all three paths
    for result in project.list("stack"):
        ds = result.get_ccf()


Creating a project and running the workflow
-------------------------------------------

:meth:`MSNoiseProject.create` builds a project folder from an archive in one
call, and the named methods run the common CLI commands in it —
``p.run("cc compute-cc")`` remains the escape hatch for everything else::

    import msnoise
    p = msnoise.MSNoiseProject.create("/tmp/demo", "/data/SDS",
                                    stationxml=["resp/PF.FJS.xml", ...],
                                    startdate="2014-06-20", enddate="2014-06-22")
    p.config_set("filter.freqmin", 0.5)
    p.run_workflow()                    # msnoise utils run-workflow
    print(p.info())                     # job counts per step
    results = p.list("mwcs_dtt_dvv")     # MSNoiseResult objects, as above

From a project YAML (config sets, links, data sources, stations — e.g. a
reproducible paper's ``project.yaml``), the archive is optional::

    p = msnoise.MSNoiseProject.create("/tmp/paper", from_yaml="project.yaml")
    p = msnoise.MSNoiseProject.create("/tmp/paper", "/data/SDS",
                                    from_yaml="project.yaml")  # local copy

``create`` also scans the archive and creates the initial jobs
(``init=True``, with ``force=True`` skipping the disk-size check of
``new-jobs --init`` — right for small/demo projects); with an FDSN/EIDA
data source it creates the preprocessing jobs of the period instead
(``utils create-jobs preprocess``).  On a large
archive, pass ``init=False`` and finish step by step, keeping the disk
check: ``p.scan_archive(init=True)`` then ``p.new_jobs(init=True)``.

An existing project is never touched silently: ``create`` raises
:exc:`FileExistsError` unless ``overwrite=True`` is passed, which deletes
only what MSNoise created there — ``db.ini``, its SQLite file, the output
folder and ``logs/``, each only if inside the project folder (refused for a
database server, or an output folder holding the data or the current
folder). Other files in the folder are never deleted. To work on an
existing project instead, open it with ``MSNoiseProject.from_current``
and clear steps with ``p.reset(...)`` — no need to recreate anything.

Multiple projects at once — the object binds the folder, no cwd juggling::

    for folder in folders:
        p = msnoise.MSNoiseProject.from_current(folder)
        p.run_workflow()


Entry levels
------------

A project archive is created at a specific *entry level* — the lowest
pipeline step whose outputs are included.

================  ===========================================  ===========================
Level             What is bundled                              Resume from …
================  ===========================================  ===========================
``preprocess``    Preprocessed waveforms                       ``cc`` onwards
``psd``           PSDs + PSD RMS                               PSD plots / notebooks
``cc``            Raw CCF NetCDFs                              ``stack`` + ``refstack``
``stack``         Stacked CCFs + reference stacks              ``mwcs``, ``stretching``, ``wavelet``
``mwcs``          MWCS + DTT outputs                           ``mwcs_dtt_dvv``
``stretching``    Stretching outputs                           ``stretching_dvv``
``wavelet``       WCT + WCT-DTT outputs                        ``wavelet_dtt_dvv``
``dvv``           Final dv/v aggregates + per-pair series      Notebooks only
================  ===========================================  ===========================

``stack`` and ``refstack`` outputs are always bundled together.

Exporting a project archive
----------------------------

Run from the project root after the pipeline has finished::

    msnoise project export --level stack --output /data/level_stack.tar.zst

The command prints the archive SHA-256 to paste into ``bundle_pointer.yaml``.
The archived ``project.yaml`` is exported from the project database at that
moment; the outputs are stored under ``OUTPUT/``.

Python equivalent::

    from msnoise.core.project_io import export_project
    sha = export_project("/path/to/project", "stack", "/data/level_stack.tar.zst")

Importing a project archive
----------------------------

Download, verify, extract, and initialise the database in one step::

    msnoise project import \
        --from bundle_pointer.yaml \
        --level stack \
        --project-dir ./my_project \
        --with-jobs

``--with-jobs`` reconstructs ``flag=D`` jobs from the ``_output/`` tree so
the pipeline can be resumed immediately afterwards::

    msnoise new-jobs --after refstack   # printed by the import

Reading results without a database
------------------------------------

:meth:`MSNoiseProject.list` is always filesystem-based — no database needed::

    project = MSNoiseProject.from_project_dir("/path/to/extracted")
    results = project.list("stack")

    for result in results:
        print(result.lineage_names)   # ['preprocess_1', ..., 'stack_1']
        ds = result.get_ccf(component="ZZ", mov_stack=("1D", "1D"))

    # Traverse to child steps (folder scan, no DB)
    for result in results:
        for branch in result.branches():
            print(branch.category, branch.lineage_names[-1])

Resuming the pipeline
----------------------

``msnoise project import --with-jobs`` (above) is the CLI way. In Python::

    project = MSNoiseProject.from_archive("level_stack.tar.zst",
                                          project_dir="./my_project")
    project.init_db(with_jobs=True)
    db = project.db   # SQLAlchemy session now available
'''
