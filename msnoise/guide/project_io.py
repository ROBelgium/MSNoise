# Documentation module: the text below is the page "Project import and export" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.core.project_io

Low-level I/O helpers for MSNoise project archives.

A *project archive* is a ``.tar.zst`` file containing a full MSNoise project
at a given pipeline level (preprocess / cc / stack / dvv …).  It is distinct
from an :class:`~msnoise.results.MSNoiseResult` *result bundle* (single
lineage, ``params.yaml`` + ``_output/``).

This module handles filesystem operations (extract, export, checksum, job
reconstruction).  Higher-level logic lives in :mod:`msnoise.project`.

Archive format
--------------

Every ``.tar.zst`` archive has this internal layout::

    meta.yaml              ← {entry_level, msnoise_version, created_at, project_name}
    MANIFEST.json          ← {path: {sha256, size_bytes}} for every file
    project.yaml           ← full config, exported from the database
                             (global_1.output_folder: OUTPUT)
    OUTPUT/<lineage>/_output/...   ← outputs of the level's steps

Extracting several levels into the same folder gives one project: their
``_output/`` folders never overlap.

``bundle_pointer.yaml`` format
-------------------------------

::

    msnoise_version_min: "2.0.1"
    created_at: "2026-04-01"
    levels:
      stack:
        description: "Stacked CCFs + refstacks for all filter sets"
        url: "https://ftp.seismology.be/msnoise/study/level_stack.tar.zst"
        sha256: "a1b2c3d4…"
        size_gb: 6.8
      dvv:
        description: "Final DVV aggregates and per-pair series"
        url: "https://zenodo.org/record/XXXXXXX/files/level_dvv.tar.zst"
        sha256: "d4e5f6…"
        size_gb: 0.3

``url`` must be a plain HTTPS URL; ``sha256`` is the hash of the
``.tar.zst`` file itself (printed by :func:`export_project` on completion).

Typical workflow
----------------

Export::

    from msnoise.core.project_io import export_project
    sha = export_project("/path/to/project", "stack", "/data/level_stack.tar.zst")
    # prints sha256 — paste into bundle_pointer.yaml

Import (Python)::

    from msnoise.core.project_io import import_project_archive
    root = import_project_archive("bundle_pointer.yaml", "stack", "./my_project")

Import (CLI)::

    msnoise project import --from bundle_pointer.yaml --level stack \
        --project-dir ./my_project --with-jobs
'''
