"""MSNoise user guides, as Python modules.

Each module holds one page of the documentation in its docstring, so that the
guides ship with the package and can be read, searched and edited next to the
code they describe (``help(msnoise.guide.concepts)``):

- :mod:`~msnoise.guide.installation` — install MSNoise and a database.
- :mod:`~msnoise.guide.getting_started` — a first project in 10 steps.
- :mod:`~msnoise.guide.migration_1x` — coming from MSNoise 1.x.
- :mod:`~msnoise.guide.concepts` — config sets, steps, lineages, jobs, output
  paths, time labels, whitening.
- :mod:`~msnoise.guide.config_sets` — a multi-branch project, step by step.
- :mod:`~msnoise.guide.stations` — managing stations.
- :mod:`~msnoise.guide.fdsn_download` — downloading waveforms from FDSN/EIDA.
- :mod:`~msnoise.guide.recipes` — how-to recipes.
- :mod:`~msnoise.guide.plots` — the plot commands.
- :mod:`~msnoise.guide.troubleshooting` — when something goes wrong.
- :mod:`~msnoise.guide.web_interface` — the web interface.
- :mod:`~msnoise.guide.database` — databases and performance.
- :mod:`~msnoise.guide.physics` — from noise to dv/v: what the processing assumes.
- :mod:`~msnoise.guide.glossary` — the terms used everywhere.
- :mod:`~msnoise.guide.writing_docs` — where the documentation lives, how to write it.

The pages are reStructuredText rendered by Sphinx (``doc/`` holds one-line
``automodule`` stubs).
"""
