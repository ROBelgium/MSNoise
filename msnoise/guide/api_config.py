# Documentation module: the text below is the page "Configuration API" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.core.config

Configuration: parameter sets, typed values, project YAML.

Parameters live in the ``config`` table, one row per (category, set_number,
name). Defaults, types, choices and help come from
``msnoise/config/config_<category>.csv``. ``global`` has one set; every other
category can have several (``mwcs_1``, ``mwcs_2``...).

- read: :func:`get_params` (all categories, layered) and
  :func:`get_merged_params_for_lineage` (the parameters a lineage sees: each
  step contributes its own set); :func:`get_config` for one value.
- write: :func:`set_config_value` validates (type, choices, components,
  rates, ``mov_stack`` syntax) before storing; :func:`cast_config_value`
  turns a stored string into its Python value.
- sets: :func:`create_config_set`, :func:`copy_config_set`,
  :func:`delete_config_set` (``cascade`` also removes the step, its links,
  scopes and jobs; result files stay).
- project files: :func:`export_project_to_yaml` /
  :func:`create_project_from_yaml` (parameters that differ from the
  defaults, the workflow ``after:``/``via:`` links, stations, data sources).
- plot names: :func:`lineage_to_plot_tag`, :func:`build_plot_outfile`.
'''
