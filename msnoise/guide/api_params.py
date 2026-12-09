# Documentation module: the text below is the page "Parameters API" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.params

Parameters of a lineage: ``params.<category>.<name>``.

:class:`MSNoiseParams` holds the parameters of every step of a
:term:`lineage`, one namespace per category, so names shared by categories
(``freqmin`` in ``filter`` and in ``mwcs``) never collide. Workers receive one
per batch (``batch["params"]``); plugins and notebooks get one from
:func:`~msnoise.core.config.get_params` (global only),
:func:`~msnoise.core.config.get_merged_params_for_lineage`, or
``MSNoiseResult.params``.

.. code-block:: python

    params.cc.maxlag            # float
    params.filter.freqmin       # not params.mwcs.freqmin
    params.mwcs_dtt.dtt_minlag
    params["mwcs"]              # the layer of one category
    params.category             # innermost category, e.g. "mwcs_dtt_dvv"
    params.category_layer       # its layer

    params.to_yaml("run_params.yaml")          # what a run used
    p2 = MSNoiseParams.from_yaml("run_params.yaml")

Every name is a parameter of :ref:`config_reference`
(:confval:`mwcs_dtt.dtt_minlag` …).
'''
