# Documentation module: the text below is the page "Demo dv/v API" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.demo.dvv

dv/v of one current trace against a reference, with each MSNoise method.

Thin wrappers around the kernels of the workflow steps, with the MSNoise
default parameters unless given, to compare methods on the same input
(benchmark notebooks). Each returns dv/v in **percent**.

- :func:`mwcs` — ``mwcs`` + ``mwcs_dtt`` (slope ``m``, with intercept).
- :func:`stretching` — ``stretching``.
- :func:`wct` — ``wavelet`` + ``wavelet_dtt``, averaged over the band (as the
  aggregation step with ``dvv_freq_agg=mean``).

``distance`` (km) places the lag window as in the steps: distance /
``*_v`` + ``*_minlag`` for a station pair; ``distance = 0`` is a
single-station pair (window from ``*_ac_minlag``).

``whiten=True`` whitens both traces first, as ``*_whiten=Y`` does in the
steps (:func:`msnoise.core.signal.whiten_ccf`, band = method band).
'''
