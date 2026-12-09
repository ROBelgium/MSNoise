# Documentation module: the text below is the page "Results I/O API" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.core.io

Reading and writing results (NetCDF via xarray).

Every result is a NetCDF file under ``OUTPUT/<lineage>/_output/``, named
by moving stack, component and pair::

    <lineage>/_output/<mov_stack>/<comp>/<sta1>_<sta2>.nc   (stacks, MWCS, dt/t...)
    <lineage>/_output/REF/<comp>/<sta1>_<sta2>.nc           (references)
    <lineage>/_output/daily/<comp>/<sta1>_<sta2>/<day>.nc   (daily CCFs)

Each ``xr_save_*`` has an ``xr_get_*`` / ``xr_load_*`` counterpart that takes
the same (root, lineage, pair, component, mov_stack) arguments and raises
``FileNotFoundError`` when the result does not exist. Writers merge with an
existing file (new times replace old ones), so recomputing a day updates it
in place.

- CCFs: :func:`xr_save_ccf`, :func:`xr_get_ccf`, daily: :func:`xr_save_ccf_daily`,
  references: :func:`xr_save_ref`, :func:`xr_get_ref`
- dv/v methods: MWCS (:func:`xr_save_mwcs`), dt/t (:func:`xr_save_dtt`),
  stretching (:func:`xr_save_stretching`), wavelet (:func:`xr_save_wct`,
  :func:`xr_save_wct_dtt`)
- network dv/v: :func:`aggregate_dvv_pairs` (statistics over pairs, used
  by the ``*_dvv`` steps), :func:`xr_save_dvv_agg`, :func:`xr_get_dvv_agg`
- PSD: :func:`xr_save_psd`, :func:`xr_load_psd`, :func:`xr_save_rms`
'''
