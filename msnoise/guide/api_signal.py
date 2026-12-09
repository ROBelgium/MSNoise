# Documentation module: the text below is the page "Signal API" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.core.signal

Signal processing used by the workers: stacking, gaps, wavelets, PSD.

- stacking: :func:`stack` (linear, phase-weighted ``pws``, time-frequency
  ``tfpws``), :func:`rolling_stack` (moving stacks), :func:`wiener_filt`
  (2-D Wiener denoising of the CCF image)
- preprocessing helpers: :func:`winsorizing`, :func:`getGaps`,
  :func:`check_and_phase_shift`,
  :func:`preload_instrument_responses`
- wavelet coherence (WCT): :func:`xwt`, :func:`apply_wct`,
  :func:`compute_wct_dtt`, :func:`get_wct_avgcoh`
- coherence and windows: :func:`getCoherence`, :func:`get_window`,
  :func:`nextpow2`
- PSD RMS: :func:`psd_rms`, :func:`psd_df_rms`

The cross-correlation itself and MWCS are in :mod:`msnoise.core.compute`.
'''
