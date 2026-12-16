# Documentation module: the text below is the page "Whitening before dv/v" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _whitening_dvv:

Whitening before dv/v
=====================

With ``mwcs_whiten``, ``stretching_whiten`` or ``wct_whiten`` = Y (off by
default), the REF and every moving stack are whitened just before the dv/v
measurement: each trace is divided, in the frequency domain, by its own
amplitude spectrum, smoothed over ``*_whiten_smooth`` × the band (default
10 %), inside the band of the method (MWCS and WCT bands; the filter band
for stretching).

*Why the result is not changed.* The operator is real and positive at
every frequency (zero phase): a delay or a dilation of the coda is kept
exactly; only the spectral shape is removed.

*Why it helps.*

* MWCS and WCT measure a phase in a short window (taper, wavelet). That
  window mixes neighbouring frequencies; with a peaked or sloped spectrum
  the mix is dominated by the energetic ones, and the phase read at
  frequency *f* belongs to another frequency: dt is underestimated (about
  20 % on synthetic CCFs peaked at 0.17 Hz with 12 s windows). A flat
  spectrum removes this.
* Stretching compares waveforms: a change of the noise spectrum changes
  the dominant period of the coda and looks like a dilation
  :footcite:p:`Zhan2013`. On synthetics, a spectral tilt with no velocity
  change gave ±1 % of spurious dv/v; ±0.01 % once whitened. On real
  correlations with a known dv/v added (:ref:`test data <test_data>`), the
  day-to-day error of stretching fell from 0.17 % to 0.01 %.

.. figure:: /.static/benchmarks/unit_08_spectral_change.png
   :width: 100%
   :alt: Spurious dv/v over 60 days without whitening (left), up to 0.58 % for
         stretching, and with whitening (right), near zero.

   No dv/v, but the noise spectrum tilts with a seasonal cycle over 60 days
   (Benchmark 08). Left: spurious dv/v without whitening, up to 0.579 % for
   stretching. Right: with ``*_whiten = Y``, 0.002 % for stretching, 0.045 % for
   WCT.

*Single-station pairs* (autocorrelations, cross-components): their
zero-lag peak is the source and instrument spectrum, not coda. It is muted
before whitening (lags shorter than ``mwcs_whiten_mute``, the stretching
lag start, or the earliest WCT lag start), otherwise it sets the spectrum
and, whitened, rings into the lag window.

*Limits.* Whitening removes spectral changes that affect the whole coda
alike; changes in the noise source distribution remain
:footcite:p:`Daskalakis2016`. Every frequency of the band gets the same
weight: keep the band where the correlations have signal. Cross-correlations
are often whitened already at the CC step (``whitening``); whitening the
stacks again keeps them flat after stacking and is needed for
autocorrelations, which are never whitened at the CC step.

.. footbibliography::

'''
