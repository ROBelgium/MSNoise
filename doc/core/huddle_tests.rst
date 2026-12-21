Huddle tests: self-noise and sensor responses
=============================================

.. warning::

   **Experimental.** New in MSNoise 2; checked on synthetic batches and on
   one co-located set (IU.TUC 00/10/60, STS-6A, STS-2.5, STS-1). Defaults and
   outputs may change. Cross-check with the USGS ASL Sensor Test Suite
   (doi:10.5066/P9XXBOVR) before publishing.

:func:`msnoise.core.huddle.huddle` takes an ObsPy Stream of N co-located
sensors (``NET.STA.LOC`` each; Z/N/E or Z/1/2; same or different gains,
models or brands) and returns, per sensor and component:

- the self-noise (Sleeman, van Wettum & Trampert 2006; with N > 3, the
  median over all triplets; optional one-factor model using all sensors at
  once), as percentiles over windows and from the window-averaged
  cross-spectra (``selfnoise_mean``, the least biased curve);
- the relative response (amplitude, phase) and coherence against a
  reference sensor;
- the relative gain in the microseism band (Ringler et al. 2015), from the
  coherent part and from the PSD ratio, with its spread over windows;
- the relative azimuth of the horizontals (Ringler et al. 2021); horizontals
  are rotated before the estimates, since misalignment leaks the common
  signal into the self-noise (Gerner & Bokelmann 2013).

:func:`msnoise.core.huddle.fit_batch` then fits each sensor's deviation from
its own nominal poles and zeros (gain, long-period corner and damping, and
a time delay), coarse grid search then least squares with 99 % intervals
(Ringler et al. 2012), and :func:`msnoise.core.huddle.batch_stats` compares
the batch (robust spread, outliers). Different models are fitted on their
own nominal responses (from the inventory).

Practice built in
-----------------

- Several days, 4 h windows with 50 % overlap (Ringler et al. 2021).
- The cross-spectra are averaged over 1/8 octave **before** the ratios:
  per-window estimates from a few Welch averages are biased low (about
  −20 % with 7 averages, in the synthetic tests).
- Acceleration PSDs (dB re 1 (m/s²)²/Hz) and NLNM/NHNM when an inventory is
  given; counts otherwise.
- Coherent noise (tilt, temperature, pressure) is not self-noise but cannot
  be separated from it: the horizontals of shallow sensors show tilt as
  self-noise. Under a strong microseism the estimate is limited by the
  precision of the cancellation, not by the sensors.
- The long-period corner is fitted only when the coherent band reaches it;
  otherwise it stays nominal (``corner_fitted`` False).
- The ``delay`` parameter catches timing or digitizer-filter delays that the
  metadata do not match (IU.TUC.10 LH: 1.076 s against 00 in March 2025,
  while the raw data are aligned).

Example
-------

.. code-block:: python

    from obspy import read, read_inventory
    from msnoise.core.huddle import huddle, fit_batch
    from msnoise.plots.huddle import plot_selfnoise, plot_relative

    st = read("huddle/*.mseed")
    inv = read_inventory("huddle.xml")
    ds = huddle(st, inventory=inv, ref="XX.REF.00")   # xarray Dataset
    plot_selfnoise(ds)
    plot_relative(ds, "Z")
    fits, (summary, flagged) = fit_batch(ds, inventory=inv, component="Z", fmax=10)

References
----------

- Holcomb, L. G. (1989). A direct method for calculating instrument noise
  levels in side-by-side seismometer evaluations. USGS Open-File Report
  89-214.
- Sleeman, R., van Wettum, A. & Trampert, J. (2006). Three-channel
  correlation analysis. BSSA 96(1), 258–271.
- Ringler, A. T. & Hutt, C. R. (2010). Self-noise models of seismic
  instruments. SRL 81(6), 972–983.
- Ringler, A. T., Hutt, C. R., Aster, R., Bolton, H., Gee, L. S. & Storm, T.
  (2012). Estimating pole-zero errors in GSN-IRIS/USGS network calibration
  metadata. BSSA 102(2), 836–841.
- Gerner, A. & Bokelmann, G. (2013). Instrument self-noise and sensor
  misalignment. Adv. Geosci. 36, 17–20.
- Ringler, A. T., Storm, T., Gee, L. S., Hutt, C. R. & Wilson, D. (2015).
  Uncertainty estimates in broadband seismometer sensitivities using
  microseisms. J. Seismol. 19(2), 317–327.
- Tasič, I. (2020). Estimating "noise-floor PSD" by using two or three
  collocated seismometers. Acta Geod. Geophys. 55, 437–449.
- Ringler, A. T. et al. (2021). Pure Appl. Geophys.,
  doi:10.1007/s00024-021-02895-9.

API
---

.. automodule:: msnoise.core.huddle
   :members:

.. automodule:: msnoise.plots.huddle
   :members:
