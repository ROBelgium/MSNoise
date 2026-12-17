H/V spectral ratio
==================

Reader: :meth:`msnoise.results.MSNoiseResult.get_hvsr`.

Under the diffuse-field assumption (Sánchez-Sesma et al. 2011) the H/V ratio
of the noise power is

.. math:: H/V(f) = \sqrt{\frac{P_E(f) + P_N(f)}{P_Z(f)}}

with :math:`P_c` the power of component *c*: the spectrum of its
autocorrelation (:func:`~msnoise.core.hvsr.ac_power`) or its PSD in linear
units.

Convention
----------

This is the "total horizontal energy" ratio of Geopsy and hvsrpy
(Sánchez-Sesma et al. 2011, eq. 4). It is √2 times the "squared average"
:math:`\sqrt{(P_E + P_N)/2}/\sqrt{P_Z}` that Geopsy shows by default: divide
by √2 to compare.

Power spectrum of the autocorrelations
--------------------------------------

The autocorrelation of a window is even, so the real part of its FFT is its
power (Blackman–Tukey). The lags (±``cc.maxlag``) are tapered by a Parzen
window: its transform is ≥ 0 (no negative power) and its side lobes decay as
1/f⁴. A Bartlett window (side lobes in 1/f²) leaked the microseism, 10⁴
times stronger than the noise at a few Hz on Z, into the higher bands: on a
synthetic with H/V = 3.5 at 5.5 Hz it gave 2.9, a peak at 0.8 Hz was
flattened, and the result depended on ``maxlag``. With Parzen: 3.4 (the
truth after smoothing), whatever ``maxlag``. A peak of quality *Q* at *f0*
loses < 5 % of its amplitude when ``maxlag`` ≥ 3 Q / f0.

Comparison with Geopsy and hvsrpy
---------------------------------

Geopsy and hvsrpy combine the horizontals at each frequency sample of a
window, before the smoothing. On noise each sample is random, and that
biases their curves up. On Gaussian noise the bias is
exp(½(ψ(2) − ln 2 − ψ(1))) ≈ 1.17 for Geopsy (Konno–Ohmachi on log
amplitudes, its default) and Γ(5/2) / (√2 Γ(3/2)) ≈ 1.06 for hvsrpy (linear
smoothing). MSNoise smooths the power of each component, then takes the
ratio: no bias.

.. list-table:: Benchmark, 120 s windows, all windows kept (H/V in the
   squared-average convention)
   :header-rows: 1

   * - case
     - truth
     - Geopsy 3.5.2
     - hvsrpy 2.1.0
     - MSNoise AC
     - MSNoise PSD
   * - synthetic, 5.5 Hz
     - 3.39
     - 3.98
     - 3.59
     - 3.43
     - 3.46
   * - BE.TGA, 5.5 Hz
     -
     - 3.89 (÷ 1.17: 3.34)
     - 3.54 (÷ 1.06: 3.34)
     - 3.41
     - 3.28
   * - BE.OPT, 0.26 Hz
     -
     - 4.63 (÷ 1.17: 3.97)
     - 4.26 (÷ 1.06: 4.02)
     - 4.05
     - 3.96

The peak frequency is the same with all four. To compare an MSNoise curve
with a Geopsy one, divide MSNoise by √2 and Geopsy by about 1.17.

.. automodule:: msnoise.core.hvsr
   :members:
