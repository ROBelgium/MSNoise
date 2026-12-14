# Documentation module: the text below is the page "The WCT phasor fit" of the
# MSNoise documentation (rendered by Sphinx automodule).
r'''.. _methods_phasor:

The WCT phasor fit
==================

The wavelet coherence transform (WCT) gives a delay at every lag and every
frequency. At each frequency, dt/t is the slope of those delays against lag.
The delays are phases, so they wrap; the phasor fit takes this into account.
Step pages: :ref:`step_wct`, :ref:`step_wct_dtt`. Figures:
:doc:`notebooks/nb_methods_statistics`.

.. admonition:: Run it yourself: example notebooks
   :class: seealso

   - :doc:`/notebooks/nb_unit_07_wct`
   - :doc:`/notebooks/nb_methods_statistics`

   All the notebooks: :doc:`/notebooks/index`.

Delays from the cross-wavelet transform
---------------------------------------

The continuous wavelet transforms :math:`W_R(t, f)` and :math:`W_C(t, f)` of
the reference and of the current CCF (Morlet wavelet, :math:`\omega_0 = 6`)
are combined, smoothed in time and in scale (:math:`\langle\cdot\rangle`),
into the cross-wavelet spectrum and the coherence
(:footcite:t:`TorrenceCompo1998`, :footcite:t:`Grinsted2004`,
:footcite:t:`Mao2020`):

.. math::

    W_{RC} = \langle W_R W_C^* \rangle, \qquad
    R^2 = \frac{|W_{RC}|^2}{\langle |W_R|^2\rangle\,\langle |W_C|^2\rangle},
    \qquad
    \delta t(t, f) = \frac{\arg W_{RC}}{2\pi f} .

:math:`\delta t` is known modulo one period :math:`1/f`: it wraps at
:math:`\pm 1/(2f)`.

Phase to delay: the frequency of the signal
-------------------------------------------

:math:`\arg W_{RC} / 2\pi f` uses the nominal frequency of the scale. The
signal under the wavelet is not at that frequency: near the band edges its
spectrum is tilted, and the time smoothing weights the lags by the power,
which decays along the coda. The reference is therefore measured against
itself stretched by :math:`10^{-4}`; the ratio of the true to the measured
delay, :math:`\kappa(f, t)` (``KAPPA`` in the WCT files), gives the
effective lag :math:`t/\kappa` that the fit uses (:ref:`step_wct`).
Noise-free synthetics, dv/v 0.05 and 0.3 % (exact band-limited stretch,
4 references):

- nominal frequency: 0.91–0.93 of the true dv/v at the top of the 0.1–1,
  0.5–2 and 2–8 Hz bands; at the bottom 1.02–1.08 (0.5–2, 2–8 Hz) or
  0.90–0.96 (0.1–1 Hz, where the decay of the coda weighs more);
- with :math:`\kappa`: 0.98–1.03 at every frequency of these bands and of
  0.2–6 Hz, except 0.96–0.98 at 0.10–0.13 Hz (a 50-s window holds 5
  periods).

The calibration is per reference: it follows the spectrum of the reference,
not that of each current trace.

Why a straight line fails
-------------------------

A dv/v delays the lag :math:`t` by :math:`-\frac{dv}{v}\,t`. Once
:math:`|dv/v|\,t > 1/(2f)` the measured delay jumps by one period. At 4 Hz
this happens for a dv/v of 0.5 % at 25 s of lag. A straight line through the
wrapped delays returns a much smaller dv/v (often about 0), however robust
the fit.

The phasor fit
--------------

Each delay is turned back into a phase and compared with the phase predicted
by a trial slope :math:`m = \delta t/t`:

.. math::

    J(m) = \sum_i w_i^2 \cos\!\big(2\pi f\,(\delta t_i - m\,t_i)\big),
    \qquad |m| \le \texttt{wct\_maxdtt} .

:math:`J` is the log-likelihood of phases with von Mises noise. A residual
of one period costs nothing (:math:`\cos` is periodic), so wrapped delays fit
as well as unwrapped ones. The weights are the coherence weights
:math:`w = a\sqrt{R^2/(1-R^2)}` (:math:`a` the log-amplitude weight of
:footcite:t:`Mao2020`). :math:`J` has several maxima at low coherence; two
candidates are kept:

1. the maximum nearest the Huber straight-line fit (Newton from it);
2. the global maximum (grid of 8 steps per wrap over
   :math:`\pm\texttt{wct\_maxdtt}`, then Newton).

The global one is used only if :math:`J` is higher by more than the noise of
the difference (:math:`\sqrt{\sum w^4}` times the correlation factor of the
samples). A maximum on the search bound, or residual phases that agree much
worse than the coherence says (an alias of a dv/v beyond the bound), give
NaN. The error is the sandwich estimate (score scatter over curvature).

.. figure:: /.static/methods/phasor.png
   :width: 100%
   :alt: Left: wrapped WCT delays against lag forming a saw-tooth; the
         straight-line fit is nearly flat, the phasor fit and its copies
         shifted by one period follow the teeth. Right: J(m) against trial
         dv/v with its maximum at the truth.

   Left: delays at 0.8 Hz for dv/v = +2 % (wrapped from the lag 16 s on).
   Straight line (Huber): +0.29 %; phasor: +2.04 ± 0.03 %.
   Right: :math:`J(m)` normalised; its maximum is at the truth.

:confval:`wavelet_dtt.wct_fit` = ``auto`` uses the phasor fit where a delay
within ``wct_maxdtt`` can wrap (:math:`\texttt{wct\_maxdtt}\cdot t_{max} f
\ge 0.5`) and the Huber line elsewhere. On synthetics (2–8 Hz, a 60-period
window) a dv/v of 1 % is recovered at 0.98–1.00 by the phasor fit, about 0
by straight lines.

From frequencies to one dv/v
----------------------------

The WCT gives one dt/t per frequency; the band value is their mean or median
(:ref:`step_wct_dtt`). Neighbouring frequencies are not independent: a
Morlet wavelet (:math:`\omega_0 = 6`) is correlated over 0.46 in
:math:`\ln f`, widened by the scale smoothing :math:`n_s`
(:confval:`wavelet.wct_ns_octaves`). The band holds

.. math::

    N_f = \frac{\ln(f_{max}/f_{min})}{\sqrt{0.46^2 + (n_s \ln 2)^2}}

independent frequencies, which sets the error of the band average
(:ref:`methods_errors`). It depends on the band and the smoothing, not on
the grid (:confval:`wavelet.wct_vpo`). Monte Carlo, 0.1–1 Hz, SNR 3: rms
band error / scatter of the band mean 1.00, 0.96, 0.97, 1.00 and 1.12 for
:math:`n_s` = 0, 0.3, 0.6, 1 and 1.5 octaves, the same at 8 and 12 voices
per octave. Without the :math:`n_s` term it would be 0.75 at 1 octave. A dv/v that varies with frequency (depth) is
resolved over about one independent frequency (0.66 octave at the
defaults).

.. footbibliography::
'''
