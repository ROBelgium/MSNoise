# Documentation module: the text below is the page "Error bars" of the MSNoise
# documentation (rendered by Sphinx automodule).
r'''.. _methods_errors:

Error bars
==========

Every dv/v value of MSNoise comes with an error: the standard deviation of
that value if the measurement were repeated with new noise. It weights the
pairs in the network average (:confval:`mwcs_dtt_dvv.dvv_weighted_mean`) and
tells whether a change is significant. This page gives the model of each
method and how it was checked. Figures:
:doc:`notebooks/nb_methods_statistics`.

The common problem: correlated samples
--------------------------------------

A regression error assumes independent samples. The samples of a CCF are
not: neighbouring frequency bins share energy through the taper and the
smoothing, neighbouring lags through the band limit and the wavelet. With
:math:`n` samples of which only :math:`N` are independent, the regression
error is too small by about :math:`\sqrt{n/N}`, and the scatter of the
residuals is underestimated by :math:`(N-1)/N`. Each method corrects for
both, with no constant fitted to data.

MWCS
----

The delay of one window is the slope of the phase against frequency over
:math:`n` band bins (:ref:`methods_fits`). Two kernels correlate the bins:
the taper (85 % cosine, zero-padded :math:`p` times) and the Hann smoothing
of the cross-spectrum (half-width :math:`h`). Their equivalent widths, in
bins, add in quadrature:

.. math::

    B = \sqrt{(1.74\,p)^2 + (4h/3)^2},

1.74 being :math:`n\sum w^4/(\sum w^2)^2` for the taper and :math:`4h/3`
the equivalent width of ``hann(2h+1)``. The variance of the slope is
multiplied by

.. math::

    B\,\min\!\left(\frac{n-1}{n-B},\ 2\right),

the second factor correcting the residuals of :math:`n/B` independent bins
(bounded at 2 for bands with few independent frequencies). Calibrated on the
mean of the squared errors (Monte Carlo, synthetic coda, SNR 2, windows
4–30 s, :math:`h` 0–20, :math:`p` 2–10): reported / actual variance 1.04
(median; 0.55–1.28). The window errors then weight the dt/t fit, whose
sandwich error accounts for the overlap of the windows.

The band of one window holds :math:`K = (f_{max}-f_{min})\,T`
independent frequencies (:math:`T` = :confval:`mwcs.mwcs_wlen`). Below
:math:`K` = 2.5 the window delays skip cycles: dv/v falls to 0.15–0.8 of the
truth on synthetics and the errors are 1.5–20 times too small;
``msnoise config check`` reports it as an error (a warning below 5).

Stretching
----------

The error of the stretching factor follows from the correlation
coefficient :math:`X` between the stretched reference and the current CCF
(:footcite:t:`Weaver2011`, eq. 20):

.. math::

    \sigma_\varepsilon = \frac{\sqrt{1 - X^2}}{2X}
        \sqrt{\frac{6\sqrt{\pi/2}\; T}{\omega_c^2\, I}}, \qquad
    I = 3 \int_\text{window} t^2\, \frac{e(t)}{\bar e}\, dt,

:math:`\omega_c` the central angular frequency, :math:`T` the inverse of the
bandwidth, :math:`e(t)` the energy envelope of the reference in the lag
window. Before 2.0 the error was the half-width of the correlation peak: a
resolution of the grid search, 10–300 times the scatter.

WCT
---

At one frequency the delays are correlated over

.. math::

    \tau = 2.7\,\frac{\sqrt{1 + 4 n_t}}{f}

(the wavelet and the time smoothing :math:`n_t`,
:confval:`wavelet.wct_nt`). The :math:`n` lags fitted hold
:math:`N = n/(\tau f_s)` independent samples; the regression error is
multiplied by :math:`\sqrt{\min(\tau f_s, n)\,N/(N-1)}`. For the band
average, the errors of the frequencies combine as :math:`N_f` independent
values (:ref:`methods_phasor`). Monte Carlo (0.1–1, 0.5–2, 2–8 Hz; SNR
1–10; dv/v 0.01–0.1 %): reported / actual 0.95–1.1, per frequency and for
the band.

Checks
------

.. figure:: /.static/methods/errors.png
   :width: 70%
   :alt: Reported over actual error against SNR for MWCS, stretching and the
         WCT at 0.5 Hz; values between 0.5 and 1.7 around the line at 1.

   Reported error (median) over the actual scatter of the dv/v, 30
   synthetic realisations per SNR. Grey band: 0.8–1.25.
   Stretching is conservative (1.5–1.7); the WCT within 0.9–1.4; MWCS is
   right at SNR 2–5 (1.05–1.2) but about half the scatter at SNR 1 in this
   test (30 realisations: ±15 % on each ratio).

On real data the check is the day-to-day scatter, which also holds real
changes (so it is an upper bound on the noise). On Ridgecrest 2019, 1-day
stacks before the earthquakes, reported error / scatter is 0.86 (WCT), 0.90
(stretching) and 1.59 (MWCS: conservative); in MSNoise 1.x stretching it was
12 (:ref:`comparison`).

.. footbibliography::
'''
