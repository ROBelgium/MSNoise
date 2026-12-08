# Documentation module: the text below is the page "Delays and the dt/t fit"
# of the MSNoise documentation (rendered by Sphinx automodule).
r'''.. _methods_fits:

Delays and the dt/t fit
=======================

MWCS measures dv/v in two stages: a delay per lag window (from the phase of
the cross-spectrum), then a straight line through the delays against lag.
This page explains both, and why the line is fitted with Huber weights
rather than plain least squares. Step pages: :ref:`step_mwcs`,
:ref:`step_mwcs_dtt`. Figures: :doc:`notebooks/nb_methods_statistics`.

The delay of one window
-----------------------

A window of the current CCF, delayed by :math:`\delta t` relative to the
same window of the reference, has a cross-spectrum

.. math::

    X(f) = R(f)\,C^*(f) = |X(f)|\, e^{i\phi(f)}, \qquad
    \phi(f) = 2\pi f\,\delta t ,

whose phase grows linearly with frequency. :math:`\delta t` is the slope of
:math:`\phi` against :math:`2\pi f` over the band (:footcite:t:`Poupinet1984`,
:footcite:t:`Clarke2011`). Noise scatters the phase; each frequency is
weighted by its coherence :math:`C(f)` (smoothed :math:`|X|` over the
smoothed powers), as frequencies with little shared energy have nearly
random phase.

Two ways of fitting :math:`\phi(f)` (:confval:`mwcs.mwcs_delay`):

- ``unwrap`` (MSNoise < 2.0): unwrap the phase in the band, then weighted
  least squares. Valid while :math:`|\delta t| < 1/(2 f_{min})`; one bad
  frequency shifts all the next ones by :math:`2\pi`.
- ``coherent`` (default): maximise the weighted coherent sum
  :math:`\mathrm{Re}\sum_j w_j^2 e^{i(\phi_j - 2\pi f_j \delta t)}` over
  :math:`\delta t` (grid, then Gauss–Newton). No unwrapping, so no cycle
  slips at low coherence.

The error of :math:`\delta t` is that of the weighted slope, corrected for
the correlation of neighbouring frequency bins (see :ref:`methods_errors`).

The dt/t line
-------------

For a uniform relative velocity change, the delay grows with lag:

.. math::

    \delta t(t) = \frac{\delta t}{t}\, t + a, \qquad
    \frac{dv}{v} = -\frac{\delta t}{t} .

The intercept :math:`a` is a constant delay of the whole trace: a clock
error of one of the stations, which does not grow with lag
(:confval:`mwcs_dtt.dtt_fit`; MSNoise stores ``m``, ``a`` and the slope
through the origin ``m0``). Windows are kept if they lie in the lag window,
have a coherence above :confval:`mwcs_dtt.dtt_mincoh`, an error below
:confval:`mwcs_dtt.dtt_maxerr_cycles` of a period and
:math:`|\delta t/t| \le` :confval:`mwcs_dtt.dtt_maxdtt`. Each window has the
weight :math:`w = 1/\sigma`, its error.

Least squares and Huber
-----------------------

Weighted least squares minimises :math:`\sum_i \left(w_i r_i\right)^2`,
:math:`r_i` the residuals. One window far from the line (a late window near
the noise level, a cycle slip) has a large squared residual and pulls the
slope. The Huber loss (:footcite:t:`Huber1964`) is quadratic near the line
and linear beyond :math:`k s`:

.. math::

    \rho(u) = \begin{cases} u^2/2 & |u| \le k \\
                             k|u| - k^2/2 & |u| > k \end{cases},
    \qquad u = \frac{w_i r_i}{s},

with :math:`s` a robust scale of the weighted residuals (the scaled median
absolute deviation, :math:`1.4826\,\mathrm{MAD}`) and :math:`k = 1.345`:
the value that keeps 95 % of the efficiency of least squares when the
residuals are Gaussian. The minimum is found by iteratively reweighted least
squares: each window's weight is multiplied by
:math:`\min(1,\ k s / |w_i r_i|)` and the line is fitted again (10
iterations). Windows within :math:`k s` of the line keep their full weight;
the others are down-weighted in proportion to their distance, never removed.

The error of the slope is the sandwich (robust) estimate
:math:`s^2 A^{-1} B A^{-1}\,n/(n-p)`, with
:math:`A = \sum \psi'(u)\,x x^T` and :math:`B = \sum \psi(u)^2\, x x^T`
(:math:`\psi = \rho'`, :math:`x` the weighted regressors): it stays valid
when the residuals are not Gaussian.

.. figure:: /.static/methods/fits.png
   :width: 100%
   :alt: Left: MWCS delays against lag with three outliers at late lags, a
         least-squares line pulled by them and a Huber line through the
         others. Right: the Huber weight factor, 1 within ±1.345 and
         decreasing as 1/|u| beyond.

   Left: delays of 40 windows (dv/v = +0.2 %, clock error 0.05 s), three
   of them off the line, at late lags. Least squares: dv/v = +0.16 ± 0.04 %,
   clock +0.058 s; Huber: +0.195 ± 0.010 %, +0.051 s (truth +0.2 %,
   +0.05 s).
   Right: the Huber weight factor against the scaled residual.

On synthetic codas with noise, Huber keeps the slope within 0.91–1.03 of the
truth down to SNR 0.7, where least squares with the 1.x settings falls to
0.58 (:ref:`benchmarks`, Benchmark 05). Least squares remains available
(``dtt_fit = ls``).

The WCT fits its delays the same way at each frequency, with the phasor fit
where the delays can wrap (:ref:`methods_phasor`).

.. footbibliography::
'''
