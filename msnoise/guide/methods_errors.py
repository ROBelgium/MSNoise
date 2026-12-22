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

.. admonition:: Run it yourself: example notebooks
   :class: seealso

   - :doc:`/notebooks/nb_methods_statistics`
   - :doc:`/notebooks/nb_unit_08_dvv_methods`

   All the notebooks: :doc:`/notebooks/index`.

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

At low SNR the window errors are too small. The error comes from the
residuals around the measured delay; when the noise is strong, some windows
lock on another lobe of the coherent sum and their delay is far off, which
those residuals do not show. For windows above :confval:`mwcs_dtt.dtt_mincoh`
(0.1–1 Hz and 0.5–2 Hz, 6–12 s windows, 200 realisations), rms window error /
std of the delays is 0.9–1.1 at SNR 2–5 but 0.4–0.85 at SNR 0.5–1. The dt/t
errors do not inherit this: the robust fit downweights the far windows and
its error uses the scatter of the window delays. Checked over 300
realisations at the step defaults, rms dt/t error / std of dt/t is 0.9–1.3
at SNR 0.5–5, with and without intercept. At SNR 0.5 the single errors are
less reliable (11–17 % of the values beyond 1.96 errors instead of 5 %) and
only 20–55 % of the days give a value with 12-s windows (coherence, error
and phase-test gates).

The band of one window holds :math:`K = (f_{max}-f_{min})\,T`
independent frequencies (:math:`T` = :confval:`mwcs.mwcs_wlen`). Below
:math:`K` = 2.5 the window delays skip cycles: dv/v falls to 0.15–0.8 of the
truth on synthetics and the errors are 1.5–20 times too small;
``msnoise config check`` reports it as an error (a warning below 5).

Stretching
----------

The noise is what the best stretch leaves, :math:`\mathrm{cur} - X\,\mathrm{ref}`
(:math:`X` the correlation coefficient). Its power spectrum :math:`S_n` is
propagated through the least-squares estimate of the stretch:

.. math::

    \sigma_\varepsilon^2 = \frac{\sum_f |H(f)|^2\, S_n(f)}{X^2 \left(\sum h^2\right)^2},
    \qquad h(t) = \frac{\partial\,\mathrm{ref}}{\partial\varepsilon},

in the lag window (:mod:`msnoise.s10_stretching`). 8 references × 60 noise
realisations per case, rms error over standard deviation:

- 0.1–1 Hz 0.76–1.35, 0.5–2 Hz 0.89–1.09, 2–8 Hz 0.92–1.09, for flat and
  peaked spectra of the coda and of the noise, SNR 1 and 4, one side or both;
- noise that decays with lag like a fast coda (decay time from two thirds to a
  quarter of the window): 0.94 down to 0.56; the noise is taken as constant
  over the window;
- a 2-s window at 2–8 Hz on one side: 0.8–1.1, but 0.3 for a peaked coda at
  SNR 1, where the best stretch skips cycles.

With one side and a narrow spectrum the window holds few independent values:
10–25 % of the dv/v are beyond 1.96 errors, not 5 %.

The best stretch is a value of the grid: step²/12 is added to the variance.
Without it the error was 0.26 of the scatter at SNR 50, and 0 for a stack equal
to its reference, which then took all the weight of a network mean.

Before 2.0 the error was the half-width of the correlation peak: a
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
values (:ref:`methods_phasor`).

Monte Carlo (``wct_codacycles`` 5, ``wct_width`` 30 s in the three bands,
which is its default up to 0.5 Hz; phasor fit, :math:`n_s` 0.6, :math:`n_t` 0.25, 8 voices per octave), dv/v
0.05 %, 3 references × 80 noise realisations, rms of the errors over the
standard deviation of the estimates:

- per frequency: median 1.02–1.20 over 0.1–1, 0.5–2 and 2–8 Hz and SNR 1,
  3 and 10 (range 0.89–1.32). The lowest frequency at SNR 1 is 1.8: at
  0.1 Hz the window holds 5 periods, and a few realisations have a large
  error;
- band mean: 0.95–1.16; band median (error divided by the same
  :math:`\sqrt{N_f}`): 1.0–1.35, on the conservative side.

With one side of the CCF (autocorrelations) a frequency holds one or two
independent delays, and its error scatters by a factor 2 around the right
value. The frequencies with a small residual by chance then took the weight:
band errors of 0.55–0.87 of the scatter at SNR 1–3. In the dv/v step each
error is therefore averaged (geometric mean) with the level expected from the
other times and frequencies of the pair (level per time × level per
frequency). Band error / scatter over 0.1–1 and 0.5–2 Hz, one side: 0.84–1.2 at
SNR 1, 1.0–1.6 at SNR 3–5; two sides: 1.1–1.7. The dv/v scatters 5–20 % less.

.. _methods_errors_reference:

Noise in the reference
----------------------

A reference stacked over a short period is
noisy too. Its noise is the same for every moving stack: it does not
scatter the dv/v curve, it shifts it by an offset fixed for that reference.
Spread of this offset over independent reference noises (% dv/v; MWCS
``m0`` / WCT / stretching, defaults; synthetic codas, lag window 15–45 s,
reference SNR :math:`\rho_{ref}` = std(coda) / std(noise) in the window;
16 (WCT 10) references × 100 (60) moving stacks, ±25 %; almost independent
of the SNR of the moving stacks):

=========  ======================  ======================  ========================
band (Hz)  :math:`\rho_{ref}` 2    5                       10
=========  ======================  ======================  ========================
0.1–1      0.056 / 0.068 / 0.053   0.022 / 0.023 / 0.021   0.010 / 0.007 / 0.010
0.5–2      0.012 / 0.027 / 0.015   0.005 / 0.010 / 0.006   0.002 / 0.005 / 0.003
2–8        0.002 / 0.003 / 0.002   0.001 / 0.001 / 0.001   0.0002 / 0.0003 / 0.0003
=========  ======================  ======================  ========================

That is 0.6–1.3 times the scatter of one moving stack at SNR
:math:`\rho_{ref}`, and it falls about as :math:`1/\rho_{ref}`. The offset cancels
in any change between two dates and averages out over pairs (each has its
own reference); the measured / true dv/v is unchanged within 0.01 for
:math:`\rho_{ref} \ge 5` (0.02–0.05 lower at :math:`\rho_{ref}` 2 and SNR
0.5–1). The errors of each method include the reference noise (they come
from the coherence or the correlation, which both noises lower: reported /
actual error, offset included, 0.9–2.0, as with a noiseless reference), but
treat it as independent from stack to stack. So, with a noisy reference,
the error bars are larger than the day-to-day scatter (2–3 times at
:math:`\rho_{ref}` 2 and SNR 5), and the error of a mean over :math:`N`
stacks of one pair (error / :math:`\sqrt{N}`) misses the offset once
:math:`N` exceeds about :math:`\rho_{ref}^2 / \mathrm{SNR}^2`. With a
rolling reference the reference changes from row to row, and the offset
becomes a scatter correlated over the reference window.

Checks
------

.. figure:: /.static/methods/errors.png
   :width: 70%
   :alt: Reported over actual error against SNR for MWCS, stretching and the
         WCT at 0.5 Hz: solid lines (rms of the errors) between 1.0 and 1.35;
         dashed lines (median error) lower for MWCS at SNR 1.

   Reported over actual error of the dv/v: solid, the rms of the reported
   errors (100 synthetic realisations per SNR, 40 for the WCT); dashed, the
   median error. Grey band: 0.8–1.25.

- rms error / scatter: 1.1–1.3 (MWCS), 1.06 (stretching), about 1.3 (WCT
  at 0.5 Hz) from SNR 1 to 5. A larger error than the scatter is the safe side: it does not
  make a change look significant when it is not.
- Median or rms. An error bar is a standard deviation: what it predicts
  is the *variance* of the values, so it is checked with the rms of the
  errors. At low SNR the MWCS errors are skewed: most days have a small
  error, a few have a large one (windows near the noise level). The *median*
  error is then 0.6 times the scatter at SNR 1 while the rms is 1.2: the
  variance is right, and the network average, weighted by
  :math:`1/\sigma^2`, uses the right weights. On a plot, read a single MWCS
  error bar at low SNR as a typical value, not a bound.

On real data the check is the day-to-day scatter, which also holds real
changes (so it is an upper bound on the noise). On Ridgecrest 2019, 1-day
stacks before the earthquakes, reported error / scatter is 0.86 (WCT), 0.90
(stretching) and 1.59 (MWCS: conservative); in MSNoise 1.x stretching it was
12 (:ref:`comparison`).

.. footbibliography::
'''
