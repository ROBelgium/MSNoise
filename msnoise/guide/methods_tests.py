# Documentation module: the text below is the page "Significance tests" of the
# MSNoise documentation (rendered by Sphinx automodule).
r'''.. _methods_tests:

Significance tests
==================

MWCS and the WCT return a dv/v and an error for any pair of traces, even
when the current CCF has nothing in common with the reference (a station
broken, the wavefield changed after a large earthquake). Their error is then
not much larger than usual, so it does not flag the day. The significance
tests do: they ask whether the phases agree with one dt/t better than those
of an unrelated trace would, and set dv/v to NaN if not. Parameters:
:confval:`mwcs_dtt.dtt_pmax`, :confval:`wavelet_dtt.wct_pmax` (0.05; 0:
no test). Figures: :doc:`notebooks/nb_methods_statistics`.

.. admonition:: Run it yourself: example notebooks
   :class: seealso

   - :doc:`/notebooks/nb_methods_statistics`

   All the notebooks: :doc:`/notebooks/index`.

The score
---------

The coherency :math:`\gamma` (cross-spectrum over the square root of the two
powers) of each MWCS window and frequency bin, or of each WCT lag at one
frequency, is projected on the phase that one trial dt/t :math:`m` predicts:

.. math::

    Z(m) = \sum_{j,k} \mathrm{Re}\left(\gamma_{jk}\,
           e^{-2\pi i f_k m t_j}\right),
    \qquad u = \max_{|m| \le \texttt{maxdtt}} \frac{Z(m)}{\sigma_Z(m)} .

If the current trace shares the reference's waves, delayed by a dv/v, the
phases line up for one :math:`m` and :math:`u` is large. If it does not,
:math:`Z` is a sum of random phases.

The null distribution
---------------------

Under the null hypothesis the current trace is noise independent of the
reference, white over the band. :math:`Z(m)` is then linear in the samples of
that noise, so its variance follows exactly from the reference, the tapers
and the smoothing:

- MWCS: :math:`\mathrm{Var}\,Z = \frac{c}{2}\sum_n |\Psi_n(m)|^2/\sum w^2`,
  :math:`\Psi` built from the reference spectrum of each window, the taper,
  the window overlap and the phase smoothing; :math:`c` (close to 1)
  corrects for the normalisation by the measured current power.
- WCT: the smoothed cross-wavelet spectrum is circular Gaussian, with a
  correlation between lags and frequencies that follows from the Morlet
  wavelet and the time and scale smoothing, and an expected coherence
  :math:`E_0[R^2]` (about 0.45 at the defaults: coherence alone does not
  separate noise from signal).

No constant is fitted to data. The maximum over :math:`m` of a Gaussian
process is tested with the Rice formula (:math:`\lambda_2` the variance of
the derivative of :math:`Z/\sigma_Z`):

.. math::

    p = Q(u) + \frac{e^{-u^2/2}}{2\pi}\int\sqrt{\lambda_2(m)}\,dm .

A time step with :math:`p >` ``pmax`` is NaN.

Calibration
-----------

.. figure:: /.static/methods/tests.png
   :width: 100%
   :alt: Left: fraction of pure-noise days with p at most alpha against
         alpha: on the diagonal up to about 0.5, below it after; a WCT point
         near the diagonal at 0.05. Right: percentage of days kept against
         SNR for MWCS, from about 40 % at SNR 0.25 to 100 % at SNR 1.

   Left: fraction of pure-noise days with :math:`p \le \alpha` (600 MWCS
   traces; WCT: 100 traces at α = 0.05). On the diagonal the test is exact.
   Right: days kept at ``pmax`` = 0.05; pure noise: MWCS 4 %, WCT 3 %. With
   signal, MWCS keeps 42 % of the days at SNR 0.25, 90 % at 0.5, all from
   SNR 1.

- **Exact where it is used.** The Rice formula counts the expected number of
  up-crossings of :math:`u`, an upper bound on the probability of the
  maximum that is exact when the maximum is large (small :math:`p`). On 1000
  noise traces, the MWCS test gives :math:`p \le \alpha` for 0.6, 1.6,
  5.1, 10.3, 19.4 and 29.2 % of them at α = 1, 2, 5, 10, 20 and 30 %. Above
  about 0.5 the bound exceeds the true probability (10–15 % of the noise days
  have :math:`p` = 1). ``pmax`` values up to 0.3 are therefore exact; larger
  ones keep fewer noise days than their value.
- The WCT test keeps 0.7, 2.7 and 14.7 % of 150 noise traces at
  ``wct_pmax`` = 0.01, 0.05 and 0.2: on the conservative side.
- Synthetics, :math:`P(p \le \alpha)` at α = 0.01, 0.05, 0.1, 0.2, 0.5
  (200 traces each, defaults, 4 references). Band-passed white noise:
  0.1–1 Hz 0.1, 5.9, 9.9, 21, 47 % (800 traces); 0.5–2 Hz 1.5, 5.0, 7.5,
  16, 48 %; 2–8 Hz 0, 1.5, 5.5, 12.5, 30 %. A coda independent of the
  reference but with the same envelope (no shared direct wave): 0.1–1 Hz
  1.9, 8.6, 15, 26, 49 % (800 traces); 0.5–2 Hz 0.5, 5.0, 11, 20, 48 %;
  2–8 Hz 0.5, 3.5, 7.5, 14, 37 %. The test is close to exact from 0.5 Hz,
  conservative at 2–8 Hz, and keeps up to 1.7 times α of decorrelated days
  at 0.1–1 Hz (the decaying envelope concentrates the power on fewer lags
  than the white-noise model assumes). Two codas that share their direct
  wave are not a null: the shared pulse is a common signal.
- Synthetics: pure noise keeps 3.5–7 % of the WCT time steps over a wide
  range of settings (0.1–8 Hz, :math:`n_s` 0.3–1, :math:`n_t` 0.1–1, 10–60 s
  windows); SNR ≥ 0.5 keeps 100 %.
- Real data, null: Ridgecrest 2019, each pair given the reference of another
  pair (no shared signal): 4.4 % of the pair-days pass the WCT test.
- Real data, signal: Ridgecrest, 1-day stacks before the earthquakes: 94.6 %
  kept (all the days where stretching gives a value); after the M7.1, 95 %
  NaN (:ref:`recipe_large_earthquake`).

Reading a NaN
-------------

A NaN from the test means: on that day, the current CCF does not agree with
the reference better than unrelated noise would. Causes, in practice: a
change of the noise sources (aftershocks, a storm, a new local source), a
station problem, or a real change of the medium so large that the waveforms
no longer match the reference (then use a reference closer in time,
:ref:`step_refstack`). It is not a measurement of zero dv/v.
'''
