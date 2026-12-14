# Documentation module: the text below is the page "From noise to dv/v: the
# physics" of the MSNoise documentation (rendered by Sphinx automodule).
r'''.. _physics:

From noise to dv/v: the physics
===============================

What the processing assumes, and what a dv/v curve can and cannot mean. The
equations of each step are on its page (:ref:`workflow_ccf`,
:ref:`workflow_dvv`).

.. admonition:: Run it yourself: example notebooks
   :class: seealso

   - :doc:`/notebooks/nb_tutorial_preprocessing`
   - :doc:`/notebooks/nb_tutorial_stacking`
   - :doc:`/notebooks/nb_tutorial_cc_pcc`
   - :doc:`/notebooks/nb_unit_08_dvv_methods`

   All the notebooks: :doc:`/notebooks/index`.

Correlations of noise
---------------------

In a diffuse wavefield (waves arriving from all directions with equal energy,
as after many scatterings or from sources all around), the correlation of the
records at two stations A and B converges to the waves that would travel
between them: its time derivative is, up to an amplitude factor and the sign
convention, the difference of the causal and acausal Green's functions,

.. math::

    \frac{d}{d\tau}\, C_{AB}(\tau) \;\propto\; G_{AB}(\tau) - G_{AB}(-\tau)

(:footcite:t:`LobkisWeaver2001`; elastic media: :footcite:t:`Wapenaar2004`;
scattered waves: :footcite:t:`Snieder2004`). Positive lags hold the waves from
A to B, negative lags those from B to A. Ambient seismic noise (oceans at
0.05–1 Hz, human activity and wind above 1 Hz) is not fully diffuse: sources
are uneven and change with the seasons, so the two sides of a CCF differ and
the direct waves can be biased. Long averages, temporal normalisation and
whitening (:ref:`step_cc`) make the CCF closer to the Green's function
(:footcite:t:`ShapiroCampillo2004`, :footcite:t:`Bensen2007`).

For monitoring, the CCF only needs to be stable: the same sources give the
same CCF, and a change of the medium changes it. The coda (late lags) is
more stable than the direct waves when the noise sources move
(:footcite:t:`Hadziioannou2009`), which is why the dv/v steps measure in a lag
window after the direct wave.

Coda-wave interferometry
------------------------

Coda waves have been scattered many times: they sample the medium for a time
:math:`t` (the lag). If the velocity changes by :math:`dv/v` everywhere they
travel, every travel time changes by the same relative amount:

.. math::

    \frac{\delta t}{t} = -\frac{dv}{v}

(:footcite:t:`Snieder2002`, :footcite:t:`Snieder2006`; first applied to
repeated earthquakes by :footcite:t:`Poupinet1984`). The three methods measure
this relative delay:

- **MWCS** (:ref:`step_mwcs`, :ref:`step_mwcs_dtt`): delays in windows, then a
  line :math:`\delta t(t)`;
- **stretching** (:ref:`step_stretching`): the dilation of the whole window
  that matches best;
- **wavelet coherence** (:ref:`step_wct`): delays per frequency and lag, then
  a line per frequency.

The same change seen in the frequency domain: the echoes that make the coda
also make fine fluctuations of the amplitude spectrum, and they move by
df/f = dv/v. **Spectroscopy** (:ref:`step_spectro`, opt-in,
:footcite:t:`SensSchoenfelder2026`) measures that shift after dividing out
the smooth source spectrum.

.. figure:: /.static/diagrams/dvv_methods.svg
   :width: 100%
   :alt: Four panels. MWCS: delays in moving windows, then a line whose slope
         is minus dv/v. Stretching: the trial stretch of the reference that
         correlates best with the current CCF. Wavelet coherence: delays per
         frequency and lag, then a line per frequency. Spectroscopy: the
         spectral fluctuations, divided by the source shape, shift by df/f.

   How the methods measure the change. The current CCF (teal) is the
   reference (navy) after a velocity drop, exaggerated here; in the
   spectroscopy panel the source spectrum changes too.

They agree when the assumptions hold and differ in noise and bias
(:footcite:t:`Yuan2021`, :doc:`/notebooks/nb_unit_08_dvv_methods`).

.. figure:: /.static/benchmarks/unit_08_methods.png
   :width: 100%
   :alt: 60 days of dv/v measured by MWCS, stretching and WCT around a black
         truth curve with a drop of 0.3 % and a recovery.

   The three methods on the same noisy daily CCFs (SNR 3, real reference
   CCF), with a known drop of 0.3 % (Benchmark 08). Slope and RMS against the
   truth: MWCS 0.963 and 0.066 %, stretching 1.031 and 0.047 %, WCT 0.823 and
   0.094 %.

A local change gives a delay that is not proportional to lag: it grows
with the time the waves spend in the changed zone. The measured dv/v is then
an average weighted by the sensitivity of the coda to each place, which
depends on lag, frequency and the scattering of the medium. Early coda is
dominated by surface waves and samples shallow depths; later coda includes
body waves and samples deeper (:footcite:t:`Obermann2013`).

Frequency and depth
-------------------

Surface waves sample to a depth of about a third of their wavelength: lower
frequencies see deeper. A dv/v measured at 0.1–1 Hz (microseism) averages
over kilometres; at 1–10 Hz over tens to hundreds of metres. The frequency
band of the filter and of each method sets where the measurement looks; the
wavelet method gives dv/v per frequency, hence a rough depth profile
(:footcite:t:`Mao2020`).

What changes dv/v
-----------------

dv/v is sensitive to the stress and the fluid content of the rocks. Typical
causes, from small to large:

- temperature (thermoelastic strain, seasonal, shallow) and
  air pressure, tides;
- rain, groundwater level, snow, freezing and thawing (seasonal; often the
  largest signal at high frequency, :footcite:t:`SensSchoenfelder2006`);
- earthquakes: a drop at the shaking (damage) followed by a slow recovery;
- volcanoes: changes before eruptions, from pressurisation
  (:footcite:t:`Brenguier2008`);
- human activity: excavation, pumping, reservoirs.

A dv/v curve is a relative measurement against the :term:`reference`: its
zero is arbitrary (the reference period) and only its changes mean
something. With a :term:`rolling reference` the measurements are differences
between consecutive periods; the aggregate step reconstructs the curve
(:ref:`rolling_reference`).

What is not a velocity change
-----------------------------

- **Clock errors** translate the whole CCF, direct waves included, the
  causal and acausal sides in opposite directions of :math:`|t|`; a velocity
  change stretches both sides alike (:footcite:t:`Stehly2007`). The
  intercept of the MWCS fit and the symmetry of the delays show it.
- **Changes of the noise sources** change the CCF shape and its spectrum:
  decorrelation, and a bias of dv/v when the spectrum changes (seasonal
  microseism). Coherence or correlation coefficients drop; whitening before
  dv/v (:ref:`whitening_dvv`) reduces the spectral bias.
- **Instrument changes** (sensor swap, gain, sampling rate) show as steps:
  check the CCFs (``msnoise cc plot interferogram``) at the dates of station
  maintenance.

.. footbibliography::
'''
