.. _methods:

How dv/v is measured
====================

The statistics behind the dv/v values of MSNoise 2.0: how delays are fitted,
where the error bars come from, and when a day is set to NaN. Each page has
the equations, the references and figures made on synthetics of known dv/v
(:doc:`notebooks/nb_methods_statistics`). The step pages give the
parameters; :doc:`benchmarks` shows each step on known inputs.

.. admonition:: Run it yourself: example notebooks
   :class: seealso

   - :doc:`/notebooks/nb_methods_statistics`
   - :doc:`/notebooks/nb_unit_08_dvv_methods`
   - :doc:`/notebooks/nb_unit_07_wct`

   All the notebooks: :doc:`/notebooks/index`.

.. toctree::
   :maxdepth: 1

   methods_fits
   methods_phasor
   methods_errors
   methods_tests
   methods_whitening

.. _test_data:

How the numbers in this documentation were obtained
---------------------------------------------------

*Synthetics*: correlations from :mod:`msnoise.demo.synth` (band-limited
coda with an exponential decay, a known stretch, band-limited noise at a
given signal-to-noise ratio in the lag window), 60–480 realisations per
case.

*Real data* (the test data): two weeks of 1-day and 5-day stacks of five
stations in California (2019, 0.5–2 Hz, before a large earthquake), with a known
dv/v (a 0.3 % sine over the period) added to the stacks. The dv/v measured
with and without it gives the recovered fraction. This tests the
measurement, not the medium: stretching the whole correlation also
stretches what does not come from the medium.

The numbers hold for these tests; other data, bands or windows can give
other values. The synthetic tests are in the notebooks of the documentation.
