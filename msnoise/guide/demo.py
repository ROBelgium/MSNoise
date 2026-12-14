# Documentation module: the text below is the page "Benchmarks and synthetics" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.demo

.. _benchmarks:

Benchmarks: what each step does
===============================

MSNoise turns raw records into dv/v through a chain of processing steps.
Each step is a piece of mathematics with parameters. A benchmark notebook
feeds one step an input whose answer is known, runs the functions the
workflow step runs, and compares the output with the answer, in a figure
and in numbers.

.. admonition:: Run it yourself: example notebooks
   :class: seealso

   - :doc:`/notebooks/nb_unit_01_preprocessing`
   - :doc:`/notebooks/nb_unit_02_cross_correlation`
   - :doc:`/notebooks/nb_unit_04_moving_stacks`
   - :doc:`/notebooks/nb_unit_05_mwcs`
   - :doc:`/notebooks/nb_unit_06_stretching`
   - :doc:`/notebooks/nb_unit_07_wct`
   - :doc:`/notebooks/nb_unit_08_dvv_methods`
   - :doc:`/notebooks/nb_unit_09_rolling_reference`
   - :doc:`/notebooks/nb_unit_10_psd`
   - :doc:`/notebooks/nb_unit_11_autocorrelation`
   - :doc:`/notebooks/nb_unit_99_end_to_end`

   All the notebooks: :doc:`/notebooks/index`.

You can also use the notebooks to try your parameters before running a
project: change a value and see what happens to a known signal.

Every notebook has the same plan:

1. What the step does: the equations and the parameters involved.
2. The known answer: the input, and the output it must give.
3. Run: the MSNoise functions (or the MSNoise workflow itself), with the
   default parameters (:func:`msnoise.demo.defaults`).
4. Output against the truth: figures and a table (slope, RMS, correlation,
   from :mod:`msnoise.demo.metrics`).
5. Parameter sweeps: what changes when a parameter changes.
6. Try it: what to change next.

.. contents:: On this page
    :local:
    :depth: 1

The notebooks
-------------

.. list-table::
   :header-rows: 1
   :widths: 6 22 38 34

   * - Benchmark
     - Steps
     - Known input
     - What is checked
   * - 01
     - ``preprocess``
     - Same ground motion at two stations, one 13 ms late, with a gap
     - Same sample grid, zero delay, gap filled, amplitudes kept
   * - 02
     - ``preprocess``, ``cc``, ``stack`` (workflow)
     - Records whose cross-correlations converge to chosen Green's
       functions, with transients and local noise
     - CCF against the Green's function for 4 ``cc`` set-ups
       (normalisation, whitening, PCC)
   * - 03 (:doc:`Tutorial 2 </notebooks/nb_tutorial_stacking>`, section 1b)
     - ``stack``, ``refstack`` (``stack_method``)
     - N noisy copies of a Green's function
     - SNR and fidelity against N, a transient
   * - 04
     - ``cc``, ``stack`` (workflow)
     - A different dv/v every day
     - Content and time label of moving stacks (1D, 2D, 12h)
   * - 05
     - ``mwcs``, ``mwcs_dtt``
     - Stretched reference with a clock error
     - Delays per window, dt/t slope and intercept, low-SNR attenuation
   * - 06
     - ``stretching``
     - Stretched reference
     - Correlation curve, error, resolution, clock and spectral changes
   * - 07
     - ``wavelet``, ``wavelet_dtt``
     - Stretched reference
     - Coherence, delays and dv/v per frequency, smoothing
   * - 08
     - The three dv/v methods, ``*_whiten``
     - dv/v series in noise; a spectral change and no dv/v
     - Amplitude and scatter per method, spurious dv/v, whitening
   * - 09
     - ``*_dvv`` with a rolling reference
     - Trend, drop, step and recovery
     - Relative measurements and their reconstruction
   * - 10
     - ``psd``, ``psd_rms``
     - White noise and a sine, flat response
     - PSD level in dB, band RMS
   * - 11
     - ``cc``, single-station autocorrelations
     - Independent days of noise, transients, a peaked source
     - Filter ringing, CC against PCC, stable codas that are not the medium
   * - 99
     - The whole workflow
     - Raw archive with a drop and recovery of dv/v
     - Network dv/v of the 3 methods, fixed and rolling references

The notebooks are in :doc:`notebooks/index` (section Benchmarks, files
``nb_unit_*``) and in
the source tree under ``doc/notebooks``. Each runs in a few minutes at most,
with no data to download. Each step page shows its benchmark figure, with
the numbers, under "Check".

What we learnt from them
------------------------

- dv/v signs and units agree across the three methods (Benchmarks 05 to 08).
- At SNR 1 the three methods recover 0.97–1.00 of the dv/v; at SNR 0.5,
  stretching keeps 1.00, MWCS falls to 0.78–0.95 and WCT to 0.89 at
  0.1–1 Hz (tables: :ref:`methods_fits`). Stack long enough.
- A change of the noise spectrum gives a spurious dv/v, largest for
  stretching on a peaked spectrum. Whitening before measuring removes it
  (Benchmark 08).
- The time label of a moving stack is the end of its window (Benchmark 04).
- A rolling reference measures changes relative to the recent past; the
  aggregation steps reconstruct dv/v (Benchmark 09).
- The ``Error`` of stretching is the standard error caused by noise. The
  width of the correlation peak is a resolution, not an error (Benchmark 06).
- PSD-RMS recovers broadband noise levels, not the power of a narrow
  spectral line (Benchmark 10).
- An autocorrelation coda can come from the processing (filter ringing) or
  from the source spectrum: check the noise floor (Benchmark 11).

The building blocks
-------------------

:mod:`msnoise.demo.synth`
    Seeded synthetics with a known answer: dv/v scenarios (step, step and
    recovery, trend, seasonal), Green's functions, stretching, clock
    errors, noise at a given SNR, spectral changes, series of daily CCFs,
    and raw records of several stations written as an SDS archive.
:mod:`msnoise.demo.data`
    A real reference CCF shipped with MSNoise (3C test data;
    :func:`~msnoise.demo.data.build_reference_ccf` rebuilds it) and the
    test datasets (:func:`~msnoise.demo.data.fetch_testdata`).
:mod:`msnoise.demo.dvv`
    dv/v of one trace with each method and the default parameters, to
    compare methods on the same input.
:mod:`msnoise.demo.metrics`
    Recovery slope, RMS, correlation.

.. code-block:: python

    import pandas as pd
    from msnoise.demo import dvv, metrics, synth
    from msnoise.demo.data import reference_ccf

    ref, taxis = reference_ccf("CC")
    days = pd.date_range("2024-01-01", periods=30)
    truth = synth.scenario("step_recovery", days, amplitude=-0.2, tau=5)
    ccfs = synth.ccf_series(ref, taxis, days, truth, snr=2, window=(5, 35))
    est = [dvv.stretching(ref, row, taxis) for row in ccfs.values]
    print(metrics.recovery(truth, est))
'''
