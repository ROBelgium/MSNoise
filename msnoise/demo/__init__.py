# The docstring below is the page "Benchmarks" of the documentation. Its figures
# (doc/.static/benchmarks) come from the published notebooks: see extract.py there.
r""".. _benchmarks:

Benchmarks: what each step does
===============================

MSNoise turns raw records into dv/v through a chain of processing steps.
Each step is a piece of mathematics with parameters. A benchmark notebook
feeds one step an input whose answer is known, runs the functions the
workflow step runs, and compares the output with the answer, in a figure
and in numbers.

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
   * - 03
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
with no data to download. The figures below come from the notebooks as
published with this documentation.

Benchmarks at a glance
----------------------

One figure per notebook, with the numbers it reports. The step pages show
the same figures under "Check".

Benchmark 01: preprocessing
~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. figure:: /.static/benchmarks/unit_01_gap_spectrum.png
   :width: 100%
   :alt: Top: a trace with a 4-second gap filled by a straight line.
         Bottom: amplitude spectra of stations A and B, with the three input
         sines at their true amplitude and no energy above 8 Hz.

   Station B has a 4-s gap (top), shorter than
   :confval:`preprocess.preprocess_max_gap`: it is interpolated. The
   spectra of A and B (bottom) keep the amplitude of the three sines
   (crosses) and have no energy left above
   :confval:`preprocess.preprocess_lowpass` (8 Hz).

Station B starts 13 ms after A. After preprocessing both are on the same
20 Hz grid, and the delay of B against A is 0.15 ms or less at 0.2, 0.5 and
2 Hz (truth 0). Without the sub-sample phase shift it would be about 13 ms,
a clock error in every CCF. :doc:`notebooks/nb_unit_01_preprocessing`

Benchmark 02: cross-correlation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. figure:: /.static/benchmarks/unit_02_ccf_vs_truth.png
   :width: 100%
   :alt: Four panels, one per cc set-up, each with the CCF of S1:S2 in red
         over the true Green's function in grey; the panel without
         normalisation does not match the truth.

   CCF of S1:S2 (20 km apart, 2 km/s, direct waves at ±10 s) for four
   ``cc`` set-ups (red), against the Green's function the records were built
   from (grey).

Correlation with the truth for S1:S2: 0.825 with the defaults (whitening,
clipping at 3 × RMS), 0.017 without temporal normalisation, 0.892 with
one-bit normalisation and 0.832 with PCC. The records carry transients 50
times the noise: without normalisation they dominate the CCF.
:doc:`notebooks/nb_unit_02_cross_correlation`

Benchmark 03: stacking methods
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. figure:: /.static/benchmarks/unit_03_stack_snr.png
   :width: 100%
   :alt: Left: SNR of the stack against the number of traces N for linear,
         pws and tfpws, log-log. Right: correlation of the stack with the
         true waveform against N; linear ends highest.

   SNR of the stack (left) and correlation of its coda with the true
   waveform (right) against the number N of stacked traces, each with an
   SNR of 0.5.

For N = 200: linear SNR 5.8, correlation 0.991; pws SNR 270, correlation
0.903; tfpws SNR 246, correlation 0.904. Phase-weighted stacks remove more
noise but weight the waveform by its coherence, and dv/v is measured on the
waveform. A single transient left in one of 20 traces spoils every stack.
:doc:`notebooks/nb_unit_03_stacking`

Benchmark 04: moving stacks and their labels
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. figure:: /.static/benchmarks/unit_04_labels.png
   :width: 100%
   :alt: A step-shaped black line of daily dv/v, with markers for the
         1-day, 2-day and 12-hour moving stacks placed at the end of their
         windows.

   dv/v of each moving stack, placed at its label, against the daily dv/v
   the records were built with (black, minus the reference).

The label of a moving stack is the end of its window: the 1-day stack
labelled 2024-01-03 holds 2024-01-02. Measured and expected values agree
within 0.01 % for the ``('1D','1D')``, ``('2D','1D')`` and
``('12h','6h')`` stacks. :doc:`notebooks/nb_unit_04_moving_stacks`

Benchmark 05: MWCS and dt/t
~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. figure:: /.static/benchmarks/unit_05_dtt_fit.png
   :width: 100%
   :alt: Delay against lag: blue points used in the fit, grey points
         rejected, a red line with an intercept and an orange dashed line
         through the origin.

   Delays per MWCS window (blue: used, grey: rejected) and the two dt/t
   fits. Truth: dv/v = +0.2 %, clock error 0.05 s.

The fit with an intercept gives m = −0.00178 ± 0.00024 (dv/v = +0.18 %) and
a = 0.052 ± 0.006 s. The line through the origin cannot hold the clock
error: m0 = −0.00277 ± 0.00097.

.. figure:: /.static/benchmarks/unit_05_low_snr.png
   :width: 75%
   :alt: Recovered over true dv/v against SNR for four cases; three stay
         near 1, the MSNoise 1.x settings with an 80-second lag window fall
         to 0.58 at SNR 0.7.

   Recovered over true dv/v against the SNR in the lag window, 40
   realisations per SNR, with a 30-s and an 80-s lag window.

With the defaults the ratio stays between 0.89 and 1.03 down to SNR 0.7.
With the settings of MSNoise 1.x (``mwcs_coh_smoothing = 0``,
``mwcs_delay = unwrap``, ``dtt_fit = ls``) and the 80-s window it falls to
0.85 at SNR 1 and 0.58 at SNR 0.7: windows of pure noise pass the coherence
threshold and pull the fit towards zero. :doc:`notebooks/nb_unit_05_mwcs`

Benchmark 06: stretching
~~~~~~~~~~~~~~~~~~~~~~~~

.. figure:: /.static/benchmarks/unit_06_stretching.png
   :width: 100%
   :alt: Left: reference and current CCF, zero outside the coda window.
         Right: correlation against trial dv/v, a broad peak near 0.2 %.

   Left: reference and current CCF after the coda mask (10 to 40 s, both
   sides). Right: correlation with the stretched references against the
   trial dv/v; the orange band is ± ``Error``.

Truth +0.2 %; measured +0.190 ± 0.030 %, ``Coeff`` 0.972. The peak is about
1 % wide: that is the resolution of the grid search, not the uncertainty.
With noise the slope stays between 0.94 and 1.03 down to SNR 0.7, and the
median ``Error`` is 1.2 to 1.9 times the actual scatter.
:doc:`notebooks/nb_unit_06_stretching`

Benchmark 07: wavelet coherence
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. figure:: /.static/benchmarks/unit_07_coherence_delays.png
   :width: 100%
   :alt: Two lag-frequency maps: coherence (left) and delay (right, red
         at negative lags, blue at positive lags). White curves mark the
         lag window at each frequency.

   Coherence (left) and delay (right, where the coherence is above 0.6)
   against lag and frequency. Truth: δt = −0.002 t. White lines: the lag
   window of each frequency. It starts one period after
   distance / :confval:`wavelet_dtt.wct_v` + :confval:`wavelet_dtt.wct_minlag`
   (solid) and lasts :confval:`wavelet_dtt.wct_codacycles` periods
   (dashed).

Truth +0.2 % at every frequency; the band mean is +0.175 % and the median
+0.190 %. With noise the slope drops to 0.85 at SNR 2 and 0.79 at SNR 1.

.. figure:: /.static/benchmarks/unit_07_dvv_per_frequency.png
   :width: 75%
   :alt: dv/v against frequency: points at 0.1 % below 0.4 Hz and 0.4 %
         above, with a smooth transition around the step of the truth.

   dv/v of 0.1 % below 0.4 Hz and 0.4 % above: the WCT separates them,
   smeared over about one independent frequency (0.66 octave).

:doc:`notebooks/nb_unit_07_wct`

Benchmark 08: the three methods side by side
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. figure:: /.static/benchmarks/unit_08_methods.png
   :width: 100%
   :alt: 60 days of dv/v measured by MWCS, stretching and WCT around a
         black truth curve with a drop of 0.3 % and a recovery.

   60 days, a drop of 0.3 % recovering over 10 days, SNR 3 in the lag
   window, on the real reference CCF shipped with MSNoise.

Slope and RMS against the truth: MWCS 0.963 and 0.066 %, stretching 1.031
and 0.047 %, WCT 0.823 and 0.094 %.

.. figure:: /.static/benchmarks/unit_08_spectral_change.png
   :width: 100%
   :alt: Spurious dv/v over 60 days without whitening (left), up to 0.58 %
         for stretching, and with whitening (right), near zero.

   No dv/v, but the noise spectrum tilts with a seasonal cycle. Left:
   spurious dv/v measured without whitening. Right: with ``*_whiten = Y``.

Largest spurious dv/v: stretching 0.579 %, WCT 0.211 %, MWCS 0.013 %. After
whitening: 0.002 %, 0.045 % and 0.000 %. :doc:`notebooks/nb_unit_08_dvv_methods`

Benchmark 09: rolling references
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. figure:: /.static/benchmarks/unit_09_waveform.png
   :width: 100%
   :alt: A drop and recovery of dv/v: the measurement against the rolling
         reference (orange) overshoots and returns to zero; the
         reconstruction (dotted) follows the fixed-reference curve (blue).

   Daily waveforms stretched by a known dv/v, 5-day moving stacks,
   stretching against a rolling reference (orange), then the reconstruction
   of the ``*_dvv`` steps (dotted), against the fixed-reference result
   (blue).

A rolling reference measures the change relative to the recent past: a drop
shows as a pulse and is then forgotten. The reconstruction recovers the
fixed-reference curve; the RMS difference is 0.0063 %.
:doc:`notebooks/nb_unit_09_rolling_reference`

Benchmark 10: PSD and RMS
~~~~~~~~~~~~~~~~~~~~~~~~~

.. figure:: /.static/benchmarks/unit_10_psd.png
   :width: 85%
   :alt: Acceleration PSD in dB against frequency: the PPSD lies on the
         theoretical white-noise line, with a small bump at 2 Hz.

   Mean PPSD of a day of white noise and a 2-Hz sine, against the theory
   for the noise.

The noise level is within 0.3 dB of the theory. The band RMS of the bands
without the sine is within 4 % of the theory (0.5 to 1.5 Hz: 1.93e-7 m/s
against 2.00e-7 m/s). The band with the sine gets 3.44e-7 m/s instead of
1.46e-6 m/s: the PPSD smooths over 1/8 octave in dB and flattens a narrow
spectral line. :doc:`notebooks/nb_unit_10_psd`

Benchmark 11: autocorrelations
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. figure:: /.static/benchmarks/unit_11_ac_ringing.png
   :width: 100%
   :alt: Autocorrelations of two independent days of noise. With an
         order-8 filter the two days share wiggles up to 8 s of lag; with
         order 4 they do not.

   CC autocorrelations of two independent days of white noise, band-passed
   0.5 to 2 Hz with a Butterworth filter of order 8 (left) and 4 (right).

An order-8 filter rings: the two days share a coda (day-to-day correlation
X = 0.47 for CC, 0.44 for PCC). With order 4, the filter of the CC step,
X is 0.06 (CC) and −0.01 (PCC). A peaked source spectrum gives a stable
coda (X = 0.99) that does not come from the medium.
:doc:`notebooks/nb_unit_11_autocorrelation`

Benchmark 99: the whole workflow
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. figure:: /.static/benchmarks/unit_99_end_to_end.png
   :width: 100%
   :alt: Four panels of network dv/v from MWCS, stretching and WCT against
         the expected curve: fixed (top) and rolling (bottom) reference,
         1-day (left) and 5-day (right) stacks.

   Network dv/v computed by MSNoise from a raw synthetic archive (3
   stations, 20 days, a drop of 0.3 % on day 8 recovering over 4 days).
   Top: fixed reference. Bottom: rolling reference (``-10``, ``-6``).
   Left: 1-day stacks. Right: 5-day stacks.

With the fixed reference and 5-day stacks the slopes are 0.871 (MWCS), 0.985
(stretching) and 1.048 (WCT), with correlations of 0.984 or more. With the
rolling reference the first 6 days have no measurement, and the first
reconstructed values are the least constrained.
:doc:`notebooks/nb_unit_99_end_to_end`

What we learnt from them
------------------------

- dv/v signs and units agree across the three methods (Benchmarks 05 to 08).
- At low SNR, stretching keeps its amplitude. WCT is pulled towards zero
  (slope 0.79 at SNR 1, Benchmark 07). MWCS stays near 1 down to SNR 2; below,
  it depends on the waveform: 0.96 at SNR 1 on the synthetic coda of Unit
  05, 1.18 with a large scatter on the real reference of Benchmark 08. Stack
  long enough.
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
:mod:`msnoise.demo.project`
    Create and run a small project from Python.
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
"""
from . import metrics, synth  # noqa: F401

__all__ = ["synth", "metrics", "data", "defaults"]


def __getattr__(name):
    # data needs pooch/network only when used
    if name == "data":
        import importlib
        return importlib.import_module(".data", __name__)
    raise AttributeError(name)


def defaults(category):
    """Default parameters of a config category, typed (as in a new project).

    >>> p = defaults("mwcs")        # doctest: +SKIP
    >>> p.mwcs_wlen, p.mwcs_step    # doctest: +SKIP
    (12.0, 2.0)
    """
    import csv
    import os
    from obspy.core import AttribDict
    from ..core.config import cast_config_value
    fn = os.path.join(os.path.dirname(__file__), "..", "config",
                      f"config_{category}.csv")
    out = AttribDict()
    with open(fn, encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            try:
                out[row["name"]] = cast_config_value(row["default"], row["type"])
            except Exception:
                out[row["name"]] = row["default"]
    return out
