r""".. _benchmarks:

Benchmarks: what each step does
===============================

MSNoise turns raw records into dv/v through a chain of processing units.
Each one is a piece of mathematics with parameters. To see what a unit does,
and to check that it does it, the **benchmark notebooks** feed it an input
whose answer is known, run the very functions the workflow step runs, and
compare the output with the answer — in a figure and in numbers.

They are also the place to try your parameters before running a project:
change a value in a notebook and see what happens to a known signal.

Every notebook follows the same plan:

1. **What the unit does** — the equations and the parameters involved.
2. **The known answer** — the input and the output it must give.
3. **Run** — the MSNoise functions (or the MSNoise workflow itself), with
   the default parameters (:func:`msnoise.demo.defaults`).
4. **Output against the truth** — figures and a table (slope, RMS,
   correlation: :mod:`msnoise.demo.metrics`).
5. **Parameter sweeps** — what changes when a parameter changes.
6. **Try it** — what to change next.

.. list-table::
   :header-rows: 1
   :widths: 6 22 38 34

   * - Unit
     - Steps
     - Known input
     - What is checked
   * - 01
     - ``preprocess``
     - Same ground motion at two stations, one 13 ms late, with a gap
     - Same sample grid, zero delay, gap filled, amplitudes kept
   * - 02
     - ``preprocess`` → ``cc`` → ``stack`` (workflow)
     - Records whose cross-correlations converge to chosen Green's
       functions, with transients and local noise
     - CCF vs Green's function for 4 ``cc`` set-ups (normalisation,
       whitening, PCC)
   * - 03
     - ``stack``, ``refstack`` (``stack_method``)
     - N noisy copies of a Green's function
     - SNR against N (√N), fidelity, a transient
   * - 04
     - ``cc`` → ``stack`` (workflow)
     - A different dv/v every day
     - Content and time label of moving stacks (1D, 2D, 12h)
   * - 05
     - ``mwcs`` → ``mwcs_dtt``
     - Stretched reference + clock error
     - Delays per window, dt/t slope and intercept, low-SNR attenuation
   * - 06
     - ``stretching``
     - Stretched reference
     - Correlation curve, error, resolution, clock and spectral changes
   * - 07
     - ``wavelet`` → ``wavelet_dtt``
     - Stretched reference
     - Coherence, delays and dv/v per frequency, smoothing
   * - 08
     - the three dv/v methods, ``*_whiten``
     - dv/v series in noise; a spectral change and no dv/v
     - Amplitude and scatter per method, spurious dv/v, whitening
   * - 09
     - ``*_dvv`` with a rolling reference
     - Trend, drop, step and recovery
     - Relative measurements and their reconstruction
   * - 10
     - ``psd`` → ``psd_rms``
     - White noise + a sine, flat response
     - PSD level in dB, band RMS
   * - 99
     - the whole workflow
     - Raw archive with a drop and recovery of dv/v
     - Network dv/v of the 3 methods, fixed and rolling references

The notebooks are in :doc:`notebooks/index` (files ``nb_unit_*``) and in
the source tree under ``doc/notebooks``; they run in a minute or two each,
with no data to download.

The building blocks
-------------------

- :mod:`msnoise.demo.synth` — seeded synthetics with ground truth: dv/v
  scenarios (step, step and recovery, trend, seasonal), Green's functions,
  stretching, clock errors, noise at a given SNR, spectral changes, series of
  daily CCFs, and raw records of several stations written as an SDS archive.
- :mod:`msnoise.demo.data` — a real reference CCF shipped with MSNoise
  (3C test data; :func:`~msnoise.demo.data.build_reference_ccf` rebuilds
  it) and the test datasets (:func:`~msnoise.demo.data.fetch_testdata`).
- :mod:`msnoise.demo.dvv` — dv/v of one trace with each method and the
  default parameters, to compare methods on the same input.
- :mod:`msnoise.demo.project` — create and run a small project from Python.
- :mod:`msnoise.demo.metrics` — recovery slope, RMS, correlation.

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

What we learnt from them
------------------------

- dv/v signs and units agree across the three methods (Units 05–08).
- Stretching keeps its amplitude at low SNR; MWCS and WCT are pulled
  towards zero as the SNR drops (Units 05, 07, 08): stack long enough.
- A change of the noise spectrum produces a spurious dv/v, strongest for
  stretching on peaked spectra; whitening before measuring removes it
  (Unit 08).
- The time label of a moving stack is the end of its window (Unit 04).
- A rolling reference measures changes relative to the recent past; the
  aggregation steps reconstruct dv/v (Unit 09).
- The ``Error`` of stretching is a resolution (half width of the
  correlation peak), not the effect of noise (Unit 06).
- PSD-RMS recovers broadband noise levels, not the power of a narrow
  spectral line (Unit 10).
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
