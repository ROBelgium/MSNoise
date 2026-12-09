# Documentation module: the text below is the page "Synthetics API" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.demo.synth

Synthetics with ground truth.

Everything is seeded (``seed`` or ``rng`` arguments) so that a notebook, a
test or a user gets the same numbers. dv/v values are in **percent**.

Building blocks
---------------

- :func:`lag_axis` — the MSNoise lag axis.
- :func:`scenario` — dv/v(t) scenarios: step, step + exponential recovery,
  linear trend, seasonal sine, drop between two flat epochs, constant.
- :func:`band_noise` — band-limited Gaussian noise.
- :func:`greens_function` — a two-sided Green's function: direct arrival at
  ``distance / velocity`` and an exponentially decaying coda.
- :func:`stretch` — apply a homogeneous velocity change:
  ``x_cur(t) = x_ref(t (1 + dv/v))`` (a velocity increase makes arrivals
  earlier).
- :func:`shift` — a time shift (clock error), exact (Fourier).
- :func:`add_noise` — add noise with a given SNR in a lag window.
- :func:`spectral_tilt` — change the spectrum (e.g. a source change)
  without any delay (zero phase).

Series and records
------------------

- :func:`ccf_series` — daily CCFs (times × lags) as MSNoise moving stacks,
  from a reference and dv/v(t), with noise, spectral changes and clock
  errors per day: the fast path to test dv/v methods.
- :func:`ambient_records` — raw records of several stations whose
  cross-correlations converge to known Green's functions changing with
  dv/v(t); local noise, transients (earthquakes), clock errors and source
  spectrum changes: the whole workflow can be checked against the truth.
- :func:`write_sds` — write records as an SDS archive.
'''
