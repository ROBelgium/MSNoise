"""Known inputs, known outputs: synthetics, test data and recovery metrics.

The *benchmark notebooks* (documentation, "Benchmarks: what each step
does") use this package to show what every processing unit does to an input
whose answer is known, with the very functions the workflow steps run.

- :mod:`msnoise.demo.synth` — seeded synthetics with ground truth: dv/v
  scenarios, Green's functions / coda, stretching, noise at a given SNR,
  spectral changes, clock errors, daily CCF series shaped like MSNoise moving
  stacks, and raw ambient-noise records of several stations (written as an
  SDS archive for an end-to-end run).
- :mod:`msnoise.demo.data` — the MSNoise test datasets (downloaded once with
  ``pooch``) and a real cross-correlation shipped with the package.
- :mod:`msnoise.demo.metrics` — how well an estimate recovers the truth.

Conventions: dv/v values are in **percent** throughout this package (as in
the dv/v outputs of MSNoise); lag axes are those of MSNoise
(``-maxlag … +maxlag``, ``2·maxlag·fs + 1`` samples).
"""
from . import metrics, synth  # noqa: F401

__all__ = ["synth", "metrics", "data"]


def __getattr__(name):
    # data needs pooch/network only when used
    if name == "data":
        import importlib
        return importlib.import_module(".data", __name__)
    raise AttributeError(name)
