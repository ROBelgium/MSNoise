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
