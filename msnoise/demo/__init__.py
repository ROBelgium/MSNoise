# The docstring below is the page "Benchmarks" of the documentation. Its figures
# (doc/.static/benchmarks) come from the published notebooks: see extract.py there.
"""Synthetic data, metrics and benchmark projects (guide: :ref:`benchmarks`)."""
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

    Band limits left empty (they follow the filter in a project) get the
    default filter band, and empty parameters in seconds their value for
    that band, as in a new project.

    >>> p = defaults("mwcs")        # doctest: +SKIP
    >>> p.mwcs_wlen, p.mwcs_step    # doctest: +SKIP
    (12.0, 2.0)
    """
    out = _raw_defaults(category)
    from ..params import (AUTO_BANDS, AUTO_SECONDS, resolve_auto_bands,
                          resolve_auto_seconds)
    chain = {a[0]: a[3] for a in AUTO_BANDS}     # category -> its parent
    chain.update({"mwcs_dtt": "mwcs", "stretching": "filter"})
    layers, c = {category: out}, category
    while c in chain:              # the parents up to the filter, defaults too
        c = chain[c]
        layers[c] = _raw_defaults(c)
    resolve_auto_bands(layers)     # AUTO_BANDS runs from the filter down
    resolve_auto_seconds(layers)
    return out


def _raw_defaults(category):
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
            except (ValueError, TypeError, SyntaxError):
                out[row["name"]] = row["default"]
    return out
