"""How well does an estimate recover the truth?

dv/v series are only defined up to a constant (the reference), so the
series are compared after removing their means over the common valid
samples.

- **slope**: least-squares slope of the estimate against the truth through
  the origin (1 = exact amplitude; < 1 = attenuated, e.g. MWCS at low SNR).
- **rms**: root-mean-square difference.
- **corr**: correlation coefficient (shape).
- **bias**: mean difference (for a single value, e.g. a constant dv/v).
"""
import numpy as np
import pandas as pd

__all__ = ["recovery", "compare"]


def recovery(truth, estimate, demean=True):
    """``{"slope", "rms", "corr", "bias", "n"}`` of *estimate* vs *truth*.

    :param demean: remove the means first (dv/v series known up to a
        constant). Use ``False`` to compare absolute values (e.g. a constant
        dv/v measured against an unchanged reference).
    """
    t = np.asarray(truth, float)
    e = np.asarray(estimate, float)
    t, e = np.broadcast_arrays(t, e)
    ok = np.isfinite(t) & np.isfinite(e)
    t, e = t[ok], e[ok]
    if not len(t):
        return {"slope": np.nan, "rms": np.nan, "corr": np.nan, "bias": np.nan, "n": 0}
    bias = float(np.mean(e - t))
    if demean and len(t) > 1:
        t, e = t - t.mean(), e - e.mean()
    den = np.sum(t * t)
    slope = float(np.sum(t * e) / den) if den > 0 else np.nan
    rms = float(np.sqrt(np.mean((e - t) ** 2)))
    corr = (float(np.corrcoef(t, e)[0, 1])
            if len(t) > 2 and t.std() > 0 and e.std() > 0 else np.nan)
    return {"slope": slope, "rms": rms, "corr": corr, "bias": bias, "n": int(len(t))}


def compare(truth, demean=True, **estimates):
    """Table of :func:`recovery` for several named estimates.

    >>> compare(truth, MWCS=dvv_mwcs, Stretching=dvv_str)   # doctest: +SKIP
    """
    rows = {k: recovery(truth, v, demean=demean) for k, v in estimates.items()}
    return pd.DataFrame(rows).T[["slope", "rms", "corr", "bias", "n"]]
