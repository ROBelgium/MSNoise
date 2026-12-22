"""Network dv/v: pairs that start late, and pairs that scatter beyond their errors."""
import logging
from types import SimpleNamespace as NS

import numpy as np
import pandas as pd
import pytest
import xarray as xr

import msnoise.core.io as io

T = pd.date_range("2020-01-01", periods=100, freq="D")
DAY = np.arange(100)
STEP = np.where(DAY >= 40, -0.2, 0.0)                    # %, on day 40


def _params(**kw):
    d = dict(dvv_quality_min=0.0, dvv_weighted_mean="Y", dvv_trimmed_mean="N",
             dvv_trim_limit=3.0, dvv_output_percent="Y", dvv_percentiles="",
             dvv_weights="error", dvv_align_pairs="Y")
    d.update(kw)
    return NS(refstack=NS(ref_begin="1970-01-01", ref_end="2100-01-01"), category_layer=NS(**d))


def _aggregate(monkeypatch, starts, params):
    """Pairs with their data from day *starts*, dv/v zero on average over it."""
    def str_ds(root, lineage, sta1, *a, **k):
        first = starts[int(sta1[1])]
        x = STEP[first:] / 100
        v = np.stack([1 + x - x.mean(), np.full(x.size, 0.9), np.full(x.size, 1e-5)], axis=1)
        return xr.Dataset({"STR": (("times", "keys"), v)},
                          coords={"times": T[first:], "keys": ["Delta", "Coeff", "Error"]})
    monkeypatch.setattr(io, "_xr_get_stretching", str_ds)
    pairs = [(f"A{k}.X.00", "B.Y.00") for k in range(len(starts))]
    return io.aggregate_dvv_pairs("/x", ["a"], "a", "stretching", ("1D", "1D"), "ZZ", "CC",
                                  pairs, params)


def test_late_stations_make_no_step(monkeypatch, caplog):
    starts = [0, 0, 0, 45, 55, 70]
    with caplog.at_level(logging.INFO, logger="msnoise"):
        ds, dp = _aggregate(monkeypatch, starts, _params())
    for name in ("mean", "median", "weighted_mean"):
        x = ds[name].values
        np.testing.assert_allclose(x - x[0], STEP, atol=1e-6, err_msg=name)
    assert (dp["zero_shift"].values[:3] == 0).all() and (dp["zero_shift"].values[3:] < -0.05).all()
    assert "3 pair(s)" in caplog.text
    ds, dp = _aggregate(monkeypatch, starts, _params(dvv_align_pairs="N"))
    assert abs(float(ds["mean"][45] - ds["mean"][44])) > 0.01             # the false step
    assert (dp["zero_shift"].values == 0).all()


def test_pair_without_common_time_is_reported(caplog):
    late = (T[60:].values, np.zeros(40), np.ones(40))
    s = [(T[:50].values, np.zeros(50), np.ones(50)), late]
    with caplog.at_level(logging.WARNING, logger="msnoise"):
        out, shift = io._align_late_pairs(s, [1.0, 0.8], ["a", "b"])
    assert np.isnan(shift[1]) and "share no period" in caplog.text
    np.testing.assert_array_equal(out[1][1], late[1])


@pytest.mark.parametrize("extra, better", [(0.0, 0.9), (3.0, 1.2)])
def test_random_effects_weights(extra, better):
    """Pairs that differ beyond their errors: smaller scatter, right error."""
    rng = np.random.default_rng(3)
    n, m = 15, 4000
    err = np.exp(rng.normal(0, 0.8, (n, m)))
    x = rng.normal(0, np.sqrt(err ** 2 + extra ** 2))
    w0 = 1 / err ** 2
    w = io._random_effects_weights(x, w0)
    m0, m1 = (np.sum(k * x, axis=0) / k.sum(axis=0) for k in (w0, w))
    assert np.std(m0) / np.std(m1) > better
    assert 0.9 < np.sqrt(np.mean(1 / w.sum(axis=0))) / np.std(m1) < 1.2
    w0[:, 0] = 0.0
    w0[3, 0] = 1.0                                        # one pair only
    assert io._random_effects_weights(x, w0)[3, 0] == 1.0


def test_pairs_without_the_anchor_period_are_aligned(monkeypatch):
    """Rolling reference with a user anchor: a pair with most of the values but
    none in the anchor period kept its own zero."""
    p = _params(dvv_reconstruct="Y", dvv_reconstruct_smooth=1e-4, dvv_reconstruct_robust="N",
                dvv_reconstruct_anchor="2020-01-03,2020-01-20")
    p.refstack = NS(ref_begin="-5", ref_end="-1")

    def str_ds(root, lineage, sta1, *a, **k):
        first = {"A0": 0, "A1": 0, "A2": 0, "A3": 30, "A4": 30}[sta1[:2]]
        x = np.where(DAY >= 25, -0.002, 0.0)[first:]
        m = np.array([x[i] - x[max(0, i - 5):i].mean() for i in range(1, x.size)])
        v = np.stack([1 + m, np.full(m.size, 0.9), np.full(m.size, 1e-5)], axis=1)
        return xr.Dataset({"STR": (("times", "keys"), v)},
                          coords={"times": T[first + 1:], "keys": ["Delta", "Coeff", "Error"]})
    monkeypatch.setattr(io, "_xr_get_stretching", str_ds)
    ds, dp = io.aggregate_dvv_pairs("/x", ["a"], "a", "stretching", ("1D", "1D"), "ZZ", "CC",
                                    [(f"A{k}.X.00", "B.Y.00") for k in range(5)], p)
    np.testing.assert_allclose(ds["mean"].values, np.where(DAY >= 25, -0.2, 0.0)[1:], atol=5e-3)
    np.testing.assert_allclose(dp["zero_shift"].values, [0, 0, 0, -0.2, -0.2], atol=5e-3)


def test_dvv_weights_random_is_used(monkeypatch):
    """One pair with a tiny error and another dv/v: it no longer decides alone."""
    def str_ds(root, lineage, sta1, *a, **k):
        i = int(sta1[1])
        v = np.stack([np.full(100, 1 + 1e-3 * i), np.full(100, 0.9),
                      np.full(100, 1e-6 if i == 0 else 1e-4)], axis=1)
        return xr.Dataset({"STR": (("times", "keys"), v)},
                          coords={"times": T, "keys": ["Delta", "Coeff", "Error"]})
    monkeypatch.setattr(io, "_xr_get_stretching", str_ds)
    mean = [float(io.aggregate_dvv_pairs(
        "/x", ["a"], "a", "stretching", ("1D", "1D"), "ZZ", "CC",
        [(f"A{k}.X.00", "B.Y.00") for k in range(5)], _params(dvv_weights=w))[0]["weighted_mean"][5])
        for w in ("error", "random")]
    assert mean[0] < 0.01 and 0.15 < mean[1] < 0.25


def test_level_is_the_median_difference():
    """A few wild values of a late pair do not move its level."""
    x = np.zeros(40)
    x[:5] = 100.0
    s = [(T.values, np.zeros(100), None), (T[60:].values, x - 1.0, None)]
    out, shift = io._align_late_pairs(s, [1.0, 0.4])
    assert shift[1] == 1.0 and io._align_late_pairs(
        [s[0], (T[95:].values, np.zeros(5), None)], [1.0, 0.05])[1][1] != 0
