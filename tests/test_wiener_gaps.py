"""Wiener filter across gaps: each contiguous block is filtered on its own."""
import numpy as np
import pandas as pd
import pytest
import xarray as xr

from msnoise.core.signal import wiener_filt


def _series(partial=False, absent=False):
    # 30-min rows over 2 days, 10 h missing, +1 step change across the gap
    t = pd.date_range("2020-01-01", periods=96, freq="30min")
    rng = np.random.default_rng(0)
    v = 0.1 * rng.standard_normal((96, 41))
    v[60:] += 1.0
    v[40:60] = np.nan
    if partial:
        v[75, 5] = np.nan
    ds = xr.Dataset({"CCF": (("times", "taxis"), v)},
                    coords={"times": t, "taxis": np.arange(41.0)})
    if absent:   # missing windows absent instead of NaN
        ds = ds.isel(times=np.r_[0:40, 60:96])
    return ds


@pytest.mark.parametrize("absent", [False, True])
def test_no_mixing_across_short_gap(absent):
    ds = _series(absent=absent)
    out = wiener_filt(ds, 48, 5, None, mode="adaptive",
                      row_spacing=pd.Timedelta("30min"))["CCF"]
    pre = out.sel(times=slice(None, "2020-01-01T19:30")).values
    post = out.sel(times=slice("2020-01-02T06:00", None)).values
    # before the fix the 10 h gap (< wiener_mlen) was bridged: 0.22 / 0.77
    assert abs(pre[-1].mean()) < 0.05
    assert abs(post[0].mean() - 1.0) < 0.05
    if not absent:
        assert np.isnan(out.values[40:60]).all()


def test_partial_nan_row_does_not_spread():
    ds = _series(partial=True)
    for mode in ("adaptive", "scipy"):
        out = wiener_filt(ds, 48, 5, None, mode=mode, segment_by_time=True,
                          row_spacing=pd.Timedelta("30min"))["CCF"].values
        # NaN rows stay NaN, the partly NaN row is left as it is
        assert np.isnan(out[40:60]).all()
        assert np.isnan(out).sum() == 20 * 41 + 1
        np.testing.assert_array_equal(out[75], ds["CCF"].values[75])


def test_legacy_index_mode_splits_on_nan_rows():
    ds = _series()
    out = wiener_filt(ds, 48, 5, None, mode="scipy")["CCF"].values
    assert np.isfinite(out[:40]).all() and np.isfinite(out[60:]).all()
    assert abs(out[60:].mean() - 1.0) < abs(out[:40].mean() - 1.0)
    assert out[:40].mean() < 0.05
