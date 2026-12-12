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


def test_wiener2d_adaptive_mode():
    """Ported adaptive 2-D Wiener: odd_window, wiener2d, find_segments_times,
    and wiener_filt(mode='adaptive')."""
    from msnoise.core.signal import wiener2d, odd_window, find_segments_times, wiener_filt

    assert odd_window(4) == 5 and odd_window(5) == 5 and odd_window(0) == 1
    rng = np.random.RandomState(0)
    im = rng.rand(20, 30)
    out = wiener2d(im, (4, 6))
    assert out.shape == im.shape and np.isfinite(out).all()
    # flat region must not produce NaN (0/0 guard)
    assert np.isfinite(wiener2d(np.ones((10, 10)), (3, 3))).all()

    t = pd.date_range("2020-01-01", periods=10, freq="1D").values
    assert len(find_segments_times(t, "1D", "2D")) == 1
    t2 = np.concatenate([t[:5], t[5:] + np.timedelta64(10, "D")])
    assert len(find_segments_times(t2, "1D", "2D")) == 2

    ds = xr.Dataset({"CCF": (("times", "taxis"), im[:10, :])},
                    coords={"times": t[:10], "taxis": np.arange(30.0)})
    r = wiener_filt(ds, 3, 5, pd.Timedelta("2D"), mode="adaptive",
                    row_spacing=pd.Timedelta("1D"))
    assert r["CCF"].shape == (10, 30) and np.isfinite(r["CCF"].values).all()
    # default scipy mode unchanged
    r2 = wiener_filt(ds, 3, 5, 2, mode="scipy")
    assert np.isfinite(r2["CCF"].values).all()


@pytest.mark.parametrize("nmiss,split", [(1, False), (2, False), (3, True)])
def test_maxgap_bridges_short_gaps(nmiss, split):
    """stack.wiener_maxgap = 2: 1-2 missing windows bridged, 3 split."""
    t = pd.date_range("2020-01-01", periods=96, freq="30min")
    v = 0.1 * np.random.default_rng(1).standard_normal((96, 41))
    v[40:40 + nmiss] = np.nan
    ds = xr.Dataset({"CCF": (("times", "taxis"), v)},
                    coords={"times": t, "taxis": np.arange(41.0)})
    thr = pd.Timedelta("30min") * 2.5          # as s04: (maxgap + 0.5) rows
    out = wiener_filt(ds, 9, 5, thr, mode="adaptive",
                      row_spacing=pd.Timedelta("30min"))["CCF"].values
    keep = np.r_[0:40, 40 + nmiss:96]
    whole = wiener_filt(ds.isel(times=keep), 9, 5, pd.Timedelta("1D"),
                        mode="adaptive",
                        row_spacing=pd.Timedelta("30min"))["CCF"].values
    assert np.isnan(out[40:40 + nmiss]).all()
    assert np.allclose(out[keep], whole) != split


def test_wiener_maxgap_config():
    import csv, os
    import msnoise
    root = os.path.join(os.path.dirname(msnoise.__file__), "config")
    for f in ("config_stack.csv", "config_refstack.csv"):
        names = {r["name"]: r for r in csv.DictReader(open(os.path.join(root, f)))}
        assert names["wiener_maxgap"]["default"] == "2"


def test_row_spacing_ignores_cc_overlap():
    """The stack bins windows to corr_duration: overlap 0.5 must not halve the spacing."""
    import types
    from msnoise.s04_stack_mov import wiener_row_seconds
    p = types.SimpleNamespace(cc=types.SimpleNamespace(corr_duration=1800.0, overlap=0.5,
                                                       keep_all=True))
    assert wiener_row_seconds(p) == 1800.0
    p.cc.keep_all = False
    assert wiener_row_seconds(p) == 86400.0
