"""dv/v sign and amplitude on synthetic CCFs; output grid changes.

A positive dv/v (faster medium) makes arrivals earlier:
current(t) = reference(t * (1 + dv/v)), dt = -dv/v * t.
"""
import numpy as np
import pytest
import xarray as xr

from msnoise.core.compute import mwcs
from msnoise.core.io import _xr_insert_or_update
from msnoise.core.signal import compute_wct_dtt, xwt

FS = 20.0
T = np.arange(-120, 120 + 1 / FS, 1 / FS)


@pytest.fixture(scope="module")
def coda():
    """Band-passed (0.2-1 Hz) noise with an exponential coda decay."""
    from scipy.signal import butter, sosfiltfilt
    rng = np.random.default_rng(0)
    x = sosfiltfilt(butter(4, [0.2, 1.0], "bandpass", fs=FS, output="sos"),
                    rng.standard_normal(T.size))
    return x * np.exp(-np.abs(T) / 40.0)


def _stretch(ref, dvv):
    return np.interp(T * (1 + dvv), T, ref)


def test_mwcs_shift_and_sign(coda):
    cur = np.interp(T - 0.2, T, coda)            # delayed by +0.2 s
    out = mwcs(cur, coda, 0.2, 1.0, FS, T[0], 48.0, 4.0, 5)
    c = out[:, 0]
    sel = (np.abs(c) > 30) & (np.abs(c) < 80)
    assert np.median(out[sel, 1]) == pytest.approx(0.2, rel=0.03)


def test_mwcs_dvv_sign(coda):
    cur = _stretch(coda, 0.005)
    out = mwcs(cur, coda, 0.2, 1.0, FS, T[0], 48.0, 4.0, 5)
    c, dt = out[:, 0], out[:, 1]
    sel = (np.abs(c) > 30) & (np.abs(c) < 80)
    dtt = np.polyfit(c[sel], dt[sel], 1)[0]
    assert -dtt == pytest.approx(0.005, rel=0.1)  # dv/v = -dt/t > 0


@pytest.mark.parametrize("dvv", [0.005, -0.005])
def test_wct_dvv_sign(coda, dvv):
    cur = _stretch(coda, dvv)
    WXamp, _, _, Wcoh, WXdt, freqs, _ = xwt(coda, cur, FS, ns=5, nt=0.25,
                                             freqmin=0.3, freqmax=1.0)
    dtt, _, _ = compute_wct_dtt(freqs, T, WXamp, Wcoh, WXdt, lag_min=20,
                                coda_cycles=20, mincoh=0, maxdtt=0.02,
                                min_nonzero=0.1, freqmin=0.3, freqmax=1.0)
    assert -np.nanmedian(dtt) == pytest.approx(dvv, rel=0.15)


def test_wct_zero_for_identical(coda):
    WXamp, _, _, Wcoh, WXdt, freqs, _ = xwt(coda, coda.copy(), FS,
                                             freqmin=0.3, freqmax=1.0)
    dtt, _, _ = compute_wct_dtt(freqs, T, WXamp, Wcoh, WXdt, lag_min=10,
                                coda_cycles=10, mincoh=0, maxdtt=0.02,
                                min_nonzero=0.1, freqmin=0.3, freqmax=1.0)
    assert np.nanmax(np.abs(dtt)) < 1e-6


def _ds(times, freqs, value):
    return xr.Dataset(
        {"DTT": (("times", "frequency"), np.full((len(times), len(freqs)), value))},
        coords={"times": np.array(times, dtype="datetime64[ns]"),
                "frequency": np.asarray(freqs, float)})


def test_insert_same_grid_merges_times():
    old = _ds(["2020-01-01"], [0.1, 0.2], 1.0)
    new = _ds(["2020-01-02"], [0.1, 0.2], 2.0)
    out = _xr_insert_or_update(old, new)
    assert out.sizes == {"times": 2, "frequency": 2}


def test_insert_new_grid_replaces():
    old = _ds(["2020-01-01", "2020-01-02"], [0.1, 0.15, 0.2], 1.0)
    new = _ds(["2020-01-02"], [0.1, 0.2], 2.0)
    out = _xr_insert_or_update(old, new)
    assert list(out.frequency.values) == [0.1, 0.2]
    assert out.sizes["times"] == 1 and float(out.DTT.max()) == 2.0
