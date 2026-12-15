"""Peak tracking (msnoise.core.peaks) and the circular helpers it relies on."""
import numpy as np
import pandas as pd
import pytest
import xarray as xr

from msnoise.core.peaks import local_maxima, track_peak
from msnoise.core.tsa_circular import circ_rolling, unwrap

T = pd.date_range("2020-01-01", periods=60, freq="1D")


def _gauss(x, c, w, a=1.0, period=None):
    d = x - c
    if period:
        d = (d + period / 2) % period - period / 2
    return a * np.exp(-0.5 * (d / w) ** 2)


def test_refined_position_between_samples():
    x = np.arange(0, 10, 0.5)
    y = 1 + _gauss(x, 4.3, 0.8)
    pos, amp, _ = local_maxima(y, x)
    assert len(pos) == 1
    assert pos[0] == pytest.approx(4.3, abs=0.05)
    assert amp[0] == pytest.approx(2.0, rel=0.02)


def test_log_axis_refinement():
    f = np.logspace(-1, 1, 81)
    y = 1 + 3 * np.exp(-0.5 * (np.log2(f / 2.2) / 0.3) ** 2)
    pos, _, _ = local_maxima(y, f, log=True)
    assert pos[0] == pytest.approx(2.2, rel=0.01)


def test_edges_are_not_maxima_and_nan():
    x = np.arange(10.0)
    assert len(local_maxima(x, x)[0]) == 0           # monotonic: no peak
    y = _gauss(x, 5, 1)
    y[5] = np.nan
    assert 5 not in local_maxima(y, x)[2]


def test_circular_peak_across_zero():
    az = np.arange(0, 360, 10.0)
    y = 0.1 + _gauss(az, 355, 15, period=360)
    pos, _, _ = local_maxima(y, az, band=(300, 40), period=360)
    assert len(pos) == 1
    assert ((pos[0] - 355 + 180) % 360 - 180) == pytest.approx(0, abs=1.0)


def test_track_follows_peak_not_stronger_neighbour():
    """A weaker peak drifting 2 → 2.6 Hz; a stronger one appears at 3.5 Hz for
    a few days: argmax jumps, tracking stays."""
    f = np.logspace(0, np.log10(5), 120)
    rows = []
    for i in range(len(T)):
        c = 2 * (1.3 ** (i / (len(T) - 1)))
        y = 1 + 2 * np.exp(-0.5 * (np.log2(f / c) / 0.1) ** 2)
        if 20 <= i < 26:
            y += 4 * np.exp(-0.5 * (np.log2(f / 3.5) / 0.1) ** 2)
        rows.append(y)
    da = xr.DataArray(np.array(rows), dims=("times", "frequency"),
                      coords={"times": T, "frequency": f})
    plain = track_peak(da, (1.5, 4.5), log=True)
    tr = track_peak(da, (1.5, 4.5), log=True, max_jump=0.2)
    truth = 2 * 1.3 ** (np.arange(len(T)) / (len(T) - 1))
    assert np.allclose(plain["peak"].values[20:26], 3.5, rtol=0.02)
    assert np.allclose(tr["peak"].values, truth, rtol=0.02)
    assert not tr["jump"].any()
    assert (tr["contrast"] > 0).all()


def test_track_circular_wraps():
    az = np.arange(0, 360, 5.0)
    true = (340 + np.arange(len(T)) * 1.0) % 360        # 340 → 39°, through 0
    rows = [0.2 + _gauss(az, c, 12, period=360) for c in true]
    rows[30] = rows[30] + _gauss(az, 180, 12, 3, period=360)   # outlier day
    df = pd.DataFrame(rows, index=T, columns=az)
    tr = track_peak(df, (0, 360), period=360, max_jump=10)
    err = (tr["peak"].values - true + 180) % 360 - 180
    assert np.abs(err).max() < 1.5
    # linear distance would see 355 → 0 as a 355° jump
    assert not tr["jump"].any()


def test_gaps_and_errors():
    x = np.linspace(0, 10, 101)
    rows = [1 + _gauss(x, 5, 0.5) for _ in T]
    rows[10] = np.full_like(x, np.nan)
    df = pd.DataFrame(rows, index=T, columns=x)
    tr = track_peak(df, (3, 7), max_jump=1)
    assert np.isnan(tr["peak"].iloc[10]) and tr["n_maxima"].iloc[10] == 0
    assert tr["peak"].drop(T[10]).sub(5).abs().max() < 0.01
    with pytest.raises(ValueError):
        track_peak(df, (7, 3))
    with pytest.raises(ValueError):
        track_peak(df, (20, 30))
    with pytest.raises(ValueError):
        track_peak(df, (3, 7), max_jump=0)


def test_dB_curves_contrast():
    x = np.linspace(0, 10, 101)
    df = pd.DataFrame([-150 + 10 * _gauss(x, 5, 0.5) for _ in T], index=T, columns=x)
    tr = track_peak(df, (2, 8))
    assert tr["peak"].sub(5).abs().max() < 0.01
    assert (tr["contrast"] > 3).all()


def test_unwrap_phasor_walker():
    s = pd.Series([350, 355, 0, 5, np.nan, 15, 20], index=T[:7], dtype=float)
    u = unwrap(s)
    assert list(u.dropna()) == [350, 355, 360, 365, 375, 380]
    assert np.isnan(u.iloc[4])
    assert ((u.dropna() % 360).values == s.dropna().values).all()
    assert unwrap(pd.Series([170.0, 10.0], index=T[:2]), period=180).tolist() == [170, 190]


def test_circ_rolling_mean_across_zero():
    s = pd.Series([330.0, 30.0] * 10, index=T[:20])
    r = circ_rolling(s, 4, min_count=4)                 # edges: 3 angles, NaN
    d = (r["mean"].dropna() + 180) % 360 - 180
    assert np.abs(d).max() < 1e-6                         # not 180
    assert r["mean"].iloc[:1].isna().all()
    assert r["R"].iloc[5] == pytest.approx(np.cos(np.deg2rad(30)))
    r2 = circ_rolling(s, "4D", min_count=4)
    assert r2["mean"].iloc[:3].isna().all() and r2["n"].iloc[-1] == 4


def test_plateau_centre_and_partial_period_axis():
    x = np.arange(10.0)
    y = np.array([0, 1, 2, 3, 3, 3, 2, 1, 0, 0.0])
    pos, amp, _ = local_maxima(y, x)
    assert pos[0] == pytest.approx(4.0) and amp[0] == 3.0          # was 4.5
    az = np.arange(0, 180, 10.0)                                     # half the circle only
    y = np.cos(np.radians(az - 120)) + 2
    y[0] = 3.5                                                       # edge: no wrap to 170°
    pos, _, _ = local_maxima(y, az, period=360)
    assert len(pos) == 1 and pos[0] == pytest.approx(120, abs=2)
