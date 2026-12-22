"""A clock error is a constant delay: it must not remove nor corrupt the slope m."""
import numpy as np
import pytest

from msnoise.core.compute import mwcs_dtt_fit, mwcs_windows
from msnoise.demo import synth

FS = 20.0
BAND = (0.5, 2.0)
T = np.arange(-60, 60 + 1 / FS, 1 / FS)
KW = dict(start=5.0, width=8.33, wlen=3.33, maxerr=0.16, maxdtt=0.02, pmax=0.05)


def _fit(clock, dvv=0.1, snr=5.0, rows=20, offset=True):
    g = synth.greens_function(T, band=BAND, distance=2, velocity=1, decay=30, seed=3)
    cur = synth.shift(synth.stretch(g, T, dvv), FS, clock)
    curs = np.array([synth.add_noise(cur, T, snr, band=BAND, window=(5, 14), seed=k)
                     for k in range(rows)])
    t, M, E, C, ph = mwcs_windows(curs, g, *BAND, FS, T[0], 3.33, 0.555, return_gamma=True)
    return mwcs_dtt_fit(M, E, C, t, gamma=ph, offset=offset, **KW)


@pytest.mark.parametrize("clock", [0.2, 0.3])
def test_clock_error_leaves_the_slope(clock):
    none, f = _fit(0.0), _fit(clock)
    assert np.isfinite(f["m"]).mean() > 0.9             # 0-4 % without the offset
    assert np.isfinite(_fit(clock, offset=False)["m"]).mean() < 0.3
    assert np.nanmean(f["m"]) == pytest.approx(np.nanmean(none["m"]), abs=6e-4)
    assert np.nanmean(f["a"]) == pytest.approx(clock, abs=0.02)


def test_m0_does_not_keep_the_clock_error():
    """Rows saved by the phase test without the constant: m0 was 12 times off."""
    f, before = _fit(0.3, snr=1.5, rows=60), _fit(0.3, snr=1.5, rows=60, offset=False)
    saved = np.isfinite(f["m"]) & ~(before["p"] <= 0.05)
    assert saved.sum() > 5 and np.isnan(f["m0"][saved]).all()


def test_decorrelated_rows_do_not_get_a_second_chance():
    """The constant is chosen on the data tested: p is multiplied for that."""
    g = synth.greens_function(T, band=BAND, distance=2, velocity=1, decay=30, seed=3)
    curs = np.array([synth.greens_function(T, band=BAND, distance=2, velocity=1, decay=30,
                                           seed=100 + k) for k in range(400)])
    t, M, E, C, ph = mwcs_windows(curs, g, *BAND, FS, T[0], 3.33, 0.555, return_gamma=True)
    kw = dict(KW, mincoh=0.3)
    kept = [(mwcs_dtt_fit(M, E, C, t, gamma=ph, offset=o, **kw)["p"] <= 0.05).mean()
            for o in (False, True)]
    assert kept[1] < 0.08 and kept[1] - kept[0] < 0.015


def test_no_clock_error_no_change():
    a, b = _fit(0.0), _fit(0.0, offset=False)
    for k in ("m0", "em0"):
        np.testing.assert_array_equal(a[k], b[k])
    same = np.isclose(a["m"], b["m"], rtol=1e-12)
    assert same.mean() > 0.9
