"""Clock, self-noise and location: cases with a known answer."""
import logging

import numpy as np
import pandas as pd
import pytest

from msnoise.core import clock as ck
from msnoise.core import huddle as hd
from msnoise.core import srcloc as sl


def _obs(clocks, pairs, epochs=4, err=1e-3):
    """Pair shifts of stations with linear clocks (s/epoch)."""
    rows = [dict(time=pd.Timestamp("2020-01-01") + pd.Timedelta(days=10 * k),
                 sta1=a, sta2=b, shift=(clocks[b] - clocks[a]) * k, err=err)
            for k in range(epochs) for a, b in pairs]
    return pd.DataFrame(rows)


def test_station_without_a_path_to_a_reference_is_nan(caplog):
    clocks = {"LAND": 0.0, "A": 0.1, "B": 0.05, "C": -0.02}
    obs = _obs(clocks, [("LAND", "A"), ("B", "C")])
    with caplog.at_level(logging.WARNING):
        delta, sigma = ck.invert_epochs(obs, list(clocks), reference=["LAND"])
    assert delta["A"].values == pytest.approx([0, 0.1, 0.2, 0.3], abs=1e-9)
    assert delta[["B", "C"]].isna().all().all() and sigma[["B", "C"]].isna().all().all()
    assert "B (4), C (4)" in caplog.text
    net = ck.invert_network(obs, list(clocks), reference=["LAND"])
    assert net.loc["A", "drift_s_per_day"] == pytest.approx(0.01, abs=1e-9)
    assert np.isnan(net.loc["B", "drift_s_per_day"])
    # joined through A: solved again
    delta, _ = ck.invert_epochs(_obs(clocks, [("LAND", "A"), ("A", "B"), ("B", "C")]),
                                list(clocks), reference=["LAND"])
    assert delta["C"].values == pytest.approx([0, -0.02, -0.04, -0.06], abs=1e-9)


@pytest.mark.parametrize("drift", [0.0, 0.001, 0.002])
def test_step_size_of_a_drifting_clock(drift):
    rng = np.random.default_rng(0)
    t = pd.date_range("2020-01-01", periods=300)
    y = drift * np.arange(300) + 0.02 * rng.standard_normal(300)
    y[150:] -= 0.5
    steps = ck.detect_steps(pd.Series(y, t), 0.3)
    assert len(steps) == 1 and abs((steps[0][0] - t[150]).days) <= 1
    assert steps[0][1] == pytest.approx(-0.5, abs=0.02)


def test_huber_fit_without_outliers_is_least_squares():
    """Weights 1/sigma^2 (they were 1/sigma after the first iteration)."""
    sig = np.where(np.arange(60) % 2, 0.1, 1.0)
    y = sig * np.tile([0.8, 0.6, 0.1, -0.4, -0.7], 12)     # no residual beyond 1 sigma
    x = ck._huber_lstsq(np.ones((60, 1)), y, 1 / sig)[0][0]
    assert x == pytest.approx(np.sum(y / sig ** 2) / np.sum(1 / sig ** 2), rel=1e-6)


def test_selfnoise_of_sensors_with_different_responses():
    """One sensor 50 ms late, ground motion 60 dB above the noise: the
    octave average leaked the ground motion into the self-noise."""
    rng = np.random.default_rng(2)
    fs, n = 10.0, 2 ** 17
    f = np.fft.rfftfreq(n, 1 / fs)
    ground = rng.standard_normal(n) * 1000.0
    late = np.fft.irfft(np.fft.rfft(ground) * np.exp(-2j * np.pi * f * 0.05), n)
    x = np.array([ground, ground, late]) + rng.standard_normal((3, n))
    truth = 2.0 / fs                                       # white, variance 1
    est = hd._estimate(x, fs, 3000.0, 0.5, None, 1 / 8, "sleeman", (0.1, 0.5))
    band = (est["f"] > 0.5) & (est["f"] < 2.0)
    db = 10 * np.log10(np.nanmedian(est["noise_mean"][band], axis=0) / truth)
    assert np.all(np.abs(db) < 3.0)


def test_product_ignores_lags_outside_the_ccf():
    fs, lags = 10.0, np.arange(-30, 31) / 10.0             # maxlag 3 s
    # 3 pairs, 2 nodes: at the source (node 0) one pair's lag is outside the
    # CCF, whose noise is the same everywhere; node 1 fits the others half well
    dt = np.array([[[1.0, -1.0]], [[2.0, 0.0]], [[5.0, 1.0]]])
    obs = np.full((3, lags.size), 0.3)
    obs[0, lags.searchsorted([1.0, -1.0])] = 1.0, 0.5
    obs[1, lags.searchsorted([2.0, 0.0])] = 1.0, 0.5
    p, _ = sl.backproject(obs, fs, dt, mode="product")
    assert p[0, 0] > 0.8
    # the result does not depend on the scale of the observable
    q, _ = sl.backproject(obs / obs.max(axis=1, keepdims=True) * 50, fs, dt, mode="product")
    r, _ = sl.backproject(obs / obs.max(axis=1, keepdims=True), fs, dt, mode="product")
    np.testing.assert_allclose(q, r)


def test_ellipse_of_a_row_of_cells_has_a_width():
    p = np.zeros((21, 21))
    p[10, 5:16] = 1 / 11
    g = np.arange(21) * 100.0
    major, minor, az = sl.hdr_ellipse(p, g, g, 0.95)
    assert 300 < major < 1000 and 30 < minor < 100 and az == pytest.approx(90, abs=1)
