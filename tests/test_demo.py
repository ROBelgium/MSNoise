"""msnoise.demo: synthetics with ground truth, metrics, step kernels.

Demo dv/v wrappers place the lag window as the steps do (distance 0: single-station start)."""
import numpy as np
import pandas as pd
import pytest
from msnoise.demo import metrics, synth


T = synth.lag_axis(60.0, 20.0)
FS = 20.0


def test_lag_axis_is_msnoise_axis():
    from types import SimpleNamespace as NS
    from msnoise.core.workflow import get_t_axis
    p = NS(cc=NS(maxlag=60.0, cc_sampling_rate=20.0))
    np.testing.assert_array_equal(synth.lag_axis(60.0, 20.0), get_t_axis(p))


@pytest.mark.parametrize("kind", synth.SCENARIOS)
def test_scenarios(kind):
    t = pd.date_range("2020-01-01", periods=100)
    x = synth.scenario(kind, t, amplitude=-0.3, t0="2020-02-01")
    assert x.shape == (100,) and np.isfinite(x).all()
    if kind in ("step", "drop", "step_recovery"):
        assert x[0] == 0 and x[31] == pytest.approx(-0.3)
    with pytest.raises(ValueError):
        synth.scenario("nope", t)


def test_stretch_sign_and_shift():
    g = synth.greens_function(T, distance=20, velocity=2.0, seed=1)
    # dv/v > 0: arrivals earlier by t·dv/v
    k = np.argmax(np.where(T > 0, np.abs(g), 0))
    t0 = T[k]
    gs = synth.stretch(g, T, 1.0)
    k2 = np.argmax(np.where(T > 0, np.abs(gs), 0))
    assert T[k2] == pytest.approx(t0 / 1.01, abs=1 / FS)
    # shift: exact delay
    x = np.exp(-((T - 1.0) / 0.5) ** 2)
    xs = synth.shift(x, FS, 0.37)
    np.testing.assert_allclose(xs, np.exp(-((T - 1.37) / 0.5) ** 2), atol=1e-6)


def test_add_noise_snr():
    g = synth.greens_function(T, seed=2)
    y = synth.add_noise(g, T, 2.0, window=(5, 30), seed=3)
    sel = (np.abs(T) >= 5) & (np.abs(T) <= 30)
    assert g[sel].std() / (y - g)[sel].std() == pytest.approx(2.0, rel=1e-6)
    np.testing.assert_array_equal(synth.add_noise(g, T, None), g)


def test_spectral_tilt_zero_phase():
    g = synth.greens_function(T, seed=4, symmetric=True)
    gt = synth.spectral_tilt(g, FS, 1.0, band=(0.1, 1.0))
    # symmetric input stays symmetric: no delay introduced
    np.testing.assert_allclose(gt, gt[::-1], atol=1e-4 * np.abs(gt).max())


def test_ccf_series_and_stretching_kernel():
    from msnoise.s10_stretching import (apply_coda_mask, stretch_mat_creation,
                                        stretching_measure)
    ref = synth.greens_function(T, distance=10, seed=5)
    t = pd.date_range("2020-01-01", periods=5)
    dvv = np.array([0, 0.1, -0.2, 0.3, -0.05])
    da = synth.ccf_series(ref, T, t, dvv)
    assert da.dims == ("times", "taxis")
    np.testing.assert_array_equal(da["dvv"].values, dvv)
    mid = T.size // 2
    rs, deltas = stretch_mat_creation(ref, 0.03, 1201)
    apply_coda_mask(rs, mid, 5, 40, FS)
    cur = da.values.copy()
    apply_coda_mask(cur, mid, 5, 40, FS)
    delta, coeff, err, corr = stretching_measure(rs, deltas, cur, 0.03, 1201)
    np.testing.assert_allclose((delta - 1) * 100, dvv, atol=0.005)
    assert (coeff > 0.99).all() and corr.shape == (1201, 5) and np.all(err > 0)


def test_mwcs_dtt_fit_matches_weighted_polyfit():
    from msnoise.core.compute import mwcs_dtt_fit
    rng = np.random.default_rng(0)
    tc = np.arange(-50, 51, 2.0)
    m_true, a_true = -0.002, 0.03
    M = np.array([m_true * tc + a_true + 0.005 * rng.standard_normal(tc.size)
                  for _ in range(3)])
    EM = np.full_like(M, 0.005) * rng.uniform(0.5, 2, M.shape)
    MCOH = np.full_like(M, 0.9)
    fit = mwcs_dtt_fit(M, EM, MCOH, tc, start=10, width=30, wlen=10,
                       mincoh=0.5, maxerr=0.1, maxdtt=0.1, fit="ls")
    sel = ((np.abs(tc) >= 15) & (np.abs(tc) <= 35))
    np.testing.assert_array_equal(np.sort(fit["tindex"]), np.flatnonzero(sel))
    for i in range(3):
        w = 1 / EM[i, sel]
        m, a = np.polyfit(tc[sel], M[i, sel], 1, w=w)
        assert fit["m"][i] == pytest.approx(m, rel=1e-9)
        assert fit["a"][i] == pytest.approx(a, rel=1e-9)
        _, cov = np.polyfit(tc[sel], M[i, sel], 1, w=w, cov=True)
        # errors: at least the propagated ones, times sqrt(window overlap)
        from msnoise.core.compute import mwcs_window_overlap
        F = mwcs_window_overlap(10, 2.0)
        S, St, Stt = np.sum(w**2), np.sum(w**2 * tc[sel]), np.sum(w**2 * tc[sel]**2)
        det = S * Stt - St**2
        assert fit["em"][i] == pytest.approx(
            max(np.sqrt(cov[0, 0]), np.sqrt(S / det)) * np.sqrt(F), rel=1e-6)
        assert fit["ea"][i] == pytest.approx(
            max(np.sqrt(cov[1, 1]), np.sqrt(Stt / det)) * np.sqrt(F), rel=1e-6)
        m0 = np.sum(w**2 * tc[sel] * M[i, sel]) / np.sum(w**2 * tc[sel]**2)
        assert fit["m0"][i] == pytest.approx(m0, rel=1e-9)
    assert fit["good"].all() and np.allclose(fit["mcoh"], 0.9)
    # one side only, and rejection by coherence
    MCOH[:, tc > 0] = 0.1
    fit = mwcs_dtt_fit(M, EM, MCOH, tc, start=10, width=30, wlen=10,
                       sides="right", mincoh=0.5)
    assert not fit["good"].any()


def test_ambient_records_converge_to_greens_function():
    sta = {"A": (0.0, 0.0), "B": (20.0, 0.0)}
    streams, truth = synth.ambient_records(sta, ["2020-01-01"], fs=5.0,
                                           maxlag=30.0, velocity=2.0, seed=1)
    st = streams[pd.Timestamp("2020-01-01")]
    a, b = st.select(station="A")[0].data, st.select(station="B")[0].data
    n = a.size
    cc = np.fft.irfft(np.conj(np.fft.rfft(a, 2 * n)) * np.fft.rfft(b, 2 * n))
    lags = np.r_[np.arange(0, 151), np.arange(-150, 0)] / 5.0
    cc = np.r_[cc[:151], cc[-150:]]
    o = np.argsort(lags)
    lags, cc = lags[o], cc[o]
    # direct wave A→B at +distance/velocity = +10 s, B→A at -10 s
    pos = lags[np.argmax(np.where(lags > 0, np.abs(cc), 0))]
    neg = lags[np.argmax(np.where(lags < 0, np.abs(cc), 0))]
    assert pos == pytest.approx(10.0, abs=1.0) and neg == pytest.approx(-10.0, abs=1.0)
    assert truth["gf"][("A", "B")].shape == truth["taxis"].shape


def test_write_sds(tmp_path):
    streams, _ = synth.ambient_records({"A": (0, 0), "B": (5, 0)},
                                       ["2020-01-01"], fs=4.0, maxlag=10.0)
    paths = synth.write_sds(streams, tmp_path)
    assert len(paths) == 2
    import pathlib
    assert pathlib.Path(paths[0]).parts[-5:] == ("2020", "SY", "A", "HHZ.D",
                                                 "SY.A.00.HHZ.D.2020.001")
    from obspy import read
    assert read(paths[0])[0].stats.npts == 4 * 86400


def test_metrics():
    t = np.linspace(-1, 1, 50)
    r = metrics.recovery(t, 0.8 * t + 5)
    assert r["slope"] == pytest.approx(0.8) and r["corr"] == pytest.approx(1)
    assert r["bias"] == pytest.approx(5)
    df = metrics.compare(t, a=t, b=0.5 * t)
    assert list(df.index) == ["a", "b"] and df.loc["b", "slope"] == pytest.approx(0.5)


def test_reference_ccf_shipped():
    from msnoise.demo.data import reference_ccf
    x, t = reference_ccf("CC")
    assert x.shape == t.shape == (4801,) and np.abs(x).max() == pytest.approx(1)
    x, _ = reference_ccf("AC")
    assert np.argmax(x) == 2400


def test_mwcs_dtt_fit_huber_resists_outliers():
    from msnoise.core.compute import mwcs_dtt_fit
    rng = np.random.default_rng(1)
    tc = np.arange(-60, 61, 2.0)
    m_true = -0.002
    M = np.array([m_true * tc + 0.002 * rng.standard_normal(tc.size)
                  for _ in range(5)])
    M[:, tc == 54] = 0.0          # late windows at the noise level: dt = 0
    M[:, tc == -54] = 0.0
    EM = np.full_like(M, 0.002)
    MCOH = np.full_like(M, 0.9)
    kw = dict(start=10, width=50, wlen=10, mincoh=0.5, maxerr=0.1, maxdtt=0.1)
    ls = mwcs_dtt_fit(M, EM, MCOH, tc, fit="ls", **kw)
    hb = mwcs_dtt_fit(M, EM, MCOH, tc, fit="huber", **kw)
    assert np.all(np.abs(hb["m0"] - m_true) < np.abs(ls["m0"] - m_true))
    np.testing.assert_allclose(hb["m0"], m_true, rtol=0.05)
    np.testing.assert_allclose(hb["m"], m_true, rtol=0.05)
    assert np.all(np.isfinite(hb["em0"])) and np.all(np.isfinite(hb["em"]))


def test_mwcs_low_snr_defaults_beat_legacy():
    """Coherence over K independent frequencies + coherent delay + Huber
    fit recover dv/v at SNR 1 where the MSNoise < 2.0 settings lose ~1/3."""
    from msnoise.core.compute import mwcs_windows, mwcs_dtt_fit
    from msnoise.demo import synth
    fs = 20.0
    taxis = np.arange(-120, 120 + 1 / fs, 1 / fs)
    band, dvv = (0.5, 2.0), 0.3
    G = synth.greens_function(taxis, band=band, distance=10, decay=30, seed=1)
    cur0 = synth.stretch(G, taxis, dvv)
    curs = np.array([synth.add_noise(cur0, taxis, 1.0, band=band, seed=100 + k)
                     for k in range(40)])
    out = {}
    for name, kw, fit in [("legacy", dict(coh_smoothing=0, delay="unwrap"), "ls"),
                          ("new", {}, "huber")]:
        t, M, E, C = mwcs_windows(curs, G, band[0], band[1], fs, taxis[0],
                                  6.0, 1.0, 5, **kw)
        f = mwcs_dtt_fit(M, E, C, t, start=15, width=80, wlen=6.0,
                         mincoh=0.65, maxerr=1e9, maxdtt=0.1, fit=fit)
        out[name] = np.nanmedian(-f["m0"] * 100) / dvv
    assert out["legacy"] < 0.8
    assert out["new"] > 0.88


def test_distance_zero_uses_ac_minlag(monkeypatch):
    from msnoise.core import compute
    from msnoise.demo import dvv, synth
    seen = []
    orig = compute.coda_lag_start

    def spy(*a, **k):
        out = orig(*a, **k)
        seen.append(out)
        return out

    monkeypatch.setattr(compute, "coda_lag_start", spy)
    taxis = synth.lag_axis()
    ref = synth.greens_function(taxis, distance=0.0, velocity=1.0, decay=30.0, seed=1)
    cur = synth.stretch(ref, taxis, 0.2)
    dvv.mwcs(ref, cur, taxis)
    dvv.stretching(ref, cur, taxis, distance=0.0)
    dvv.stretching(ref, cur, taxis, distance=20.0)
    assert seen[:2] == [5.0, 5.0]           # *_ac_minlag default
    assert np.isclose(seen[2], 20.0)        # 20 km / 1 km/s + 0


def test_stretch_exact_near_nyquist():
    """synth.stretch matches the analytic stretch up to 0.4·fs."""
    from msnoise.demo.synth import stretch
    fs = 20.0
    t = np.arange(-120, 120 + 1 / fs / 2, 1 / fs)
    m = np.abs(t) < 100
    for ffs in (0.05, 0.24, 0.31, 0.40):
        f0 = ffs * fs
        x = np.exp(-np.abs(t) / 40) * np.cos(2 * np.pi * f0 * t + 1.0)
        tt = t * 1.005
        ex = np.exp(-np.abs(tt) / 40) * np.cos(2 * np.pi * f0 * tt + 1.0)
        y = stretch(x, t, 0.5)
        err = np.sqrt(np.mean((y[m] - ex[m]) ** 2) / np.mean(ex[m] ** 2))
        assert err < 1e-3, (ffs, err)
