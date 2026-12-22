"""dv/v sign and amplitude on synthetic CCFs; output grid changes.

A positive dv/v (faster medium) makes arrivals earlier:
current(t) = reference(t * (1 + dv/v)), dt = -dv/v * t.

The dv/v kernels give the same answer at any sampling rate and band:
nothing in them should be tuned to 20 Hz, 0.1-1 Hz or maxlag 120 s."""
import numpy as np
import pandas as pd
import pytest
import xarray as xr
from msnoise.core.compute import mwcs
from msnoise.core.io import _xr_insert_or_update
from msnoise.core.signal import compute_wct_dtt, xwt
from msnoise.demo import synth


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
    WXamp, _, _, Wcoh, WXdt, freqs, _ = xwt(coda, cur, FS, ns=0.25, nt=0.25,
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


def test_insert_recomputed_nan_replaces_old_value():
    old = _ds(["2020-01-01", "2020-01-02"], [0.1, 0.2], 1.0)
    new = _ds(["2020-01-02", "2020-01-03"], [0.1, 0.2], np.nan)
    new["DTT"][1] = 3.0
    out = _xr_insert_or_update(old, new).DTT.values[:, 0]
    assert out[0] == 1.0 and np.isnan(out[1]) and out[2] == 3.0


def test_insert_new_grid_replaces():
    old = _ds(["2020-01-01", "2020-01-02"], [0.1, 0.15, 0.2], 1.0)
    new = _ds(["2020-01-02"], [0.1, 0.2], 2.0)
    out = _xr_insert_or_update(old, new)
    assert list(out.frequency.values) == [0.1, 0.2]
    assert out.sizes["times"] == 1 and float(out.DTT.max()) == 2.0


def test_new_file_template_is_not_a_grid_change(tmp_path, caplog):
    """The empty template of a new WCT-DTT file has a 0-length frequency
    axis: the first write must not warn about a grid change."""
    import logging
    from msnoise.core.io import _xr_create_or_open
    tmpl = _xr_create_or_open(str(tmp_path / "none.nc"), name="WCT")
    new = _ds(["2020-01-01"], [0.1, 0.2], 1.0)
    with caplog.at_level(logging.WARNING):
        out = _xr_insert_or_update(tmpl, new)
    assert "another lag/frequency grid" not in caplog.text
    assert list(out.frequency.values) == [0.1, 0.2]


# ── whitening before dv/v (whiten_ccf) ──────────────────────────────────────

def _peaked(n_cycles=2.0):
    """Coda dominated by a narrow 0.17 Hz peak (like a non-whitened CCF)."""
    from scipy.signal import butter, sosfiltfilt
    rng = np.random.default_rng(3)
    x = sosfiltfilt(butter(2, [0.15, 0.2], "bandpass", fs=FS, output="sos"),
                    rng.standard_normal(T.size))
    y = sosfiltfilt(butter(4, [0.1, 1.0], "bandpass", fs=FS, output="sos"),
                    rng.standard_normal(T.size))
    return (x / x.std() + 0.05 * y / y.std()) * np.exp(-np.abs(T) / 40.0)


def _tilt(x, alpha):
    f = np.fft.rfftfreq(x.size, 1 / FS)
    g = np.where(f > 0, (np.maximum(f, 1e-3) / 0.3) ** alpha, 0)
    return np.fft.irfft(np.fft.rfft(x) * g, x.size)


def _stretching(ref, cur, lo=10.0, hi=60.0):
    from msnoise.s10_stretching import apply_coda_mask, stretch_mat_creation
    mid = T.size // 2
    mat, d = stretch_mat_creation(ref, 0.02, 2000)
    apply_coda_mask(mat, mid, lo, hi, FS)
    c = cur.copy()
    apply_coda_mask(c, mid, lo, hi, FS)
    cn = (c - c.mean()) / c.std()
    mn = (mat - mat.mean(1, keepdims=True)) / mat.std(1, keepdims=True)
    return d[np.argmax(mn @ cn)] - 1


def test_whiten_keeps_delay_and_flattens(coda):
    from msnoise.core.signal import whiten_ccf
    cur = np.interp(T - 0.2, T, coda)
    w = whiten_ccf(np.vstack([coda, cur]), T, FS, 0.2, 1.0)
    c = np.correlate(w[1], w[0], "full")
    assert (np.argmax(c) - (T.size - 1)) / FS == pytest.approx(0.2)
    f = np.fft.rfftfreq(T.size, 1 / FS)
    a = np.abs(np.fft.rfft(w[0]))
    assert a[(f < 0.1) | (f > 1.2)].max() < 1e-6 * a.max()   # band-limited


def test_whiten_nan_rows_untouched(coda):
    from msnoise.core.signal import whiten_ccf
    out = whiten_ccf(np.vstack([coda, np.full(T.size, np.nan)]), T, FS, 0.2, 1.0)
    assert np.isnan(out[1]).all() and np.isfinite(out[0]).all()


@pytest.mark.slow
def test_whiten_removes_spurious_stretching_from_spectral_change(coda):
    """No velocity change, only a tilt of the spectrum (Zhan et al. 2013)."""
    from msnoise.core.signal import whiten_ccf
    cur = _tilt(coda, 1.0)
    raw = _stretching(coda, cur)
    w = whiten_ccf(np.vstack([coda, cur]), T, FS, 0.2, 1.0)
    assert abs(_stretching(w[0], w[1])) < max(1e-4, abs(raw) / 10)


def test_whiten_mwcs_peaked_spectrum():
    from msnoise.core.signal import whiten_ccf
    ref = _peaked()
    cur = np.interp(T - 0.2, T, ref)

    def dt(r, c):
        out = mwcs(c, r, 0.1, 1.0, FS, T[0], 12.0, 2.0, 5)
        sel = (np.abs(out[:, 0]) > 15) & (np.abs(out[:, 0]) < 60)
        return np.median(out[sel, 1])

    w = whiten_ccf(np.vstack([ref, cur]), T, FS, 0.1, 1.0)
    assert abs(dt(w[0], w[1]) - 0.2) < abs(dt(ref, cur) - 0.2)
    assert dt(w[0], w[1]) == pytest.approx(0.2, rel=0.05)


def test_whiten_mute_zeroes_early_lags(coda):
    from msnoise.core.signal import whiten_ccf
    spike = coda.copy()
    spike[T.size // 2] += 1000 * np.abs(coda).max()          # zero-lag peak
    w = whiten_ccf(spike, T, FS, 0.2, 1.0, mute=10.0)
    ref = whiten_ccf(coda, T, FS, 0.2, 1.0, mute=10.0)
    sel = np.abs(T) > 20
    # the spike no longer leaks into the coda
    assert np.corrcoef(w[sel], ref[sel])[0, 1] > 0.999


def test_wct_save_merges_batches(tmp_path):
    from msnoise.core.io import xr_load_wct, xr_save_wct

    def batch(days, v):
        t = pd.to_datetime(days)
        f, tau = np.array([1.0, 2.0]), np.linspace(-1, 1, 5)
        a = np.full((len(t), 2, 5), v, dtype="float32")
        return xr.Dataset({k: (("times", "freqs", "taxis"), a) for k in ("WXamp", "Wcoh", "WXdt")},
                          coords={"times": t, "freqs": f, "taxis": tau})
    args = (str(tmp_path), ["p_1", "cc_1"], "wavelet_1", "XX.A", "XX.B", "ZZ", ("1D", "1D"))
    xr_save_wct(*args, batch(["2020-01-01", "2020-01-02"], 1.0))
    xr_save_wct(*args, batch(["2020-01-03"], 2.0))          # next batch: new day only
    ds = xr_load_wct(str(tmp_path), ["p_1", "cc_1", "wavelet_1"], "XX.A", "XX.B", "ZZ", ("1D", "1D"))
    assert ds.sizes["times"] == 3                           # was 1: overwritten
    assert float(ds.WXamp.isel(times=0).mean()) == 1.0 and float(ds.WXamp.isel(times=2).mean()) == 2.0


@pytest.mark.parametrize("fs,band,wlen,maxlag", [
    (20.0, (0.1, 1.0), 12.0, 120.0),
    (100.0, (0.1, 1.0), 12.0, 120.0),
    (100.0, (2.0, 8.0), 3.0, 30.0),
    (5.0, (0.02, 0.2), 60.0, 600.0),
])
def test_mwcs_recovers_dvv_at_any_scale(fs, band, wlen, maxlag):
    from msnoise.core.compute import mwcs_dtt_fit, mwcs_windows
    taxis = np.arange(-maxlag, maxlag + 1 / fs, 1 / fs)
    period = 1 / band[0]
    g = synth.greens_function(taxis, band=band, distance=0, decay=maxlag / 4,
                              direct=0, seed=1)
    dvv = 0.3
    cur = synth.add_noise(synth.stretch(g, taxis, dvv), taxis, 10, band=band, seed=2)
    t, M, E, C = mwcs_windows(cur, g, band[0], band[1], fs, taxis[0], wlen, wlen / 4)
    start = 2 * period
    f = mwcs_dtt_fit(M, E, C, t, start=start, width=maxlag / 2, wlen=wlen,
                     mincoh=0.65, maxerr=1e9, maxdtt=0.1)
    assert -f["m0"][0] * 100 == pytest.approx(dvv, rel=0.1)
    assert np.isfinite(f["em0"][0]) and f["em0"][0] > 0


def test_stretching_edge_is_nan():
    import numpy as np
    from msnoise.demo import synth
    from msnoise.s10_stretching import (apply_coda_mask, stretch_mat_creation,
                                        stretching_measure)
    fs = 20.0
    tax = np.arange(-120, 120 + 1 / fs, 1 / fs)
    mid = tax.size // 2
    g = synth.greens_function(tax, band=(0.5, 2.0), distance=10, velocity=1,
                              decay=30, seed=1)
    cur = np.array([synth.stretch(g, tax, v) for v in (0.2, 1.2)])  # 1.2 % > ±1 %
    rs, dl = stretch_mat_creation(g, 0.01, 1001)
    apply_coda_mask(rs, mid, 15, 45, fs)
    apply_coda_mask(cur, mid, 15, 45, fs)
    d, c, e, _ = stretching_measure(rs, dl, cur)
    assert np.isfinite(d[0]) and np.isnan(d[1]) and np.isnan(e[1])


def test_mwcs_delay_beyond_half_period():
    """A delay beyond 1/(2 freqmin) is found (was clipped silently)."""
    import numpy as np
    from msnoise.core.compute import mwcs_windows
    from msnoise.demo import synth
    fs = 40.0
    tax = np.arange(-30, 30 + 1 / fs, 1 / fs)
    g = synth.greens_function(tax, band=(2.0, 8.0), distance=5, velocity=1,
                              decay=20, seed=2)
    cur = np.interp(tax - 0.3, tax, g)            # 0.3 s > 1/(2*2 Hz)
    t, M, E, C = mwcs_windows(cur[None, :], g, 2.0, 8.0, fs, tax[0], 4.0, 1.0)
    sel = (np.abs(t) > 6) & (np.abs(t) < 20)
    assert np.nanmedian(M[0, sel]) == pytest.approx(0.3, abs=0.02)


def test_stretching_error_includes_the_grid():
    """A stack equal to its reference had an error of 0: all the weight of a mean."""
    from msnoise.s10_stretching import stretch_mat_creation, stretching_measure
    x = np.random.default_rng(1).normal(size=2001)
    rs, dl = stretch_mat_creation(x, 0.02, 1001)
    d, _, e, _ = stretching_measure(rs, dl, x)
    assert d[0] == 1.0
    assert e[0] == pytest.approx(0.04 / 1000 / np.sqrt(12))
