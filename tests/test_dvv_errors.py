"""The reported dv/v errors match the scatter of the estimates (Monte Carlo)."""
import numpy as np
import pytest

from msnoise.demo import synth

FS = 20.0
TAXIS = np.arange(-120, 120 + 1 / FS, 1 / FS)
MID = TAXIS.size // 2
L, W = 15.0, 30.0
BAND = (0.5, 2.0)


@pytest.fixture(scope="module")
def stacks():
    g = synth.greens_function(TAXIS, band=BAND, distance=10, velocity=1,
                              decay=30, seed=1)
    cur0 = synth.stretch(g, TAXIS, 0.1)
    curs = np.array([synth.add_noise(cur0, TAXIS, 1.0, band=BAND, window=(L, L + W),
                                     seed=300 + k) for k in range(60)])
    return g, curs


def test_stretching_error_matches_scatter(stacks):
    from msnoise.s10_stretching import (apply_coda_mask, stretch_mat_creation,
                                        stretching_measure)
    g, curs = stacks
    rs, deltas = stretch_mat_creation(g, 0.02, 2001)
    apply_coda_mask(rs, MID, L, L + W, FS)
    c = apply_coda_mask(curs.copy(), MID, L, L + W, FS)
    d, coef, err, _ = stretching_measure(rs, deltas, c)
    assert 0.8 < np.sqrt(np.mean(err ** 2)) / np.std(d - 1) < 1.25


@pytest.mark.parametrize("coda, noise", [("peak", "peak"), ("peak", "flat"), ("flat", "peak")])
@pytest.mark.parametrize("sides", ["both", "right"])
def test_stretching_error_whatever_the_spectra(coda, noise, sides):
    # Weaver's formula on the filter band gave 0.14, 0.4 and 3.4
    from msnoise.s10_stretching import (apply_coda_mask, stretch_mat_creation,
                                        stretching_measure)
    rng = np.random.default_rng(5)
    n = TAXIS.size
    f = np.fft.rfftfreq(3 * n, 1 / FS)
    flat = ((f > 0.1) & (f < 1)).astype(float)
    S = {"flat": flat, "peak": flat * np.exp(-0.5 * ((f - 0.2) / 0.03) ** 2)}

    def series(name, k):
        X = (rng.normal(size=(k, f.size)) + 1j * rng.normal(size=(k, f.size))) * np.sqrt(S[name])
        return np.fft.irfft(X, 3 * n)[:, n:2 * n]
    keep = apply_coda_mask(np.ones(n), MID, 10, 60, FS, sides=sides) != 0
    ratios = []
    for _ in range(5):
        g = series(coda, 1)[0] * np.exp(-np.abs(TAXIS) / 40)
        x = series(noise, 40)
        x *= np.std(g[keep]) / np.std(x) / 2                     # SNR 2
        rs, deltas = stretch_mat_creation(g, 0.06, 601, keep=keep)
        d, _, err, _ = stretching_measure(rs, deltas, (g + x) * keep)
        ok = np.isfinite(d)
        ratios.append(np.sqrt(np.mean(err[ok] ** 2)) / np.std(d[ok]))
    assert 0.7 < np.median(ratios) < 1.4


@pytest.mark.slow
def test_wct_errors_match_scatter(stacks):
    from msnoise.core.signal import compute_wct_dtt, xwt
    g, curs = stacks
    D, E = [], []
    for c in curs[:30]:
        A, _, _, coh, dt, fr, _ = xwt(g / np.abs(g).max(), c / np.abs(c).max(), FS,
                                      0.25, 0.25, 12, BAND[0], BAND[1])
        d, e, _ = compute_wct_dtt(fr, TAXIS, A, coh, dt, lag_min=L, coda_cycles=5,
                                  mincoh=0, maxdtt=0.02, min_nonzero=0.1,
                                  freqmin=BAND[0], freqmax=BAND[1], nt=0.25)
        D.append(d)
        E.append(e)
    D, E = np.array(D), np.array(E)
    ratio = np.nanmedian(np.nanmedian(E, 0) / np.nanstd(D, 0))
    assert 0.6 < ratio < 1.6


@pytest.mark.slow
def test_wct_decorrelated_is_nan(stacks):
    """A current trace independent of the reference (pure noise) gives NaN
    (phase-consistency test); SNR 1 is kept, as without the test."""
    from msnoise.core.signal import apply_wct, compute_wct_dtt, prepare_ref_wct
    g, curs = stacks
    R = prepare_ref_wct(g, FS, ns=0.6, nt=0.25, vpo=8, freqmin=BAND[0], freqmax=BAND[1])
    kw = dict(lag_min=L, coda_cycles=5, width=W, mincoh=0, maxdtt=0.02,
              min_nonzero=0.1, freqmin=BAND[0], freqmax=BAND[1], nt=0.25, ns=0.6)
    rng = np.random.default_rng(7)

    def valid(x, **k):
        A, _, _, coh, dt, fr, _ = apply_wct(R, x)
        d, e, _ = compute_wct_dtt(fr, TAXIS, A, coh, dt, **kw, **k)
        return np.isfinite(d).any()

    noise = [synth.band_noise(TAXIS.size, FS, BAND, rng) for _ in range(20)]
    assert all(valid(n, pmax=0) for n in noise)          # without the test
    assert sum(valid(n) for n in noise) <= 2
    assert all(valid(c) for c in curs[:20])


def _wct_hf(curs, g, t, lagmap=True):
    """2-8 Hz WCT dt/t (dv/v %) and errors per frequency, 30-s window."""
    from msnoise.core import signal as S
    R = S.prepare_ref_wct(g, 50.0, freqmin=2.0, freqmax=8.0)
    D, E = [], []
    for c in curs:
        A, _, _, coh, dt, fr, _ = S.apply_wct(R, c)
        d, e, _ = S.compute_wct_dtt(fr, t, A, coh, dt, lag_min=15.0, coda_cycles=5,
                                    width=30.0, mincoh=0, maxdtt=0.02, min_nonzero=0.1,
                                    freqmin=2.0, freqmax=8.0, kappa=S.wct_kappa(R),
                                    lagmap=S.wct_lagmap(R) if lagmap else None)
        D.append(-d * 100)
        E.append(e * 100)
    return np.array(D), np.array(E), fr[(fr >= 2.0) & (fr <= 8.0)]


def test_wct_lagmap_leaves_out_stretch_misfit():
    """Noise-free 2-8 Hz, dv/v 0.1 %: the delays depart from t/kappa with the
    reference (a misfit proportional to dv/v, no scatter); the errors
    against the lag map leave it out."""
    t = synth.lag_axis(60.0, 50.0)
    g = synth.greens_function(t, band=(2.0, 8.0), distance=10, velocity=1,
                              decay=40, seed=1)
    cur = synth.stretch(g, t, 0.1)[None, :]
    D, E0, _ = _wct_hf(cur, g, t, lagmap=False)
    _, E1, _ = _wct_hf(cur, g, t)
    np.testing.assert_allclose(D, 0.1, rtol=0.03)
    assert np.nanmedian(E1 / E0) < 0.15          # 0.08


@pytest.mark.slow
def test_wct_errors_match_scatter_high_frequency():
    """2-8 Hz, SNR 10, dv/v 0.1 %, 30-s window (60-240 periods): errors were
    ~1.5x the scatter before the lag map and tau = 2.7 periods."""
    from msnoise.core.signal import wct_independent_frequencies
    t = synth.lag_axis(60.0, 50.0)
    band = (2.0, 8.0)
    g = synth.greens_function(t, band=band, distance=10, velocity=1, decay=40, seed=11)
    cur0 = synth.stretch(g, t, 0.1)
    curs = [synth.add_noise(cur0, t, 10.0, band=band, window=(15.0, 45.0), seed=500 + k)
            for k in range(40)]
    D, E, f = _wct_hf(curs, g, t)
    ratio = np.nanmedian(np.nanmedian(E, 0) / np.nanstd(D, 0, ddof=1))
    assert 0.8 < ratio < 1.3
    band_err = np.nanmedian(E, 1) / np.sqrt(wct_independent_frequencies(f.min(), f.max(), 0.6))
    ratio_b = np.median(band_err) / np.std(np.nanmedian(D, 1), ddof=1)
    assert 0.75 < ratio_b < 1.35


def test_wct_err_inflation():
    from msnoise.core.signal import WCT_TAU_PERIODS, _wct_err_inflation
    k = WCT_TAU_PERIODS * np.sqrt(2.0) / 1.0 * 20.0       # 1 Hz, nt 0.25, 20 Hz
    # many independent samples: sqrt(tau fs)
    assert _wct_err_inflation(1.0, 0.25, 20.0, 1e6) == pytest.approx(np.sqrt(k), rel=1e-4)
    # few: the residuals underestimate the scatter, N/(N-1)
    assert _wct_err_inflation(1.0, 0.25, 20.0, 3 * k) == pytest.approx(np.sqrt(1.5 * k))
    # fewer than 1.5 independent samples: capped at N = 1.5
    assert _wct_err_inflation(1.0, 0.25, 20.0, k / 2) == pytest.approx(np.sqrt(3 * k / 2))


def test_wct_independent_frequencies():
    from msnoise.core.signal import wct_independent_frequencies
    assert wct_independent_frequencies(0.1, 1.0) == pytest.approx(np.log(10) / 0.46)
    assert wct_independent_frequencies(1.0, 1.1) == 1.0


def test_mwcs_errors_match_scatter(stacks):
    from msnoise.core.compute import mwcs_dtt_fit, mwcs_windows
    g, curs = stacks
    t, M, E, C = mwcs_windows(curs, g, BAND[0], BAND[1], FS, TAXIS[0], 6.0, 1.0)
    sel = np.flatnonzero((np.abs(t) >= L + 3) & (np.abs(t) <= L + W - 3))
    rsd = [1.4826 * np.nanmedian(np.abs(M[:, j] - np.nanmedian(M[:, j]))) for j in sel]
    ratio_w = np.nanmedian(np.nanmedian(E[:, sel], 0) / rsd)
    assert 0.7 < ratio_w < 1.5
    f = mwcs_dtt_fit(M, E, C, t, start=L, width=W, wlen=6.0, mincoh=0.65,
                     maxerr=1e9, maxdtt=0.1)
    ratio = np.sqrt(np.nanmean(f["em0"] ** 2)) / np.nanstd(f["m0"])
    assert 0.7 < ratio < 1.6


def test_mwcs_decorrelated_is_nan(stacks):
    """A current trace independent of the reference (pure noise) gives NaN
    (phase test); SNR 1 is kept. The coherence and error gates are off, so
    that the test alone decides."""
    from msnoise.core.compute import mwcs_dtt_fit, mwcs_windows
    g, curs = stacks
    rng = np.random.default_rng(11)
    noise = np.array([synth.band_noise(TAXIS.size, FS, BAND, rng) for _ in range(20)])
    kw = dict(start=L, width=W, wlen=12.0, mincoh=0.0, maxerr=0.0, maxdtt=0.02)
    for x, kept in ((noise, False), (curs[:20], True)):
        t, M, E, C, ph = mwcs_windows(x, g, BAND[0], BAND[1], FS, TAXIS[0], 12.0, 2.0,
                                      return_gamma=True)
        off = mwcs_dtt_fit(M, E, C, t, **kw)
        on = mwcs_dtt_fit(M, E, C, t, gamma=ph, **kw)
        valid = np.isfinite(on["m0"])
        if kept:
            assert valid.all() and np.all(on["p"] < 1e-6)
            assert np.array_equal(on["m0"], off["m0"])
        else:
            assert np.isfinite(off["m0"]).sum() >= 15      # gates off: values
            assert valid.sum() <= 2


def test_mwcs_bin_correlation():
    from msnoise.core.compute import (_taper_enbw, mwcs_bin_correlation,
                                      mwcs_error_inflation)
    # zero-padding term: ENBW of the squared 85 % cosine taper times p
    assert _taper_enbw(1000) == pytest.approx(1.74, abs=0.01)
    assert mwcs_bin_correlation(4.0, 0, 120) == pytest.approx(4 * _taper_enbw(120))
    # hann(3) = [0, 1, 0]: h = 1 does not smooth
    assert mwcs_bin_correlation(4.0, 1) == mwcs_bin_correlation(4.0, 0)
    assert mwcs_bin_correlation(0.0, 6) == pytest.approx(8.0)   # 4h/3
    # many bins: the factor is B; few bins: larger, bounded by 2B
    assert mwcs_error_inflation(10.0, 1e6) == pytest.approx(10.0, rel=1e-4)
    assert mwcs_error_inflation(10.0, 40) == pytest.approx(10 * 39 / 30)
    assert mwcs_error_inflation(10.0, 12) == pytest.approx(20.0)
    assert mwcs_error_inflation(10.0, 5) == pytest.approx(20.0)
    assert np.all(np.diff(mwcs_error_inflation(10.0, np.arange(2, 200))) <= 0)


def test_mwcs_errors_short_window_strong_smoothing(stacks):
    """Few band bins per correlation length (n < 2B): the residuals
    underestimate their variance; the error accounts for it."""
    from msnoise.core.compute import mwcs_windows
    g, curs = stacks
    t, M, E, C = mwcs_windows(curs, g, BAND[0], BAND[1], FS, TAXIS[0], 4.0, 1.0,
                              smoothing_half_win=15)
    sel = np.flatnonzero((np.abs(t) >= L + 2) & (np.abs(t) <= L + W - 2))
    rsd = [1.4826 * np.nanmedian(np.abs(M[:, j] - np.nanmedian(M[:, j]))) for j in sel]
    # calibrated on the mean squared error
    ratio_w = np.nanmedian(np.sqrt(np.nanmean(E[:, sel] ** 2, 0)) / rsd)
    assert 0.8 < ratio_w < 1.5


def test_mwcs_window_overlap():
    from msnoise.core.compute import mwcs_window_overlap
    assert mwcs_window_overlap(12, 12) == 1.0
    assert mwcs_window_overlap(12, 24) == 1.0
    assert 3.0 < mwcs_window_overlap(12, 2) < 4.0


def test_mwcs_dtt_ignores_nan_window():
    """One NaN window in the lag window no longer turns the row into NaN."""
    from msnoise.core.compute import mwcs_dtt_fit
    t = np.arange(-40.0, 40.1, 2.0)
    M = (0.001 * t)[None, :].copy()
    E = np.full_like(M, 0.01)
    C = np.full_like(M, 0.9)
    M[0, np.argmin(abs(t - 20))] = np.nan
    E[0, np.argmin(abs(t - 20))] = np.nan
    f = mwcs_dtt_fit(M, E, C, t, start=10, width=25, wlen=6.0, mincoh=0.5,
                     maxerr=1e9, maxdtt=0.1)
    assert f["m0"][0] == pytest.approx(0.001, rel=1e-6)


def test_mwcs_dtt_intercept_errors_match_scatter(stacks):
    """The slope error with intercept (em) is calibrated like em0, on the
    mean squared error. (median(em) / std(m) is not a calibration: the
    errors of rows with few windows are large, and so is their scatter.)"""
    from msnoise.core.compute import mwcs_dtt_fit, mwcs_windows
    g, curs = stacks
    t, M, E, C = mwcs_windows(curs, g, BAND[0], BAND[1], FS, TAXIS[0], 6.0, 1.0)
    f = mwcs_dtt_fit(M, E, C, t, start=L, width=W, wlen=6.0, mincoh=0.65,
                     maxerr=1e9, maxdtt=0.1)
    for k in ("m", "m0"):
        ratio = np.nanmean(f["e" + k] ** 2) / np.nanvar(f[k])
        assert 0.7 < ratio < 1.4, (k, ratio)        # m 1.02, m0 1.00


@pytest.fixture(scope="module")
def stacks_lf():
    """0.1-1 Hz, 12-s windows (defaults), SNR 1 and 2, 150 realisations."""
    band, fs, start, width = (0.1, 1.0), 20.0, 10.0, 30.0
    tax = synth.lag_axis(maxlag=start + width + 12.0, fs=fs)
    g = synth.greens_function(tax, band=band, distance=10.0, velocity=2.0,
                              decay=20.0, seed=0)
    out = {}
    for snr in (1.0, 2.0):
        out[snr] = np.array([synth.add_noise(g, tax, snr, band=band,
                                             window=(start, start + width),
                                             seed=int(1000 * snr) + k)
                             for k in range(150)])
    return g, tax, out


def test_mwcs_window_errors_rms_snr2(stacks_lf):
    """Window errors (EM) against the scatter of the delays (std, not a
    robust spread), coherent windows, 0.1-1 Hz, SNR 2: about 1."""
    from msnoise.core.compute import mwcs_windows
    g, tax, curs = stacks_lf
    t, M, E, C = mwcs_windows(curs[2.0], g, 0.1, 1.0, 20.0, tax[0], 12.0, 2.0,
                              effective_time=False)
    sel = np.flatnonzero((np.abs(t) >= 16) & (np.abs(t) <= 34))
    M, E = M[:, sel], E[:, sel]
    keep = C[:, sel] >= 0.65
    M, E = np.where(keep, M, np.nan), np.where(keep, E, np.nan)
    r = np.sqrt(np.nanmean(E ** 2, 0) / np.nanvar(M, 0))
    assert 0.85 < np.median(r) < 1.25


@pytest.mark.parametrize("snr", [1.0, 2.0])
def test_mwcs_dtt_errors_rms_low_frequency(stacks_lf, snr):
    """dt/t errors with and without intercept, step defaults (Huber,
    mincoh 0.65, error limit 0.2 cycle, phase test), 0.1-1 Hz: rms of the
    errors / std of the estimates 0.9-1.2 at SNR 1 and 2 (the median error
    is lower at SNR 1: skewed errors)."""
    from msnoise.core.compute import mwcs_dtt_fit, mwcs_windows
    g, tax, curs = stacks_lf
    t, M, E, C, gd = mwcs_windows(curs[snr], g, 0.1, 1.0, 20.0, tax[0], 12.0, 2.0,
                                  return_gamma=True)
    f = mwcs_dtt_fit(M, E, C, t, 10.0, 30.0, 12.0, mincoh=0.65,
                     maxerr=0.2 / 0.55, maxdtt=0.02, gamma=gd)
    for k in ("m0", "m"):
        ok = np.isfinite(f[k])
        assert ok.mean() > 0.9
        ratio = np.sqrt(np.mean(f["e" + k][ok] ** 2)) / np.std(f[k][ok])
        assert 0.8 < ratio < 1.4, (k, ratio)

def _fourier_stretch(x, t, dvv):
    """x(t (1 + dvv/100)) by band-limited (Fourier) interpolation: exact at
    every frequency, unlike the cubic spline of synth.stretch near Nyquist."""
    n, dt = x.size, t[1] - t[0]
    X, f = np.fft.rfft(x), np.fft.rfftfreq(n, dt)
    w = np.full(f.size, 2.0)
    w[0] = 1.0
    if n % 2 == 0:
        w[-1] = 1.0
    tn = t * (1 + dvv / 100.0) - t[0]
    return np.real(np.exp(2j * np.pi * np.outer(tn, f)) @ (X * w)) / n


def _wct_run(g, curs, t, fs, band, ns=0.6, kappa=True, pmax=0.0, lag_min=5.0):
    """dv/v (%) and errors per frequency, defaults of the WCT steps."""
    from msnoise.core import signal as S
    R = S.prepare_ref_wct(g, fs, ns, 0.25, 8, band[0], band[1])
    D, E = [], []
    for c in curs:
        A, _, _, coh, dt, fr, _ = S.apply_wct(R, c)
        d, e, _ = S.compute_wct_dtt(fr, t, A, coh, dt, lag_min=lag_min, coda_cycles=5,
                                    width=30.0, mincoh=0.0, maxdtt=0.02, min_nonzero=0.1,
                                    freqmin=band[0], freqmax=band[1], ns=ns, pmax=pmax,
                                    kappa=S.wct_kappa(R) if kappa else None,
                                    lagmap=S.wct_lagmap(R) if kappa else None)
        D.append(-d * 100)
        E.append(e * 100)
    return np.array(D), np.array(E), fr[(fr >= band[0]) & (fr <= band[1])]


def test_wct_delay_calibrated_at_band_edges():
    """phase / (2 pi f) at the nominal frequency of the scale: 0.91 of the
    delay at 2 Hz, 1.02-1.07 near 0.5 Hz (0.5-2 Hz band, noise-free). The
    calibration kappa (and the lag map) bring every frequency within 2.5 %."""
    fs, band, dvv = 8.0, (0.5, 2.0), 0.05
    t = synth.lag_axis(60.0, fs)
    ratios = {True: [], False: []}
    for seed in range(2):
        g = synth.greens_function(t, band=(0.35, 2.6), distance=5, decay=30, seed=seed)
        cur = _fourier_stretch(g, t, dvv)
        for k in (True, False):
            D, _, _ = _wct_run(g, [cur], t, fs, band, kappa=k, lag_min=3.0)
            ratios[k].append(D[0] / dvv)
    on, off = np.mean(ratios[True], 0), np.mean(ratios[False], 0)
    np.testing.assert_allclose(on, 1.0, atol=0.03)
    assert np.max(np.abs(off - 1.0)) > 0.05


def test_wct_band_error_follows_scale_smoothing():
    """Band-average error with wct_ns_octaves = 1: N_f from
    wct_independent_frequencies(ns) matches the scatter; N_f without the
    smoothing (5.0 instead of 2.8 for 0.1-1 Hz) gives 0.75 of it."""
    from msnoise.core.signal import wct_independent_frequencies
    fs, band, ns = 4.0, (0.1, 1.0), 1.0
    t = synth.lag_axis(80.0, fs)
    gb = (0.07, 1.3)
    g = synth.greens_function(t, band=gb, distance=10, velocity=2, decay=30, seed=100)
    cur0 = _fourier_stretch(g, t, 0.05)
    curs = [synth.add_noise(cur0, t, 3.0, band=gb, window=(5.0, 80.0), seed=k)
            for k in range(40)]
    D, E, f = _wct_run(g, curs, t, fs, band, ns=ns)
    scatter = np.std(np.nanmean(D, 1), ddof=1)
    rms = lambda n: np.sqrt(np.nanmean((np.nanmean(E, 1) / np.sqrt(n)) ** 2))
    with_ns = rms(wct_independent_frequencies(f.min(), f.max(), ns)) / scatter
    without = rms(wct_independent_frequencies(f.min(), f.max(), 0.0)) / scatter
    assert 0.8 < with_ns < 1.3
    assert without < with_ns
    assert wct_independent_frequencies(0.1, 1.0, 1.0) == pytest.approx(
        np.log(10) / np.hypot(0.46, np.log(2)))


@pytest.mark.slow
def test_wct_phase_test_calibration_independent_coda():
    """p-values of the phase-consistency test on a current coda independent
    of the reference (same envelope, no shared pulse), 0.5-2 Hz: P(p <= a)
    close to a. This reference, 120 traces: 7.5 % at 0.05, 27.5 % at 0.2;
    4 references x 50 traces: 5.0 and 20.0 %."""
    import msnoise.core.signal as S
    fs, band = 8.0, (0.5, 2.0)
    t = synth.lag_axis(45.0, fs)
    gb = (0.35, 2.6)
    g = synth.greens_function(t, band=gb, distance=10, decay=30, direct=0, seed=200)
    curs = [synth.greens_function(t, band=gb, distance=10, decay=30, direct=0,
                                  seed=9000 + k) for k in range(120)]
    P = []
    orig = S._wct_phase_pvalue

    def rec(*a, **k):
        P.append(orig(*a, **k))
        return P[-1]
    S._wct_phase_pvalue = rec
    try:
        _wct_run(g, curs, t, fs, band, pmax=1.0)
    finally:
        S._wct_phase_pvalue = orig
    P = np.array(P).reshape(120, 3)               # the band, then its two octaves
    print("p <= 0.05:", np.mean(P <= 0.05, axis=0), "p <= 0.2:", np.mean(P <= 0.2, axis=0))
    assert (np.mean(P <= 0.05, axis=0) <= 0.11).all()
    assert (np.mean(P <= 0.2, axis=0) >= 0.08).all() and (np.mean(P <= 0.2, axis=0) <= 0.33).all()
