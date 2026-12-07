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
    d, coef, err, _ = stretching_measure(rs, deltas, c, 0.02, 2001,
                                         band=BAND, sampling_rate=FS)
    ratio = np.median(err) / np.std(d - 1)
    assert 0.8 < ratio < 1.6
    # the old error (half width of the peak) is a resolution, far larger
    _, _, hwhm, _ = stretching_measure(rs, deltas, c, 0.02, 2001)
    assert np.median(hwhm) > 10 * np.std(d - 1)


def test_weaver_error_formula():
    from msnoise.s10_stretching import weaver_error
    # constant-energy window on both sides: Weaver's eq. 20 with 2(t2³ - t1³)
    ref = np.zeros(TAXIS.size)
    sel = (np.abs(TAXIS) >= L) & (np.abs(TAXIS) <= L + W)
    ref[sel] = 1.0
    X = 0.8
    wc, T = np.pi * sum(BAND), 1 / (BAND[1] - BAND[0])
    i_lag = 3 * np.sum(TAXIS[sel] ** 2) / FS
    expected = np.sqrt(1 - X ** 2) / (2 * X) * np.sqrt(
        6 * np.sqrt(np.pi / 2) * T / (wc ** 2 * i_lag))
    # the envelope (smoothed over one period) dips at the window edges: ~1 %
    assert weaver_error(X, ref, FS, BAND) == pytest.approx(expected, rel=0.03)
    assert i_lag == pytest.approx(2 * ((L + W) ** 3 - L ** 3), rel=0.01)
    assert np.isnan(weaver_error(-0.1, ref, FS, BAND))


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
