"""Time and lag windows: labels, edges, grids.

Conventions checked here:

* a moving stack labelled ``L`` holds the data of ``[L - rolling, L)``
  (label = END of the window, on a fixed epoch grid);
* lag windows keep ``minlag <= |lag| <= maxlag2``, mirror-symmetric;
* the lag axis has ``2 * round(maxlag * fs) + 1`` samples, spacing ``1/fs``;
* preprocessed traces have their samples on the ``cc_sampling_rate`` grid.
"""
import logging
from types import SimpleNamespace as NS

import numpy as np
import pandas as pd
import pytest
import xarray as xr


# ── stack labels ─────────────────────────────────────────────────────────────

def _labels(mask, t):
    return [str(x)[5:16] for x in pd.DatetimeIndex(t)[mask]]


def test_labels_for_days_daily_noncontiguous():
    from msnoise.core.workflow import labels_for_days
    t = pd.date_range("2020-01-01", "2020-01-15", freq="1D")
    m = labels_for_days(t, ["2020-01-03", "2020-01-10"], ("1D", "1D"))
    assert _labels(m, t) == ["01-04 00:00", "01-11 00:00"]


def test_labels_for_days_rolling_longer_than_step():
    from msnoise.core.workflow import labels_for_days
    t = pd.date_range("2020-01-01", "2020-01-15", freq="1D")
    m = labels_for_days(t, ["2020-01-03"], ("2D", "1D"))
    assert _labels(m, t) == ["01-04 00:00", "01-05 00:00"]


def test_labels_for_days_subdaily():
    from msnoise.core.workflow import labels_for_days
    t = pd.date_range("2020-01-02", "2020-01-05", freq="6h")
    m = labels_for_days(t, ["2020-01-03"], ("12h", "6h"))
    assert _labels(m, t) == ["01-03 06:00", "01-03 12:00", "01-03 18:00",
                             "01-04 00:00", "01-04 06:00"]


def test_rolled_stack_grid_independent_of_batch_start():
    from msnoise.s04_stack_mov import sample_rolled_stack

    def labels(first):
        t = pd.date_range(first, "2020-01-31", freq="1D")
        xx = xr.Dataset({"CCF": (("times", "taxis"), np.ones((len(t), 3)))},
                        coords={"times": t, "taxis": [-1., 0., 1.]})
        return list(sample_rolled_stack(xx, "5D").times.values[:3])

    assert labels("2020-01-01") == labels("2020-01-03")


def test_rolled_stack_label_is_window_end():
    """A stack labelled L uses rows (windows) up to, not after, L."""
    from msnoise.s04_stack_mov import sample_rolled_stack
    t = pd.date_range("2020-01-01", periods=48, freq="1h")
    xx = xr.Dataset({"CCF": (("times", "taxis"),
                             np.arange(48.)[:, None] * np.ones((1, 3)))},
                    coords={"times": t, "taxis": [-1., 0., 1.]})
    out = sample_rolled_stack(xx, "6h")
    # rows are labelled by window END; label 06:00 -> last row of
    # (00:00, 06:00] = the row ending at 06:00
    assert float(out.CCF.sel(times="2020-01-01 06:00")[0]) == 6.0


# ── lag axis and lag windows ────────────────────────────────────────────────

@pytest.mark.parametrize("maxlag,fs", [(120, 20), (1.15, 20), (120.03, 20),
                                       (100, 12.5), (0.7, 30)])
def test_t_axis_matches_cc_lags(maxlag, fs):
    from msnoise.core.workflow import get_t_axis
    t = get_t_axis(NS(cc=NS(maxlag=maxlag, cc_sampling_rate=fs)))
    n = int(round(maxlag * fs))
    assert t.size == 2 * n + 1                 # myCorr2 output length
    assert abs(t[n]) < 1e-9
    assert np.allclose(np.diff(t), 1.0 / fs)


def test_coda_mask_symmetric_inclusive():
    from msnoise.s10_stretching import apply_coda_mask
    x = apply_coda_mask(np.ones(21), 10, 0.2, 0.4, 10)
    k = np.arange(21) - 10
    assert np.array_equal(x.astype(bool), (np.abs(k) >= 2) & (np.abs(k) <= 4))
    # the 2-D path (current CCFs) masks every row the same way
    x2 = apply_coda_mask(np.ones((3, 21)), 10, 0.2, 0.4, 10)
    assert all(np.array_equal(r, x) for r in x2)


def test_coda_mask_non_integer_rate():
    from msnoise.s10_stretching import apply_coda_mask
    sr, n = 12.5, 2001
    mid = n // 2
    d = apply_coda_mask(np.ones(n), mid, 10.0, 40.0, sr)
    assert (d[mid - 124:mid + 125] == 0).all()      # |lag| < round(10*12.5)
    assert d[mid - 125] == 1 and d[mid + 125] == 1


def test_coda_mask_beyond_maxlag_keeps_coda():
    from msnoise.s10_stretching import apply_coda_mask
    x = apply_coda_mask(np.ones(21), 10, 0.2, 5.0, 10)
    assert x.sum() == 18                       # all but |k| < 2 (3 samples)


@pytest.mark.parametrize("sides,keep", [("left", lambda k: k < 0),
                                        ("right", lambda k: k > 0)])
def test_coda_mask_sides(sides, keep):
    from msnoise.s10_stretching import apply_coda_mask
    x = apply_coda_mask(np.ones((2, 21)), 10, 0.2, 0.4, 10, sides)
    k = np.arange(21) - 10
    assert np.array_equal(x[0].astype(bool),
                          (np.abs(k) >= 2) & (np.abs(k) <= 4) & keep(k))


def test_coda_mask_bad_side():
    from msnoise.s10_stretching import apply_coda_mask
    with pytest.raises(ValueError):
        apply_coda_mask(np.ones(21), 10, 0.2, 0.4, 10, sides="up")


def test_mwcs_window_centres_exact():
    from msnoise.core.compute import mwcs
    fs, n = 20.0, 2401
    t = (np.arange(n) - n // 2) / fs
    x = np.random.default_rng(0).standard_normal(n)
    out = mwcs(x, x, 0.5, 2.0, fs, t[0], 12.0, 2.0, 0, effective_time=False)
    first = t[0] + (240 - 1) / 2 / fs          # centre of samples 0..239
    assert out[0, 0] == pytest.approx(first)
    assert np.allclose(np.diff(out[:, 0]), 2.0)
    # effective lags: within each window
    eff = mwcs(x, x, 0.5, 2.0, fs, t[0], 12.0, 2.0, 0)[:, 0]
    assert np.all(np.abs(eff - out[:, 0]) <= 6.0)
    assert np.all(np.diff(eff) > 0)


def test_mwcs_effective_lags_increase():
    """Effective lags of short overlapping windows on a peaky reference
    (an autocorrelation-like trace) never make the lag axis go back."""
    from msnoise.core.compute import mwcs_windows
    fs, n = 20.0, 4801
    t = (np.arange(n) - n // 2) / fs
    rng = np.random.default_rng(3)
    x = rng.standard_normal(n) * np.exp(-np.abs(t) / 15.0)
    x[np.abs(t) < 1.0] += 20.0 * np.cos(2 * np.pi * 1.0 * t[np.abs(t) < 1.0])
    for k in range(5):
        x[rng.integers(0, n)] += 30.0          # isolated bursts
    tc, *_ = mwcs_windows(x, x, 0.5, 2.0, fs, t[0], 12.0, 0.5, 5)
    assert np.all(np.diff(tc) > 0)


def test_mwcs_wct_unbiased_noise_free():
    """A dv/v on a decaying synthetic coda: the delays are measured where
    the energy is (MWCS) and with the frequency of the signal (WCT)."""
    from msnoise.demo import synth
    from msnoise.core.compute import mwcs_windows, mwcs_dtt_fit
    from msnoise.core import signal as S
    fs, band, dvv = 50.0, (2.0, 8.0), 0.1
    t = synth.lag_axis(150.0, fs)
    g = synth.greens_function(t, band=band, distance=10.0, velocity=1.0, decay=40.0, seed=1)
    cur = synth.stretch(g, t, dvv)
    tc, M, E, C = mwcs_windows(cur, g, band[0], band[1], fs, t[0], 2.0, 0.5, 5)
    f = mwcs_dtt_fit(M, E, C, tc, start=15.0, width=30.0, wlen=2.0, mincoh=0.65,
                     maxerr=0.1, maxdtt=0.02, fit="huber")
    assert -f["m0"][0] * 100 == pytest.approx(dvv, rel=0.01)
    R = S.prepare_ref_wct(g, fs, freqmin=band[0], freqmax=band[1])
    A, _, _, coh, dt, fr, _ = S.apply_wct(R, cur)
    kap = S.wct_kappa(R)
    d, _, _ = S.compute_wct_dtt(fr, t, A, coh, dt, lag_min=15.0, coda_cycles=5,
                                width=30.0, mincoh=0.0, maxdtt=0.02,
                                min_nonzero=0.1, freqmin=band[0], freqmax=band[1],
                                kappa=kap)
    m = (fr >= band[0]) & (fr <= band[1])
    np.testing.assert_allclose(-np.asarray(d)[m] * 100, dvv, rtol=0.02)


# ── sample grid after preprocessing ─────────────────────────────────────────

def _trace(x, off, sr, sta):
    from obspy import Trace, UTCDateTime
    tr = Trace(x[off:off + 360000].copy())
    tr.stats.sampling_rate = sr
    tr.stats.starttime = UTCDateTime("2020-01-01") + off / sr
    tr.stats.network, tr.stats.station, tr.stats.channel = "XX", sta, "HHZ"
    return tr


@pytest.mark.parametrize("method", ["Decimate", "Lanczos"])
def test_preprocessed_samples_on_cc_grid(method):
    from obspy import Stream
    from msnoise.core.preprocessing import apply_preprocessing_to_stream
    x = np.random.default_rng(0).standard_normal(360010).astype(np.float32)
    pp = NS(preprocess_highpass=0.01, preprocess_lowpass=8.0,
            cc_sampling_rate=20.0, preprocess_taper_length=20,
            preprocess_max_gap=10, resampling_method=method,
            remove_response=False, response_prefilt=None)
    st = apply_preprocessing_to_stream(
        Stream([_trace(x, 0, 100., "A"), _trace(x, 1, 100., "B")]),
        NS(preprocess=pp, global_=NS()), None, logger=logging.getLogger("t"))
    for tr in st:
        assert tr.stats.starttime.ns % 50_000_000 == 0   # 20 Hz grid
    a, b = st.select(station="A")[0], st.select(station="B")[0]
    i = int(round((b.stats.starttime - a.stats.starttime) * 20))
    m = min(a.stats.npts - i, b.stats.npts) - 4000
    assert np.corrcoef(a.data[i + 2000:i + m], b.data[2000:m])[0, 1] > 0.9999


def test_phase_shift_grid_not_dividing_a_second():
    """12.5 Hz (0.08 s): the grid is multiples of delta since the epoch."""
    from obspy import Trace, UTCDateTime
    from msnoise.core.signal import check_and_phase_shift
    tr = Trace(np.random.default_rng(1).standard_normal(5000))
    tr.stats.sampling_rate = 12.5
    tr.stats.starttime = UTCDateTime("2020-01-01T00:00:01.03")
    check_and_phase_shift(tr)
    assert tr.stats.starttime.ns % 80_000_000 == 0


def test_decimate_tolerates_header_rate_offset():
    from obspy import Stream
    from msnoise.core.preprocessing import apply_preprocessing_to_stream
    x = np.random.default_rng(0).standard_normal(360010).astype(np.float32)
    pp = NS(preprocess_highpass=0.01, preprocess_lowpass=8.0,
            cc_sampling_rate=20.0, preprocess_taper_length=20,
            preprocess_max_gap=10, resampling_method="Decimate",
            remove_response=False, response_prefilt=None)
    tr = _trace(x, 0, 100.0001, "A")
    st = apply_preprocessing_to_stream(
        Stream([tr]), NS(preprocess=pp, global_=NS()), None,
        logger=logging.getLogger("t"))
    assert len(st) == 1 and st[0].stats.sampling_rate == 20.0


def test_one_channel_per_component():
    from obspy import Stream
    from msnoise.core.preprocessing import one_channel
    x = np.zeros(360010, dtype=np.float32)
    a, b = _trace(x, 0, 100., "A"), _trace(x, 0, 40., "A")
    b.stats.channel = "BHZ"
    st, chans, best = one_channel(Stream([b, a]))
    assert chans == ["BHZ", "HHZ"] and best == "HHZ"
    assert [tr.stats.channel for tr in st] == ["HHZ"]
    st, chans, best = one_channel(Stream([a]))
    assert chans == ["HHZ"] and len(st) == 1


def test_parse_rolling_ref_float_windows():
    from msnoise.core.workflow import parse_rolling_ref
    assert parse_rolling_ref("-5.0", "-1") == ("rows", -5, -1)
    with pytest.raises(ValueError):
        parse_rolling_ref("-5.5", "-1")


def test_band_window_after_one_bit():
    import scipy.fft as sf
    from msnoise.core.compute import whiten2, band_window
    from msnoise.core.signal import winsorizing
    fs, n = 20.0, 36000
    nfft = sf.next_fast_len(n)
    F = sf.fft(np.random.default_rng(1).standard_normal((2, n)), nfft, axis=1)
    fv = sf.fftfreq(nfft, 1 / fs)[:nfft // 2]
    sel = np.where((fv >= 0.5) & (fv <= 1.0))[0]
    nap = max(3, int(round(0.1 * 0.5 / (fv[1] - fv[0]))))
    low, p1, p2, high = sel[0] - nap, sel[0], sel[-1], sel[-1] + nap
    whiten2(F, nfft, low, high, p1, p2, np.zeros(1), "B")
    G = winsorizing(F.copy(), -1, input="fft", nfft=nfft)
    P = np.abs(G[0, :nfft // 2]) ** 2
    out = 1 - P[(fv >= 0.45) & (fv <= 1.05)].sum() / P.sum()
    assert out > 0.1                       # one-bit spreads power out of band
    G *= band_window(nfft, low, high, p1, p2)[None, :]
    P = np.abs(G[0, :nfft // 2]) ** 2
    assert 1 - P[(fv >= 0.45) & (fv <= 1.05)].sum() / P.sum() < 1e-9
    assert np.abs(sf.ifft(G, axis=1).imag).max() < 1e-9   # still real


def test_day_windows_on_midnight_grid():
    from obspy import Stream, UTCDateTime
    from msnoise.core.signal import day_windows
    fs = 20.0
    x = np.zeros(int(20 * 3600 * fs), dtype=np.float32)
    tr = _trace(x, 0, fs, "A")
    tr.stats.starttime = UTCDateTime("2020-01-01T03:17:00.05")
    w = list(day_windows(Stream([tr]), "2020-01-01", 1800.0, 0.0, 1 / fs))
    starts = [ws[0].stats.starttime for ws in w]
    full = [ws for ws in w if ws[0].stats.npts == 36000]
    assert all(((s - UTCDateTime("2020-01-01")) % 1800) < 1.0 for s in starts[1:])
    assert len(full) == len(w) - 2          # first and last windows partial
    assert full[-1][0].stats.endtime < UTCDateTime("2020-01-02")


def test_wct_wrapped_delays_with_kappa():
    """2-8 Hz, 0.5 %: delays up to ~1.8 periods at 8 Hz. The phase-circle
    fit on the effective lags t/kappa keeps the 1/f wrap period."""
    from msnoise.demo import synth
    from msnoise.core import signal as S
    fs, band, dvv = 50.0, (2.0, 8.0), 0.5
    t = synth.lag_axis(150.0, fs)
    g = synth.greens_function(t, band=band, distance=10.0, velocity=1.0, decay=40.0, seed=1)
    cur = synth.stretch(g, t, dvv)
    R = S.prepare_ref_wct(g, fs, freqmin=band[0], freqmax=band[1])
    A, _, _, coh, dt, fr, _ = S.apply_wct(R, cur)
    d, _, _ = S.compute_wct_dtt(fr, t, A, coh, dt, lag_min=15.0, coda_cycles=5,
                                width=30.0, mincoh=0.0, maxdtt=0.02, min_nonzero=0.1,
                                freqmin=band[0], freqmax=band[1], kappa=S.wct_kappa(R))
    m = (fr >= band[0]) & (fr <= band[1])
    np.testing.assert_allclose(-np.asarray(d)[m] * 100, dvv, rtol=0.03)


def test_stretch_mat_coda_only_identical():
    """Stretching only the coda samples gives the masked full stretch exactly."""
    from msnoise.s10_stretching import stretch_mat_creation, apply_coda_mask, coda_keep
    rng = np.random.default_rng(0)
    n = 2401
    x = rng.standard_normal(n)
    for sides in ("both", "left", "right"):
        full, d1 = stretch_mat_creation(x, 0.02, 201)
        apply_coda_mask(full, n // 2, 12.0, 42.0, 20.0, sides=sides)
        keep = coda_keep(n, n // 2, 12.0, 42.0, 20.0, sides=sides)
        part, d2 = stretch_mat_creation(x, 0.02, 201, keep=keep)
        np.testing.assert_array_equal(full, part)
        np.testing.assert_array_equal(d1, d2)


@pytest.mark.parametrize("band,wlen,decay", [((0.5, 2.0), 12.0, 5.0),
                                             ((0.1, 1.0), 12.0, 5.0)])
def test_mwcs_effective_lags_remove_window_centre_bias(band, wlen, decay):
    """In a coda decaying fast, the energy of a window sits before its
    centre: dt/t fitted at the window centres underestimates dv/v (here
    0.95), at the effective lags it does not (noise free)."""
    from msnoise.core.compute import mwcs_windows
    from msnoise.demo import synth
    fs, start, width, dvv = 20.0, 10.0 if band[0] > 0.2 else 20.0, 30.0, 0.05
    tax = synth.lag_axis(maxlag=start + width + 2 * wlen, fs=fs)
    rec = {False: [], True: []}
    for s in range(4):
        g = synth.greens_function(tax, band=band, distance=10.0, velocity=2.0,
                                  decay=decay, seed=s)
        cur = synth.stretch(g, tax, dvv)
        for eff in (False, True):
            t, M, E, C = mwcs_windows(cur, g, band[0], band[1], fs, tax[0], wlen,
                                      2.0, effective_time=eff)
            # same windows for both (selected on the centres)
            tc = tax[0] + (np.arange(t.size) * 40 + (wlen * fs - 1) / 2) / fs
            sel = ((np.abs(tc) >= start + wlen / 2)
                   & (np.abs(tc) <= start + width - wlen / 2) & np.isfinite(M[0]))
            w2 = 1 / E[0][sel] ** 2
            m = np.sum(w2 * t[sel] * M[0][sel]) / np.sum(w2 * t[sel] ** 2)
            rec[eff].append(-m * 100 / dvv)
    assert np.mean(rec[False]) < 0.97
    assert np.mean(rec[True]) == pytest.approx(1.0, abs=0.005)


def test_day_windows_grid_start_and_coverage_rule():
    """Partial windows carry their grid start (the label is t0 + corr_duration,
    not trace start + corr_duration); s03 skips those under 90 % coverage."""
    from obspy import Stream, UTCDateTime
    from msnoise.core.signal import day_windows
    from msnoise.s03_compute_no_rotation import WINDOW_MIN_COVERAGE
    fs = 20.0
    tr = _trace(np.zeros(int(3600 * fs), dtype=np.float32), 0, fs, "A")
    tr.stats.starttime = UTCDateTime("2020-01-01T03:02:00")
    w = list(day_windows(Stream([tr]), "2020-01-01", 1800.0, 0.0, 1 / fs, with_start=True))
    t0s = [t0 for t0, _ in w]
    assert t0s[0] == UTCDateTime("2020-01-01T03:00:00")      # grid, not 03:02
    n = [ws[0].stats.npts for _, ws in w]
    kept = [k for k in n if k >= WINDOW_MIN_COVERAGE * 36000]
    assert n[0] == 33600 and n[0] in kept                    # 93 %: kept, labelled 03:30
    assert n[-1] == 2400 and n[-1] not in kept               # 7 %: skipped


def test_ccf_all_mixed_label_formats(tmp_path):
    """keep_all labels with and without microseconds in one day: pandas
    inferred the format from the first label and failed on the others."""
    from msnoise.core.io import xr_save_ccf_all
    taxis = np.linspace(-1, 1, 41)
    xr_save_ccf_all(root=str(tmp_path), lineage=["preprocess_1", "cc_1"], step_name="filter_1",
                    station1="XX.A.00", station2="XX.B.00", components="ZZ", date="2015-01-15",
                    window_times=["2015-01-15 23:10:00", "2015-01-15 23:40:00.610000"],
                    taxis=taxis, corrs=np.zeros((2, 41)))
