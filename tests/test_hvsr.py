"""H/V (diffuse field): msnoise.core.hvsr and MSNoiseResult.get_hvsr."""
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from msnoise.core import hvsr as H
from msnoise.core.io import xr_save_ccf_all, xr_save_psd
from msnoise.results import MSNoiseResult

FS, MAXLAG, WIN = 20.0, 10.0, 600.0


def _ac(x, maxlag_n):
    """Two-sided biased autocorrelation of x, lags −maxlag…+maxlag."""
    n = len(x)
    c = np.fft.irfft(np.abs(np.fft.rfft(x, 2 * n)) ** 2)[: maxlag_n + 1] / n
    return np.concatenate([c[:0:-1], c])


def test_ac_power_white_and_tone():
    rng = np.random.default_rng(0)
    m = int(MAXLAG * FS)
    f, p = H.ac_power(_ac(rng.standard_normal(200_000), m), FS)
    assert np.allclose(np.median(p[(f > 1) & (f < 9)]), 1.0, rtol=0.1)   # flat at σ² = 1
    t = np.arange(200_000) / FS
    f, p = H.ac_power(_ac(np.cos(2 * np.pi * 3.0 * t), m), FS)
    assert abs(f[np.argmax(p)] - 3.0) < 0.1
    assert (p >= -1e-12).all()                           # Parzen: non-negative


def test_hv_estimators():
    z = np.ones((4, 3))
    e = n = np.ones((4, 3))
    for est in H.ESTIMATORS:
        assert np.allclose(H.hv_ratio(z, e, n, est), np.sqrt(2))
    e = n = np.ones((4, 3)); e = e.copy(); e[0] = 97.0       # one loud window on E
    assert np.allclose(H.hv_ratio(z, e, n, "mean"), np.sqrt((98 + 3 * 2) / 4))
    assert np.allclose(H.hv_ratio(z, e, n, "median"), np.sqrt(2))
    g = np.sqrt(10 ** (np.mean(np.log10([98, 2, 2, 2]))))
    assert np.allclose(H.hv_ratio(z, e, n, "geometric"), g)
    with pytest.raises(ValueError):
        H.hv_ratio(z, e, n, "mode")


def test_octave_smooth_is_db_mean():
    f = np.linspace(0, 10, 1001)
    assert np.allclose(H.octave_smooth(f, np.full(f.size, 4.0), [1, 2, 4], 0.5), 4.0)
    p = np.where(np.arange(f.size) % 2, 1.0, 100.0)            # alternating 1, 100
    s = H.octave_smooth(f, p, [5.0], 0.2)
    assert np.isclose(s[0], 10.0, rtol=0.05)                  # geometric, not 50.5


def test_select_windows_time_zone_and_weekday():
    t = pd.date_range("2016-01-04 00:00", periods=48, freq="1h")   # Monday 00 UTC
    # nights 22–04 in Costa Rica (UTC−6) = 04–10 UTC
    k = H.select_windows(t, [(-1, 0, 4), (-1, 22, 24)], "America/Costa_Rica")
    hours = t[k].hour
    assert set(hours) == set(range(4, 11))
    k = H.select_windows(t, [(1, 0, 24)])                      # Monday, UTC
    assert (t[k].dayofweek == 0).all() and k.sum() == 24
    assert H.select_windows(t).all()


def test_reject_transients_any_component():
    p = np.ones((10, 3))
    p[2, 1] = 50.0                                           # burst on E only
    p[5, 0] = 50.0                                           # burst on Z only
    p[7, 2] = np.nan
    keep = H.reject_transients(p, 3.0)
    assert list(np.flatnonzero(~keep)) == [2, 5, 7]


@pytest.mark.parametrize("ratio", [1.0, 10.0, 30.0])
def test_reject_transients_daily_cycle(ratio):
    """A day/night power cycle is not a transient: the former k × day-median
    rule dropped 34 % of daytime windows at a ×10 cycle and none at night."""
    rng = np.random.default_rng(int(ratio))
    h = (np.arange(48) + 0.5) / 2
    day = (h >= 8) & (h < 20)
    times = pd.date_range("2016-01-04", periods=48, freq="30min")
    cov = np.full((3, 3), 0.8) + 0.2 * np.eye(3)
    dd, dn, hit = [], [], 0
    for _ in range(200):
        g = (np.log(ratio) / 2 * np.cos(2 * np.pi * (h - 14) / 24)[:, None]
             + 0.3 * rng.multivariate_normal(np.zeros(3), cov, 48))
        k = H.reject_transients(np.exp(g), 3.0, times=times)
        dd.append(1 - k[day].mean())
        dn.append(1 - k[~day].mean())
        i = rng.integers(48)
        g[i] += np.log(10)
        hit += not H.reject_transients(np.exp(g), 3.0, times=times)[i]
    assert np.mean(dd) <= 0.05 and np.mean(dn) <= 0.05
    assert abs(np.mean(dd) - np.mean(dn)) <= 0.03
    assert hit / 200 >= 0.9


# --- MSNoiseResult.get_hvsr on fake outputs --------------------------------

STA = "XX.AAA.--"
DAYS = ["2016-01-04", "2016-01-05"]
AMP_H = 2.0                                                  # horizontals ×2 → H/V = 2√2


_HV_CC = dict(cc_type_single_station_AC="CC", time_norm_before_whiten=0.0,
              time_norm_after_whiten=0.0, cc_normalisation="NO", keep_all="Y")


def _params(**cc):
    kw = dict(cc_sampling_rate=FS, maxlag=MAXLAG, corr_duration=WIN, **_HV_CC)
    kw.update(cc)
    return SimpleNamespace(cc=SimpleNamespace(**kw),
                           filter=SimpleNamespace(freqmin=0.5, freqmax=8.0))


@pytest.fixture(scope="module")
def project(tmp_path_factory):
    root = str(tmp_path_factory.mktemp("hvsr"))
    rng = np.random.default_rng(1)
    m = int(MAXLAG * FS)
    taxis = np.arange(-m, m + 1) / FS
    for day in DAYS:
        times = pd.date_range(day, periods=144, freq="10min")
        ends = times + pd.Timedelta(seconds=WIN)            # s03 labels windows by their end
        for comp, a in (("ZZ", 1.0), ("EE", AMP_H), ("NN", AMP_H)):
            acs = np.array([_ac(a * rng.standard_normal(int(WIN * FS)), m) for _ in times])
            if comp == "EE" and day == DAYS[0]:
                acs[30] *= 1e4                               # a burst on E only
            xr_save_ccf_all(root, ["preprocess_1", "cc_1"], "filter_1", STA, STA, comp,
                            day, ends, taxis, acs)
        periods = 1 / np.geomspace(0.2, 9, 60)
        for c, db in (("Z", -100.0), ("E", -94.0), ("N", -94.0)):
            psd = np.full((len(times), periods.size), db)
            ds = xr.Dataset({"PSD": (("times", "periods"), psd)},
                            coords={"times": times, "periods": periods})
            xr_save_psd(root, [], "psd_1", f"XX.AAA..HH{c}", day, ds)
    return root


def _res(root, names, **cc):
    return MSNoiseResult._from_folder(names, root, lambda n: _params(**cc))


def test_get_hvsr_ac_windows(project):
    r = _res(project, ["preprocess_1", "cc_1", "filter_1"])
    hv = r.get_hvsr(STA, method="ac", estimator="median")
    assert hv.dims == ("times", "frequency") and hv.sizes["times"] == 2
    band = hv.sel(frequency=slice(1, 7))
    assert np.isclose(float(band.median()), AMP_H * np.sqrt(2), rtol=0.05)
    assert list(hv.n_windows.values) == [144, 144]
    # the E burst inflates the mean of day 1 unless rejected
    m = r.get_hvsr(STA, method="ac", estimator="mean").sel(frequency=slice(1, 7))
    assert float(m.isel(times=0).median()) > 10
    mr = r.get_hvsr(STA, method="ac", estimator="mean", reject=3).sel(frequency=slice(1, 7))
    assert np.isclose(float(mr.isel(times=0).median()), AMP_H * np.sqrt(2), rtol=0.05)
    assert int(mr.n_windows[0]) == 143


def test_get_hvsr_ac_selection(project):
    r = _res(project, ["preprocess_1", "cc_1", "filter_1"])
    hv = r.get_hvsr(STA, method="ac", time_of_weekday=[(-1, 0, 4), (-1, 22, 24)],
                    time_zone="America/Costa_Rica")
    # 04:00–10:00 UTC inclusive of window starts: 37 windows per day
    assert list(hv.n_windows.values) == [37, 37]
    hv = r.get_hvsr(STA, method="ac", freq="6h")
    assert hv.sizes["times"] == 8 and (hv.n_windows.values == 36).all()


def test_get_hvsr_psd(project):
    r = _res(project, ["psd_1"])
    hv = r.get_hvsr(STA, method="psd", estimator="geometric")
    expected = np.sqrt(2 * 10 ** 0.6)
    assert np.allclose(hv.values, expected)
    assert hv.attrs["seed_ids"] == "XX.AAA..HHZ,XX.AAA..HHE,XX.AAA..HHN"


def test_get_hvsr_psd_subsample_time_offsets(tmp_path):
    """PSD windows start at the first sample: components can differ by a
    microsecond (00:00:00.004999 and .005000); they are the same windows."""
    root = str(tmp_path)
    periods = 1 / np.geomspace(0.2, 9, 30)
    for c, db, off in (("Z", -100.0, 4999), ("E", -94.0, 4999), ("N", -94.0, 5000)):
        times = pd.date_range(DAYS[0], periods=24, freq="1h") + pd.Timedelta(microseconds=off)
        ds = xr.Dataset({"PSD": (("times", "periods"), np.full((24, periods.size), db))},
                        coords={"times": times, "periods": periods})
        xr_save_psd(root, [], "psd_1", f"XX.AAA..HH{c}", DAYS[0], ds)
    hv = _res(root, ["psd_1"]).get_hvsr(STA, method="psd", freq=None)
    assert hv is not None and hv.sizes["times"] == 24
    assert np.allclose(hv.values, np.sqrt(2 * 10 ** 0.6))


def test_psd_day_files_overlap_at_midnight(tmp_path):
    """The PSD step starts each day 1.5 windows early: the margin windows of
    the previous day are in two files, and must be counted once (one daily
    H/V per day, no duplicated window times)."""
    from msnoise.core.io import xr_load_psd
    root = str(tmp_path)
    periods = 1 / np.geomspace(0.2, 9, 30)
    for day in DAYS:
        times = pd.date_range(pd.Timestamp(day) - pd.Timedelta("15min"),
                              pd.Timestamp(day) + pd.Timedelta("23h55min"), freq="5min")
        for c, db in (("Z", -100.0), ("E", -94.0), ("N", -94.0)):
            ds = xr.Dataset({"PSD": (("times", "periods"), np.full((len(times), periods.size), db))},
                            coords={"times": times, "periods": periods})
            xr_save_psd(root, [], "psd_1", f"XX.AAA..HH{c}", day, ds)
    with xr_load_psd(root, [], "psd_1", "XX.AAA..HHZ", DAYS[1]) as ds:
        t = pd.DatetimeIndex(ds.times.values)
    assert t.min() == pd.Timestamp(DAYS[1]) and len(t) == 288
    r = _res(root, ["psd_1"])
    hv = r.get_hvsr(STA, method="psd")
    assert hv.sizes["times"] == 2 and list(hv.n_windows.values) == [288, 288]
    pw = r.get_window_power(STA, method="psd")
    assert not pw.index.duplicated().any() and len(pw) == 576
    # a day file with margin windows only (data start 23:45 the day before)
    times = pd.date_range(pd.Timestamp("2016-01-06") - pd.Timedelta("15min"), periods=3, freq="5min")
    for c, db in (("Z", -100.0), ("E", -94.0), ("N", -94.0)):
        ds = xr.Dataset({"PSD": (("times", "periods"), np.full((3, periods.size), db))},
                        coords={"times": times, "periods": periods})
        xr_save_psd(root, [], "psd_1", f"XX.AAA..HH{c}", "2016-01-06", ds)
    assert xr_load_psd(root, [], "psd_1", "XX.AAA..HHZ", "2016-01-06") is None
    assert r.get_hvsr(STA, method="psd").sizes["times"] == 2
    assert len(r.get_window_power(STA, method="psd")) == 576


def test_get_hvsr_errors(project):
    r = _res(project, ["preprocess_1", "cc_1", "filter_1"])
    with pytest.raises(ValueError, match="freq"):
        r.get_hvsr(STA, freq="2D")
    with pytest.raises(ValueError, match="method"):
        r.get_hvsr(STA, method="fft")


def test_get_hvsr_parallel_equals_serial(project):
    r = _res(project, ["preprocess_1", "cc_1", "filter_1"])
    a = r.get_hvsr(STA, method="ac", estimator="median")
    b = r.get_hvsr(STA, method="ac", estimator="median", n_jobs=2)
    xr.testing.assert_allclose(a, b)


def test_get_hvsr_stack_blocks_and_float32(tmp_path, monkeypatch):
    """Stacks are transformed in blocks: same result for any block size;
    H/V stored in float32."""
    import msnoise.results as R
    from msnoise.core.io import xr_save_ccf
    root = str(tmp_path)
    rng = np.random.default_rng(3)
    m = int(MAXLAG * FS)
    taxis = np.arange(-m, m + 1) / FS
    times = pd.date_range("2016-01-04", periods=7, freq="2h")
    lineage = ["preprocess_1", "cc_1", "filter_1"]
    for comp, a in (("ZZ", 1.0), ("EE", AMP_H), ("NN", AMP_H)):
        acs = np.array([_ac(a * rng.standard_normal(int(WIN * FS)), m) for _ in times])
        da = xr.DataArray(acs, dims=("times", "taxis"), name="CCF",
                          coords={"times": times, "taxis": taxis})
        xr_save_ccf(root, lineage, "stack_1", STA, STA, comp, ("2h", "2h"), taxis, da.to_dataset())
    r = _res(root, lineage + ["stack_1"])
    full = r.get_hvsr(STA, method="ac", mov_stack=("2h", "2h"))
    monkeypatch.setattr(R, "_HV_BLOCK", 3)                    # 7 stacks: blocks 3, 3, 1
    blocks = r.get_hvsr(STA, method="ac", mov_stack=("2h", "2h"))
    assert full.dtype == np.float32 and full.shape[0] == 7
    np.testing.assert_allclose(blocks.values, full.values, rtol=1e-6)
    mid = full.sel(frequency=slice(1, 7)).median()
    assert float(mid) == pytest.approx(AMP_H * np.sqrt(2), rel=0.1)


# -- amplitude guard (AC route) ------------------------------------------------

def test_ac_amplitude_issues_each_setting():
    def codes(**cc):
        return {(lvl, c) for lvl, c, _m in H.ac_amplitude_issues(_params(**cc), "windows")}
    assert codes() == set()
    assert codes(cc_type_single_station_AC="PCC") == {("error", "cc_type_single_station_AC")}
    assert codes(time_norm_after_whiten=-2.0) == {("error", "time_norm_after_whiten")}
    assert codes(time_norm_before_whiten=-1.0) == {("error", "time_norm_before_whiten")}
    assert codes(time_norm_before_whiten=3.0) == set()          # clip at 3 × RMS: fine
    assert codes(time_norm_before_whiten=1.0) == {("warning", "time_norm_before_whiten")}
    assert codes(cc_normalisation="POW") == {("error", "cc_normalisation")}
    p = _params()
    p.stack = SimpleNamespace(stack_method="pws", wienerfilt="Y")
    st = {c for _l, c, _m in H.ac_amplitude_issues(p, "stack")}
    assert st == {"stack.stack_method", "stack.wienerfilt"}
    # MSNoise defaults (PCC, RAMN after whitening): errors
    d = SimpleNamespace(cc=SimpleNamespace(cc_type_single_station_AC="PCC",
                                           time_norm_before_whiten=3.0,
                                           time_norm_after_whiten=-2.0,
                                           cc_normalisation="NO"))
    assert {c for lvl, c, _m in H.ac_amplitude_issues(d) if lvl == "error"} == {
        "cc_type_single_station_AC", "time_norm_after_whiten"}


def test_get_hvsr_guard(project, recwarn):
    names = ["preprocess_1", "cc_1", "filter_1"]
    bad = _res(project, names, cc_type_single_station_AC="PCC", time_norm_after_whiten=-2.0)
    with pytest.raises(ValueError, match="cc_type_single_station_AC"):
        bad.get_hvsr(STA, method="ac")
    hv = bad.get_hvsr(STA, method="ac", force=True)
    assert hv.attrs["amplitude_guard"].startswith("forced: cc_type_single_station_AC")
    ok = _res(project, names).get_hvsr(STA, method="ac")
    assert ok.attrs["amplitude_guard"] == "ok"
    assert ok.attrs["maxlag_s"] == MAXLAG and ok.attrs["resolution_hz"] == 1.27 / MAXLAG
    assert not [w for w in recwarn if "get_hvsr" in str(w.message)]
    # the PSD route does not depend on the CC settings
    assert _res(project, ["psd_1"], cc_type_single_station_AC="PCC").get_hvsr(
        STA, method="psd").sizes["times"] == 2


def test_get_hvsr_warns_short_maxlag(project):
    r = MSNoiseResult._from_folder(
        ["preprocess_1", "cc_1", "filter_1"], project,
        lambda n: SimpleNamespace(cc=_params().cc,
                                  filter=SimpleNamespace(freqmin=0.1, freqmax=8.0)))
    with pytest.warns(UserWarning, match="maxlag"):
        r.get_hvsr(STA, method="ac")


def test_amplitude_normalisation_breaks_hv():
    """Why the guard exists: on a resonant site (H/V peak 2√2·5 at 2 Hz), CC
    autocorrelations give the true H/V; one-bit gives each component unit
    power and flattens it."""
    import scipy.signal as ss
    fs, n = FS, int(3600 * FS)
    rng = np.random.default_rng(7)
    b, a = ss.iirpeak(2.0, 5.0, fs)
    sos = ss.butter(4, (0.5, 8.0), "band", fs=fs, output="sos")
    gain = 4.0
    x = {c: ss.sosfiltfilt(sos, rng.standard_normal(n)) for c in "ZEN"}
    for c in "EN":
        x[c] = x[c] + gain * ss.lfilter(b, a, x[c])
    m = int(MAXLAG * fs)

    def hv(fn):
        p = [H.ac_power(_ac(fn(x[c]), m), fs)[1] for c in "ZEN"]
        f = H.ac_power(_ac(x["Z"], m), fs)[0]
        return f, H.hv_ratio(*p, estimator=None)

    f, h_cc = hv(lambda y: y)
    _, h_1b = hv(lambda y: ss.sosfiltfilt(sos, np.sign(y)))
    _, resp = ss.freqz(b, a, worN=f, fs=fs)
    truth = np.sqrt(2) * np.abs(1 + gain * resp)
    k = (f > 0.7) & (f < 6.0)
    assert 0.95 < np.median(h_cc[k] / truth[k]) < 1.05
    ip = np.argmin(np.abs(f - 2.0))
    assert 0.85 < h_cc[ip] / truth[ip] < 1.05            # peak kept (maxlag ≥ 3.2 Q/f0)
    assert h_1b[ip] / truth[ip] < 0.75                   # peak amplitude lost


def test_config_rule_hvsr_amplitudes():
    from msnoise.core.checks import _rule_hvsr_amplitudes
    cc = SimpleNamespace(components_to_compute_single_station="ZZ,EE,NN",
                         cc_type_single_station_AC="PCC", time_norm_before_whiten=3.0,
                         time_norm_after_whiten=-2.0, cc_normalisation="NO")
    p = SimpleNamespace(_layers=dict(cc=cc, filter=SimpleNamespace(AC="Y")))
    issues = _rule_hvsr_amplitudes(p, ["cc_1", "filter_1"], None)
    assert [(i.level, i.code) for i in issues] == [("info", "hvsr.amplitudes")]
    assert set(issues[0].params) == {"cc.cc_type_single_station_AC",
                                     "cc.time_norm_after_whiten"}
    for k, v in _HV_CC.items():
        setattr(cc, k, v)
    assert _rule_hvsr_amplitudes(p, ["cc_1", "filter_1"], None) == []
    cc.cc_type_single_station_AC = "PCC"
    cc.components_to_compute_single_station = "ZZ"            # no H/V possible
    assert _rule_hvsr_amplitudes(p, ["cc_1", "filter_1"], None) == []


def test_ac_hv_no_microseism_leakage():
    """A microseism 3·10⁴ times stronger on Z must not leak into a 5.5 Hz
    peak: H/V from the windowed ACs within 5 % of the truth (the Bartlett
    lag window gave −14 %)."""
    fs, nwin, nw, m = 50.0, 120, 6000, 2500            # 120 s windows, maxlag 50 s
    f = np.fft.rfftfreq(nw, 1 / fs)
    fl = np.maximum(f, 1e-3)
    g = lambda fc, w: np.exp(-np.log(fl / fc) ** 2 / (2 * w ** 2))
    pz = 1 + 3e4 * g(0.25, 0.25)
    hv = 1 + 2.5 * g(5.5, 0.15)
    rng = np.random.default_rng(1)
    taper = np.ones(nw)
    k = int(0.04 * nw)
    taper[:k] = taper[-k:][::-1] = np.hanning(2 * k + 1)[:k]
    acs = []
    for amp in (np.sqrt(pz), np.sqrt(pz) * hv, np.sqrt(pz) * hv):     # Z, E, N
        w = rng.normal(size=(nwin, f.size)) + 1j * rng.normal(size=(nwin, f.size))
        x = np.fft.irfft(w * amp, nw) * taper
        c = np.fft.irfft(np.abs(np.fft.rfft(x, axis=1)) ** 2, axis=1)   # circular, as s03
        acs.append(np.concatenate([c[:, -m:], c[:, :m + 1]], axis=1))
    centers = np.array([5.5])
    p = [H.octave_smooth(*H.ac_power(a, fs), centers, 0.16) for a in acs]
    est = H.hv_ratio(*p, estimator="geometric")[0] / np.sqrt(2)
    assert abs(est / 3.5 - 1) < 0.05, est
