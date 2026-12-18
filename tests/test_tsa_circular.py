"""Angles (msnoise.core.tsa_circular, msnoise.plots.tsa_circular) on series of known content."""
import matplotlib
matplotlib.use("Agg")
import numpy as np
import pandas as pd
import pytest

from msnoise.core import tsa
from msnoise.demo.data import synthetic_azimuths, synthetic_hv_azimuths


def _ar1(n, phi, rng):
    e = rng.normal(size=n)
    x = np.empty(n)
    x[0] = e[0]
    for i in range(1, n):
        x[i] = phi * x[i - 1] + e[i] * np.sqrt(1 - phi ** 2)
    return x


def test_means_wrap_axes_weights():
    assert tsa.circ_stats([359, 1])["mean"] == pytest.approx(0, abs=1e-9)
    assert tsa.circ_stats([179, 1], 180)["mean"] == pytest.approx(0, abs=1e-9)
    assert tsa.circ_stats([350, 10, 20], weights=[0, 1, 1])["mean"] == pytest.approx(15)
    st = tsa.circ_stats([10, 10, 10])
    assert st["R"] == pytest.approx(1) and st["std"] == pytest.approx(0, abs=1e-6)
    assert tsa.circ_stats([0, 90, 180, 270])["R"] == pytest.approx(0, abs=1e-12)
    assert tsa.circ_stats([0, 90], 180)["R"] == pytest.approx(0, abs=1e-12)   # opposite axes
    assert list(tsa.wrap([350, 10, -190])) == [-10, 10, 170]
    t = pd.date_range("2020-01-01", periods=4, freq="1h")
    r = tsa.circ_resample(pd.Series([359.0, 1.0, 90.0, np.nan], index=t), "2h")
    assert r["mean"].iloc[0] == pytest.approx(0, abs=1e-9) and r["n"].tolist() == [2, 1]
    with pytest.raises(ValueError):
        tsa.phasor(pd.Series([1.0], index=t[:1]), weights=pd.Series([-1.0], index=t[:1]))


def test_rayleigh_calibrated():
    rng = np.random.default_rng(0)
    fp = np.mean([tsa.circ_stats(rng.uniform(0, 360, 40))["p_rayleigh"] < 0.05
                  for _ in range(400)])
    assert 0.02 < fp < 0.09
    assert tsa.circ_stats(rng.vonmises(0, 2, 40) * 180 / np.pi)["p_rayleigh"] < 1e-4


def test_breaks_and_compare_across_zero():
    rng = np.random.default_rng(1)
    t = pd.date_range("2020-01-01", periods=400, freq="1D")
    th = np.where(t < "2020-08-01", 170.0, 15.0) + rng.vonmises(0, 4, len(t)) * 90 / np.pi
    s = pd.Series(th % 180, index=t)
    seg = tsa.circ_change_points(s, 180)
    assert len(seg) == 2 and abs((seg["start"].iloc[1] - pd.Timestamp("2020-08-01")).days) <= 3
    c = tsa.circ_compare_periods(s, ("2020-03-01", "2020-07-31"), ("2020-08-01", "2020-12-31"),
                                 180, n_boot=300)
    assert c["change"] == pytest.approx(25, abs=3) and c["ci95"][0] < 25 < c["ci95"][1]
    assert c["p"] < 1e-6 and c["reason"] is None


def test_null_false_positives_persistent():
    rng = np.random.default_rng(2)
    t = pd.date_range("2020-01-01", periods=3 * 365, freq="1D")
    fb = fg = fc = 0
    for _ in range(15):
        s = pd.Series((350 + 30 * _ar1(len(t), 0.7, rng)) % 360, index=t)
        fb += len(tsa.circ_change_points(s)) > 1
        fg += tsa.circ_group_test(s, "month")["p"] < 0.05
        fc += tsa.circ_compare_periods(s, (t[0], t[69]), (t[70], t[139]), n_boot=200)["p"] < 0.05
    assert fb <= 3 and fg <= 3 and fc <= 3


def test_rotation_rate_through_wraps():
    rng = np.random.default_rng(3)
    t = pd.date_range("2020-01-01", periods=24 * 400, freq="1h")
    th = (100 + 1.0 * np.arange(len(t)) / 24 + rng.vonmises(0, 2, len(t)) * 180 / np.pi) % 360
    r = tsa.circ_trend(pd.Series(th, index=t), n_boot=60)
    assert r["rate_per_day"] == pytest.approx(1.0, abs=0.01)
    lo, hi = r["ci95"]
    assert lo < r["rate_per_day"] < hi and hi - lo < 0.05 and r["R"] > 0.9 > 0.2 > r["R0"]


def test_group_test_and_cycles_on_synthetic():
    d = synthetic_azimuths()
    loc = tsa.local_index(d["azimuth"], "Europe/Brussels")
    w = tsa.local_index(d["rectilinearity"], "Europe/Brussels")
    m, R = tsa.circ_cycle_table(loc.loc[:"2021-06-30"], "hour", "weekday", 180, w)
    assert abs(tsa.wrap(m.loc[12, "Wednesday"] - 20, 180)) < 10          # road at noon
    assert R.loc[12, "Wednesday"] > R.loc[12, "Sunday"]
    g = tsa.circ_group_test(loc, "daynight", 180, w)
    assert g["p"] <= 2 / (g["n_perm"] + 1) and g["n"] > 1000                             # one value per day/night and set(g["groups"].index) == {"day", "night"}
    mean, R = tsa.circ_day_hour_matrix(loc.loc[:"2021-01-31"], "1h", 180, w, smooth=7)
    assert mean.shape == (28, 24) and np.nanmax(R.values) <= 1 + 1e-9


def test_correlations():
    rng = np.random.default_rng(4)
    t = pd.date_range("2020-01-01", periods=600, freq="1D")
    x = pd.Series(rng.normal(size=600), index=t)
    th = pd.Series((60 + 40 * x + rng.normal(0, 5, 600)) % 360, index=t)
    assert tsa.circ_lin_corr(th, x)["r"] > 0.9
    ind = pd.Series(rng.uniform(0, 360, 600), index=t)
    assert tsa.circ_lin_corr(ind, x)["p"] > 0.001
    assert tsa.circ_circ_corr(th, th)["r"] == pytest.approx(1)
    lag = tsa.circ_lagged_corr(th, x.shift(2), "5D", "1D").idxmax()
    assert lag == pd.Timedelta("-2D")
    rot = pd.Series((np.arange(600) * 360 / 30.0) % 360, index=t)       # 30-day rotation
    p = tsa.circ_periodogram(rot, max_period="200D")
    assert abs(p.idxmax() / 24 - 30) < 1


def test_cycle_spectrum_and_tf():
    az, w = synthetic_hv_azimuths(end="2021-03-01")
    mean, R = tsa.circ_cycle_tf(tsa.local_index(az, "Europe/Brussels"), "hour", 180,
                                tsa.local_index(w, "Europe/Brussels"))
    hi = az.columns[-1]
    assert abs(tsa.wrap(mean.loc[12, hi] - 20, 180)) < 10 and R.loc[3, hi] < R.loc[12, hi]
    m2, R2 = tsa.circ_tf(az, "7D", 180, w)
    assert m2.shape[1] == az.shape[1]
    df = pd.DataFrame({1.0: np.arange(48.0), 2.0: 1.0},
                      index=pd.date_range("2021-01-01", periods=48, freq="1h"))
    cs = tsa.cycle_spectrum(df, "hour")
    assert cs.loc[0, 1.0] == 12.0 and cs.shape == (24, 2)


def test_plots_smoke(tmp_path):
    import matplotlib.pyplot as plt
    from msnoise.plots import tsa as tp, tsa_circular as tc
    d = synthetic_azimuths(end="2021-06-28")
    s, w = d["azimuth"], d["rectilinearity"]
    az, ww = synthetic_hv_azimuths(end="2021-03-01")
    figs = [tc.rose(s, 180, w), tc.rose(s, 180, split="2021-03-01"),
            tc.circ_timeseries(s, 180, w), tc.circ_clockplot(s, 180, w, "Europe/Brussels"),
            tc.circ_gridmap(s, 180, w, "Europe/Brussels"), tc.circ_tf(az, 180, ww),
            tc.circ_rose_freq(az, 180, ww), tc.circ_cycle_spectrogram(az, 180, ww),
            tc.circ_overview(s, 180, w, "Europe/Brussels", outfile=str(tmp_path / "o.png")),
            tc.wheel(plt.figure().add_subplot(projection="polar")).figure,
            tp.cycle_spectrogram(ww, "hour_of_week"), tp.cycle_spectrogram(ww, "month")]
    assert all(f is not None for f in figs) and (tmp_path / "o.png").stat().st_size > 50000
    with pytest.raises(ValueError):
        tp.cycle_spectrogram(ww, "week")
    plt.close("all")


def test_frequency_axes_have_hz_ticks():
    """Time-frequency and polar-frequency plots label their frequency axis."""
    import matplotlib.pyplot as plt
    from msnoise.plots import tsa_circular as tc
    from msnoise.plots.tsa import freq_ticks
    assert freq_ticks(0.3, 10) == [0.5, 1, 2, 5, 10]
    assert freq_ticks(1.2, 1.9) == [1.5]                     # inside one 1-2-5 step
    assert freq_ticks(1.1, 4.5) == [1.5, 2, 3]               # one 1-2-5 tick: finer steps
    assert freq_ticks(0, 10, log=False)[-1] == 10
    assert freq_ticks(5, 1) == []
    az, ww = synthetic_hv_azimuths(end="2021-03-01")
    fig = tc.circ_tf(az, 180, ww)
    labels = [t.get_text() for t in fig.axes[0].get_yticklabels()]
    assert any(lab in ("0.5", "1", "2", "5") for lab in labels)
    fig = tc.circ_rose_freq(az, 180, ww)
    assert any(t.get_text().endswith("Hz") for t in fig.axes[0].get_yticklabels())
    plt.close("all")


def test_local_time_keeps_repeated_hour_and_weights():
    from msnoise.core import tsa_circular as C
    t = pd.date_range("2024-10-26 22:00", periods=8, freq="1h")      # crosses the fall-back
    s = pd.Series(np.arange(8.0) * 10, index=t)
    w = pd.Series(np.arange(8.0) + 1, index=t)
    ls, lw = C.local_index(s, "Europe/Brussels"), C.local_index(w, "Europe/Brussels")
    assert ls.index.duplicated().sum() == 1
    ww = C._weights(C._ser(ls), lw)
    assert list(ww.values) == list(w.values)
    r = tsa.circ_resample(ls, "1h", 360, lw)
    assert r["n"].sum() == 8 and r["n"].max() == 2


def test_redteam_regressions(tmp_path):
    import matplotlib.pyplot as plt
    from msnoise.core import tsa_circular as C
    from msnoise.plots import tsa as tp, tsa_circular as tc
    rng = np.random.default_rng(9)
    t = pd.date_range("2021-01-04", periods=24 * 14, freq="1h")
    s = pd.Series(rng.uniform(0, 180, len(t)), index=t)
    _, R = tsa.circ_cycle_table(s, "hour", "weekday", 180, debias=True)
    assert np.nanmedian(R.values) < 0.2                      # noise does not look directional
    assert tsa.debias_R(1.0, 1) == 0 and tsa.debias_R(1.0, 10) == pytest.approx(1)
    with pytest.raises(ValueError):
        tsa.circ_stats([1, 2], 7.0)                            # period must divide 360
    with pytest.raises(ValueError):
        tsa.circ_stats([1, 2], weights=[1, -1])
    with pytest.warns(UserWarning):                            # weights in another time base
        tsa.circ_resample(s, "1D", 180, s.shift(freq="30min"))
    m, _ = tsa.circ_cycle_table(s, "hour", None, 180, s * 0)  # all weights zero → NaN
    assert m["mean"].isna().all()
    with pytest.raises(ValueError):
        tsa.circ_trend(s, 180, freq="MS")
    assert C._n_eff(30, -0.5, 0.5) <= 30
    one = pd.DataFrame({5.0: s.values}, index=t)
    tc.circ_tf(one, 180, freq="1D")
    tc.circ_rose_freq(one, 180)
    tp.cycle_spectrogram(one, "hour")
    tc.circ_overview(s, 180, s.iloc[:100] * 0 + 1, outfile=str(tmp_path / "o.png"))
    plt.close("all")


def test_compare_periods_coverage_persistent():
    rng = np.random.default_rng(12)
    t = pd.date_range("2020-01-01", periods=140, freq="1D")
    cov = 0
    for _ in range(40):
        s = pd.Series((350 + 30 * _ar1(140, 0.7, rng)) % 360, index=t)
        c = tsa.circ_compare_periods(s, (t[0], t[69]), (t[70], t[139]), n_boot=300)
        cov += c["ci95"][0] <= 0 <= c["ci95"][1]
    assert cov >= 33                                           # nominal 38 of 40


def test_circ_stats_no_direction_and_weighted_counts():
    st = tsa.circ_stats([0.0, 180.0])
    assert np.isnan(st["mean"]) and st["R"] < 1e-8
    t = pd.date_range("2020-01-01", periods=3, freq="1h")
    s = pd.Series([10.0, 20.0, 30.0], index=t)
    w = pd.Series([1.0, np.nan, 1.0], index=t)
    r = tsa.circ_resample(s, "1D", weights=w)
    assert r["n"].iloc[0] == 2 and r["R"].iloc[0] <= 1
def test_circ_change_points_persistent_null():
    """Long-run-variance penalty: persistent direction series (AR φ 0.9, 30°
    and 90° spread) no longer make false breaks (were 15–26 %)."""
    import warnings as _w
    rng = np.random.default_rng(26)
    t = pd.date_range("2020-01-06", periods=730, freq="1D")
    with _w.catch_warnings():
        _w.simplefilter("ignore")
        fb = sum(len(tsa.circ_change_points(pd.Series((sd * _ar1(730, 0.9, rng)) % 360,
                                                      index=t))) > 1
                 for sd in (30, 90) for _ in range(10))
        step = 30 * _ar1(730, 0.5, rng) + 30 * (np.arange(730) >= 365)
        seg = tsa.circ_change_points(pd.Series(step % 360, index=t))
    assert fb <= 2
    assert any(abs((st - t[365]).days) <= 30 for st in seg["start"].iloc[1:])
def test_watson_williams_refuses_dispersed():
    rng = np.random.default_rng(20)
    with pytest.warns(UserWarning, match="too dispersed"):
        F, p, k = tsa.watson_williams([rng.uniform(0, 360, 100), rng.uniform(0, 360, 100)])
    assert np.isnan(p) and k < 2
    F, p, k = tsa.watson_williams([rng.vonmises(0, 4, 100) * 180 / np.pi,
                                   rng.vonmises(0.5, 4, 100) * 180 / np.pi])
    assert p < 1e-3 and k > 2


def test_watson_williams_size_concentrated():
    rng = np.random.default_rng(21)
    rej = sum(tsa.watson_williams([rng.vonmises(0, 4, 50) * 180 / np.pi,
                                   rng.vonmises(0, 4, 50) * 180 / np.pi])[1] < 0.05
              for _ in range(400))
    assert 0.025 <= rej / 400 <= 0.08


def test_compare_periods_no_direction_is_nan():
    rng = np.random.default_rng(22)
    t = pd.date_range("2020-01-01", periods=140, freq="1D")
    c = tsa.circ_compare_periods(pd.Series(rng.uniform(0, 360, 140), index=t),
                                 (t[0], t[69]), (t[70], t[139]), n_boot=100)
    assert np.isnan(c["p"]) and np.isnan(c["change"]) and "no detectable" in c["reason"]
    assert np.isfinite(c["R_a"]) and "p_ww" not in c


def test_compare_periods_size_uniform_and_dispersed():
    rng = np.random.default_rng(23)
    t = pd.date_range("2020-01-01", periods=140, freq="1D")
    rej = 0
    for i in range(60):
        th = rng.uniform(0, 360, 140) if i % 2 else (rng.vonmises(0, 0.7, 140) * 180 / np.pi)
        c = tsa.circ_compare_periods(pd.Series(th % 360, index=t), (t[0], t[69]),
                                     (t[70], t[139]), n_boot=100)
        rej += c["p"] < 0.05                                   # NaN: not rejected
    assert rej <= 6


def test_unwrap_warns_on_noisy_series():
    rng = np.random.default_rng(24)
    t = pd.date_range("2020-01-01", periods=365, freq="1D")
    with pytest.warns(UserWarning, match="false ±period jumps"):
        tsa.unwrap(pd.Series(rng.vonmises(0, 1, 365) * 180 / np.pi % 360, index=t))
    import warnings as _w
    with _w.catch_warnings():
        _w.simplefilter("error")
        tsa.unwrap(pd.Series((rng.normal(0, 10, 365)) % 360, index=t))


def test_group_test_permutation_size_and_power():
    """Block permutation: right size on uniform data (Watson–Williams rejected
    100 % of weekday groupings there), power on a weekend shift."""
    import warnings as _w
    rng = np.random.default_rng(25)
    t = pd.date_range("2020-01-01", periods=3 * 365, freq="1D")
    with _w.catch_warnings():
        _w.simplefilter("ignore")
        for by, stat in (("weekday", "Y_r"), ("month", "sum_R")):
            out = [tsa.circ_group_test(pd.Series(rng.uniform(0, 360, len(t)), index=t), by,
                                       n_perm=199, seed=i) for i in range(60)]
            assert {o["statistic"] for o in out} == {stat}
            assert sum(o["p"] < 0.05 for o in out) <= 7          # nominal 3 of 60
        shift = np.where(t.dayofweek >= 5, 30.0, 0.0)
        hits = sum(tsa.circ_group_test(
            pd.Series((rng.vonmises(0, 1, len(t)) * 180 / np.pi + shift) % 360, index=t),
            "weekday", n_perm=199, seed=i)["p"] < 0.05 for i in range(20))
    assert hits >= 17


def test_group_test_cannot_permute():
    t = pd.date_range("2020-01-06", periods=14, freq="1D")       # two whole weeks
    th = pd.Series(np.where(t.dayofweek >= 5, 90.0, 10.0), index=t)
    g = tsa.circ_group_test(th, "weekend", n_perm=99)
    assert np.isnan(g["p"]) and "permutations" in g["reason"]
    with pytest.raises(ValueError, match="no block"):
        tsa.circ_group_test(th, "season")
