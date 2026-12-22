"""Time-series analysis (msnoise.core.tsa, msnoise.plots.tsa) on series of known content."""
import matplotlib
matplotlib.use("Agg")
import numpy as np
import pandas as pd
import pytest

from msnoise.core import tsa
from msnoise.demo.data import synthetic_noise_levels


@pytest.fixture(scope="module")
def s():
    return synthetic_noise_levels()


def test_as_series_from_xarray_and_tz():
    import xarray as xr
    t = pd.date_range("2024-01-01", periods=5, freq="1h", tz="Europe/Brussels")
    out = tsa.as_series(pd.Series(np.arange(5.0), index=t))
    assert out.index.tz is None and out.index[0] == pd.Timestamp("2023-12-31 23:00")
    da = xr.DataArray(np.arange(5.0)[None], dims=("band", "times"),
                      coords={"band": ["1-5"], "times": t.tz_convert(None)}, name="RSAM")
    assert tsa.as_series(da).name == "RSAM" and len(tsa.as_series(da)) == 5
    with pytest.raises(ValueError):
        tsa.as_series(xr.DataArray(np.zeros((2, 3)), dims=("a", "times")))


def test_to_local_and_groups():
    t = pd.date_range("2024-07-01", periods=48, freq="1h")              # UTC, summer
    loc = tsa.to_local(pd.Series(1.0, index=t), "Europe/Brussels")
    assert loc.index[0] == pd.Timestamp("2024-07-01 02:00")
    g = tsa.groups(pd.date_range("2024-07-01", periods=8, freq="1D"), "weekday")
    assert list(g)[:2] == ["Monday", "Tuesday"] and list(g.cat.categories) == tsa.WEEKDAYS
    hw = tsa.groups(pd.DatetimeIndex(["2024-07-07 23:00"]), "hour_of_week")   # Sunday 23 h
    assert int(hw.iloc[0]) == 167
    dn = tsa.groups(pd.DatetimeIndex(["2024-07-01 23:00", "2024-07-01 03:00"]), "daynight",
                    (22, 6))
    assert list(dn) == ["day", "day"]


def test_cycle_table_and_matrix(s):
    tab = tsa.cycle_table(s, "halfhour", "weekday")
    assert tab.shape == (48, 7)
    night, noon = tab.loc[3.0, "Monday"], tab.loc[13.0, "Monday"]
    assert noon > 2.0 * night                                          # daytime ≈ 3× floor
    assert tab.loc[13.0, "Sunday"] < tab.loc[13.0, "Monday"]           # weekend quieter
    m = tsa.day_hour_matrix(s)
    assert m.shape[1] == 48 and m.loc["2020-02-12"].isna().all()       # the gap


def test_baseline_change_recovers_the_lockdown(s):
    ch = tsa.baseline_change(s, ("2020-01-06", "2020-03-15"))
    before = ch.loc["2020-01-06":"2020-03-15"].median()
    day = ch.loc["2020-04-20":"2020-06-20"].between_time("11:00", "15:00").median()
    nightv = ch.loc["2020-04-20":"2020-06-20"].between_time("01:00", "04:00").median()
    assert abs(before) < 1.5
    # truth: daytime excess × 0.55 → level (1 + 0.55 e)/(1 + e), e ≈ 2–2.6 → −30 %
    assert -40 < day < -20 and abs(nightv) < 8
    with pytest.raises(ValueError):
        tsa.baseline_change(s, ("2019-01-01", "2019-02-01"))


def test_decompose(s):
    d = tsa.decompose(s, log=True)
    assert set(d.columns) == {"observed", "trend", "seasonal", "resid"}
    assert d["trend"].isna().equals(d["observed"].isna())
    assert abs(d["seasonal"].mean()) < 0.01
    assert d["resid"].std() < 0.6 * d["observed"].std()
    with pytest.raises(ValueError):
        tsa.decompose(s, method="nope")


def test_group_test_and_pairwise(s):
    r = tsa.group_test(s, "weekend", freq="1D")
    assert r["test"] == "wilcoxon" and r["p"] < 1e-3 and r["n_groups"] == 2
    assert r["median_diff"] < 0                               # quieter weekends
    pw = tsa.pairwise(s, "weekday", freq="1D")
    assert len(pw) == 21 and (pw["p_holm"] >= pw["p"]).all()
    mon_tue = pw[(pw.a == "Monday") & (pw.b == "Tuesday")].iloc[0]
    sat_mon = pw[(pw.a == "Monday") & (pw.b == "Saturday")].iloc[0]
    assert mon_tue["p_holm"] > 0.05 and sat_mon["p"] < 0.01


def test_compare_periods_and_cliff(s):
    c = tsa.compare_periods(s, ("2020-01-06", "2020-03-15"), ("2020-03-16", "2020-06-27"))
    assert c["change_pct"] < -15 and c["ci95"][1] < 0 and c["cliffs_delta"] < -0.4
    assert tsa.cliffs_delta([2, 3], [0, 1]) == 1.0 and tsa.cliffs_delta([1], [1]) == 0.0


def test_trend_known_slope():
    t = pd.date_range("2020-01-01", periods=400, freq="1D")
    rng = np.random.default_rng(3)
    y = pd.Series(5 + 0.01 * np.arange(400) + rng.normal(0, 0.2, 400), index=t)
    r = tsa.trend(y)
    assert r["ci95"][0] < 0.01 < r["ci95"][1] and r["p"] < 1e-6 and r["tau"] > 0
    flat = tsa.trend(pd.Series(rng.normal(0, 1, 400), index=t))
    assert flat["p"] > 0.01


def test_change_points(s):
    seg = tsa.change_points(s, log=True)
    starts = list(seg["start"].iloc[1:])
    assert pd.Timestamp("2020-03-16") in starts
    assert seg.iloc[0]["level"] > seg.iloc[1]["level"]
    t = pd.date_range("2020-01-01", periods=120, freq="1D")
    step = pd.Series(np.r_[np.zeros(60), np.ones(60)] + np.random.default_rng(0).normal(0, .1, 120),
                     index=t)
    seg2 = tsa.change_points(step, deseason=None)
    assert list(seg2["start"].iloc[1:]) == [pd.Timestamp("2020-03-01")]


def test_periodogram_peaks():
    t = pd.date_range("2020-01-01", periods=24 * 60, freq="1h")
    y = pd.Series(np.sin(2 * np.pi * np.arange(len(t)) / 24) +
                  0.3 * np.sin(2 * np.pi * np.arange(len(t)) / 12.4206), index=t)
    y.iloc[100:300] = np.nan                                          # a gap is fine
    p = tsa.periodogram(y, "6h", "3D")
    assert abs(p.idxmax() - 24) < 0.3
    near_m2 = p[(p.index > 12.3) & (p.index < 12.55)]
    assert abs(near_m2.idxmax() - 12.42) < 0.06


def test_relations():
    t = pd.date_range("2020-01-01", periods=2000, freq="1h")
    rng = np.random.default_rng(1)
    x = pd.Series(rng.normal(size=2000), index=t).rolling(12, min_periods=1).mean()
    y = 2.0 * x.shift(5) + 0.05 * rng.normal(size=2000)
    lc = tsa.lagged_correlation(x, y, max_lag="12h")
    assert lc.idxmax() == pd.Timedelta("5h")
    lr = tsa.lag_regression(x, y, max_lag="12h")
    assert lr["lag"] == pd.Timedelta("5h") and abs(lr["slope"] - 2) < 0.05 and lr["r2"] > 0.95
    with pytest.warns(UserWarning, match="moving stack"):
        g = tsa.granger(x, y, freq="1h")          # 12-h smoothing: every 12th sample
    assert g["step"] in (11, 12, 13)
    xw = pd.Series(rng.normal(size=2000), index=t)
    yw = 0.5 * xw.shift(1) + rng.normal(size=2000)
    assert tsa.granger(xw, yw, freq="1h")["p"] < 1e-6 and tsa.granger(xw, yw, freq="1h")["step"] == 1
    g2 = tsa.granger(pd.Series(rng.normal(size=2000), index=t),
                     pd.Series(rng.normal(size=2000), index=t), freq="1h")
    assert g2["p"] > 0.001 and g2["lag"] >= 1


def test_hysteresis_lag_and_area():
    t = pd.date_range("2018-01-01", periods=3 * 365, freq="1D")
    x = pd.Series(np.sin(2 * np.pi * t.day_of_year / 365.25), index=t)
    y = pd.Series(np.sin(2 * np.pi * (t.day_of_year - 28) / 365.25), index=t)
    cyc, area, lag = tsa.hysteresis(x, y, by="week")
    assert len(cyc) >= 52 and lag == 4 and area != 0
    assert cyc.attrs["r"] > 0.95
    # dv/v falls when the water rises: same delay, negative correlation
    cyc, area, lag = tsa.hysteresis(x, -y, by="week")
    assert lag == 4 and cyc.attrs["r"] < -0.95


def test_robust_trend_log_axis_in_the_unit_shown():
    from msnoise.plots import tsa as tp
    t = pd.date_range("2018-01-01", periods=400, freq="1D")
    x = pd.Series(3e-9 * 10 ** np.random.default_rng(1).normal(0, 0.01, 400), index=t)
    fig = tp.robust_trend(x, log=True, scale=1e9, unit="nm")
    y = fig.axes[0].lines[0].get_ydata()
    assert np.nanmedian(y) == pytest.approx(np.log10(3), abs=0.01)


def test_breaks_and_to_local_days():
    t = pd.date_range("2018-01-01", periods=60, freq="1D")
    x = pd.Series(np.arange(60.0), index=t)
    with pytest.warns(UserWarning, match="daily values"):
        assert tsa.to_local(x, "America/Los_Angeles").equals(tsa.to_local(x))
    from msnoise.plots import tsa as tp
    th = pd.date_range("2018-01-01", periods=60 * 24, freq="1h")
    local = th.tz_localize("UTC").tz_convert("America/Los_Angeles")
    s = pd.Series(np.where(local.dayofweek == 6, 2.0, 1.0), index=th)      # Sundays, local
    fig = tp.breaks(s, time_zone="America/Los_Angeles", deseason=None)
    y = fig.axes[0].lines[0]
    days = pd.DatetimeIndex(y.get_xdata())
    v = np.asarray(y.get_ydata())
    assert set(days[v == 2.0].dayofweek) == {6} and not np.any((v > 1) & (v < 2))


def test_robust_trend_warns_on_persistent_residuals():
    rng = np.random.default_rng(3)
    e = np.zeros(900)
    for i in range(1, 900):
        e[i] = 0.97 * e[i - 1] + rng.normal()
    t = pd.date_range("2018-01-01", periods=900, freq="1D")
    with pytest.warns(UserWarning, match="persistent residuals"):
        tsa.robust_trend(pd.Series(e, index=t))


def test_plots_smoke(tmp_path, s):
    import matplotlib.pyplot as plt
    from msnoise.plots import tsa as tp
    kw = dict(scale=1e9, unit="nm")
    figs = [
        tp.timeseries(s.loc["2020-03-01":"2020-03-31"], annotations={"2020-03-16": "L"}, **kw),
        tp.clockplot(s, split="2020-03-16", **kw), tp.hourmap(s, log=True, **kw),
        tp.gridmap(s, **kw), tp.dailyplot(s, split="2020-03-16", **kw),
        tp.seasonal(s, by="weekday", split="2020-03-16", **kw),
        tp.seasonal(s, by="month", kind="box", **kw), tp.seasonal(s, by="hour", kind="band", **kw),
        tp.calendar(s, **kw), tp.decomposition(s, log=True, **kw), tp.breaks(s, log=True, **kw),
        tp.periodogram(s), tp.baseline(s, ("2020-01-06", "2020-03-15")),
        tp.overview(s, split="2020-03-16", outfile=str(tmp_path / "o.png"), **kw),
    ]
    t = pd.date_range("2018-01-01", periods=800, freq="1D")
    x = pd.Series(np.sin(np.arange(800) / 58.0), index=t)
    figs += [tp.hysteresis(x, x.shift(10)), tp.lagcorr(x, x.shift(10), "30D", "1D")]
    assert all(f is not None for f in figs) and (tmp_path / "o.png").stat().st_size > 50000
    with pytest.raises(ValueError):
        tp.seasonal(s, kind="pie")
    plt.close("all")


def test_day_night_window():
    from msnoise.plots.tsa import DayNightWindow
    assert DayNightWindow(22, 6)._spans()[0] == (0, 6, True)
    assert DayNightWindow(0, 24).off
    with pytest.raises(ValueError):
        DayNightWindow(25, 3)


# regressions (red-team review of the TSA module)

def _ar1(n, phi, rng):
    e = rng.normal(size=n)
    x = np.empty(n)
    x[0] = e[0]
    for i in range(1, n):
        x[i] = phi * x[i - 1] + e[i] * np.sqrt(1 - phi ** 2)
    return x


def test_segment_is_the_optimal_partition():
    import itertools
    rng = np.random.default_rng(3)

    def brute(y, pen, ms):
        n, best = len(y), (np.inf, None)
        for k in range(n // ms):
            for bk in itertools.combinations(range(ms, n - ms + 1), k):
                e = [0, *bk, n]
                if any(b - a < ms for a, b in zip(e[:-1], e[1:])):
                    continue
                o = sum(((y[a:b] - y[a:b].mean()) ** 2).sum()
                        for a, b in zip(e[:-1], e[1:])) + pen * k
                if o < best[0] - 1e-12:
                    best = (o, list(bk))
        return best[1]
    for _ in range(60):
        n, ms = int(rng.integers(8, 14)), int(rng.integers(1, 5))
        y = rng.normal(size=n) + np.repeat(rng.normal(size=3) * 2, 5)[:n]
        assert tsa._segment(y, 1.0, ms) == brute(y, 1.0, ms)


def test_change_points_autocorrelated_noise():
    rng = np.random.default_rng(4)
    t = pd.date_range("2020-01-01", periods=365, freq="1D")
    nb = [len(tsa.change_points(pd.Series(_ar1(365, 0.7, rng) + 5, index=t),
                                deseason=None)) - 1 for _ in range(20)]
    assert np.mean(nb) < 0.5
    y = pd.Series(_ar1(365, 0.5, rng) + np.r_[np.zeros(180), np.full(185, 2.0)], index=t)
    br = tsa.change_points(y, deseason=None)["start"].iloc[1:]
    assert len(br) >= 1 and abs((br.iloc[0] - t[180]).days) <= 10


def test_to_local_keeps_the_dst_fall_back_hour():
    d = pd.Series(np.r_[np.full(150, 100.0), np.full(138, 200.0)],
                  index=pd.date_range("2024-10-26 22:00", periods=288, freq="10min"))
    n = tsa.to_local(d, "Europe/Brussels", agg="count")
    assert n.sum() == len(d) and n.loc["2024-10-27 02:00"] == 2      # nothing dropped


def test_periodogram_long_fine_series():
    import tracemalloc
    t = pd.date_range("2019-01-01", periods=6 * 24 * 270, freq="10min")
    s = pd.Series(np.sin(2 * np.pi * np.arange(len(t)) / (6 * 12.4206)), index=t)
    tracemalloc.start()
    p = tsa.periodogram(s)
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    assert peak < 500e6
    assert p[(p.index > 12.3) & (p.index < 12.55)].max() > 0.9      # narrow M2 sampled


def test_compare_and_trend_autocorrelated_null():
    rng = np.random.default_rng(5)
    t = pd.date_range("2020-01-01", periods=365, freq="1D")
    fp_mw = fp_mk = 0
    for _ in range(40):
        x = pd.Series(_ar1(140, 0.8, rng) + 10, index=t[:140])
        fp_mw += tsa.compare_periods(x, (t[0], t[69]), (t[70], t[139]))["p_mannwhitney"] < 0.05
        fp_mk += tsa.trend(pd.Series(_ar1(365, 0.8, rng), index=t))["p"] < 0.05
    assert fp_mw <= 8 and fp_mk <= 8                                  # nominal 2 of 40


def test_granger_with_gaps_and_relation_errors():
    rng = np.random.default_rng(6)
    t = pd.date_range("2020-01-01", periods=500, freq="1D")
    x = pd.Series(rng.normal(size=500), index=t)
    y = x.shift(1) + 0.1 * rng.normal(size=500)
    m = rng.random(500) < 0.3
    assert tsa.granger(x.mask(m), y.mask(m), step=1, lags=1)["p"] < 1e-6
    with pytest.raises(ValueError):
        tsa.lag_regression(x.loc[:"2020-03-01"], y.loc["2020-06-01":], "2D", "1D")
    th = pd.date_range("2020-01-01", periods=48, freq="1h")
    tsa.hysteresis(pd.Series(np.arange(48.0), index=th), pd.Series(np.arange(48.0), index=th),
                   by="hour")
    with pytest.raises(ValueError):
        tsa.baseline_change(pd.Series(-150.0, index=t), (t[0], t[10]))


def test_seasonal_split_with_empty_side(s):
    import matplotlib.pyplot as plt
    from msnoise.plots import tsa as tp
    tp.seasonal(s, by="weekday", split="2030-01-01")
    plt.close("all")


def test_psd_rms_generic_types_and_amplitude_tsa(tmp_path, monkeypatch, s):
    import matplotlib.pyplot as plt
    import xarray as xr
    from msnoise.plots import psd_rms as p, amplitude as pa
    data = {"BE.UCC..HHZ": s.to_frame("1.0-10.0")}
    for typ in ("seasonal", "calendar", "decomposition", "breaks", "periodogram", "overview"):
        fn = tmp_path / f"{typ}.png"
        p._plot_generic(typ, data, outfile=str(fn), show=False, split_date="2020-03-16")
        assert fn.stat().st_size > 0, typ
    plt.close("all")

    class R:
        def get_envelope(self, *a, **k):
            env = xr.DataArray(np.ones((1, 2)), dims=("band", "times"),
                               coords={"band": ["1.0-5.0"], "times": s.index[:2]})
            env.attrs["units"] = "m/s"
            return xr.Dataset({"ENV": env})

        def get_rsam(self, *a, **k):
            return xr.DataArray(s.values, dims="times", coords={"times": s.index}, name="RSAM")

    class DB:
        def close(self):
            pass
    monkeypatch.setattr(pa, "_result", lambda i: (DB(), R()))
    for typ in ("clockplot", "seasonal"):
        fn = tmp_path / f"amp_{typ}.png"
        pa.main("BE.UCC..HHZ", plot_type=typ, outfile=str(fn), split="2020-03-16")
        assert fn.stat().st_size > 0
    plt.close("all")


def test_cli_plot_types():
    from click.testing import CliRunner
    from msnoise.scripts.msnoise import cli
    r = CliRunner()
    for cmd in (["stats", "plot-psd-rms", "--help"], ["stats", "plot-amplitude", "--help"]):
        out = r.invoke(cli, cmd, obj={})
        assert out.exit_code == 0 and "seasonal" in out.output and "periodogram" in out.output
    assert "--timezone" in r.invoke(cli, ["stats", "plot-amplitude", "--help"], obj={}).output


# regressions (second red-team review)

def test_compare_periods_short_persistent_normal_interval_only():
    t = pd.date_range("2020-01-01", periods=28, freq="1D")
    x = pd.Series(np.linspace(0, 1, 28) + 1, index=t)                  # smooth ramp
    with pytest.warns(UserWarning):
        c = tsa.compare_periods(x, (t[0], t[13]), (t[14], t[27]))
    assert np.isfinite(c["ci95"][0]) and c["ci95"][0] < c["change"] < c["ci95"][1]


def test_month_groups_of_persistent_noise():
    rng = np.random.default_rng(7)
    t = pd.date_range("2020-01-01", periods=3 * 365, freq="1D")
    fp = sum(tsa.group_test(pd.Series(_ar1(len(t), 0.8, rng), index=t), "month")["p_kruskal"]
             < 0.05 for _ in range(30))
    assert fp <= 6
    with pytest.warns(UserWarning):
        tsa.group_test(pd.Series(_ar1(500, 0.5, rng), index=t[:500]), "month")


def test_align_regular_grid_and_no_overlap():
    t = pd.date_range("2020-01-01", periods=10, freq="1h")
    df = tsa.align(pd.Series(1.0, index=t[:3]), pd.Series(2.0, index=t[7:]))
    assert len(df) == 10
    with pytest.raises(ValueError):
        tsa.lag_regression(pd.Series(np.arange(3.0), index=t[:3]),
                           pd.Series(np.arange(3.0), index=t[7:]), "3h", "1h")


def test_periodogram_short_periods_not_aliased():
    t = pd.date_range("2020-01-01", periods=6 * 24 * 20, freq="10min")
    s = pd.Series(np.sin(2 * np.pi * np.arange(len(t)) / 4.5), index=t)   # 45 min
    p = tsa.periodogram(s, min_period="30min", max_period="1D")
    assert abs(p.idxmax() - 0.75) < 0.01


def test_trend_refuses_huge_series():
    t = pd.date_range("2020-01-01", periods=30000, freq="1h")
    with pytest.raises(ValueError):
        tsa.trend(pd.Series(np.zeros(30000), index=t), freq="1h")


def test_robust_trend_huber():
    import matplotlib.pyplot as plt
    from msnoise.plots import tsa as tp
    rng = np.random.default_rng(21)
    t = pd.date_range("2018-01-01", periods=3 * 365, freq="1D")
    td = np.arange(len(t))
    y = 0.002 * td + 2 * np.sin(2 * np.pi * td / 365.25) + rng.normal(size=len(t))
    y += np.where(t >= "2019-06-01", 1.5, 0.0)
    spikes = rng.random(len(t)) < 0.03
    y[spikes] += 40
    s = pd.Series(y, index=t).drop(t[rng.random(len(t)) < 0.1])
    r = tsa.trend(s, method="huber", steps=["2019-06-01"])
    assert r["ci95"][0] < 0.002 < r["ci95"][1]
    assert r["coef"].loc["step 2019-06-01", "estimate"] == pytest.approx(1.5, abs=0.3)
    assert r["fit"]["weight"][spikes[np.isin(t, s.index)]].max() < 0.2   # spikes downweighted
    ols = np.polyfit(td[np.isin(t, s.index)], s.values, 1)[0]
    assert abs(r["slope_per_day"] - 0.002) < abs(ols - 0.002) or abs(ols - 0.002) < 2e-4
    with pytest.raises(ValueError):
        tsa.robust_trend(s, steps=["2030-01-01"])               # step outside the data
    with pytest.raises(ValueError):
        tsa.trend(s, method="ols")
    assert tp.robust_trend(s, steps=["2019-06-01"]) is not None
    plt.close("all")


def test_robust_trend_matches_statsmodels():
    sm = pytest.importorskip("statsmodels.api")
    rng = np.random.default_rng(22)
    t = pd.date_range("2018-01-01", periods=400, freq="1D")
    td = np.arange(400.0)
    y = 0.01 * td + np.cos(2 * np.pi * td / 365.25) + rng.standard_t(3, 400)
    r = tsa.robust_trend(pd.Series(y, index=t))
    X = np.column_stack([np.ones(400), td, np.cos(2 * np.pi * td / 365.25),
                         np.sin(2 * np.pi * td / 365.25)])
    ref = sm.RLM(y, X, M=sm.robust.norms.HuberT(1.345)).fit().params
    assert np.allclose(r["coef"]["estimate"].values, ref, rtol=0.05, atol=0.02)


def test_welch_anova_and_runs_split_at_gaps():
    from scipy import stats
    rng = np.random.default_rng(23)
    vals = [rng.normal(0, 1, 12), rng.normal(0.5, 3, 20), rng.normal(0, 0.5, 10)]
    assert np.isnan(tsa._welch_anova([rng.normal(size=9), rng.normal(size=30)])[0])
    F, p = tsa._welch_anova(vals)
    ref = stats.f_oneway(*vals, equal_var=False)
    assert F == pytest.approx(ref.statistic) and p == pytest.approx(ref.pvalue)
    t = pd.date_range("2019-01-01", "2020-01-31", freq="1D")
    s = pd.Series(1.0, index=t)
    s = s[(s.index < "2019-02-01") | (s.index >= "2020-01-01")]   # Feb–Dec 2019 missing
    rm, lab = tsa._run_means(s, "month", warn=False)
    assert len(rm) == 2 and list(lab) == [1, 1]                    # two Januaries


def test_to_local_spring_hour_and_duplicates():
    t = pd.date_range("2021-03-27 22:00", periods=8, freq="1h")       # UTC
    s = pd.Series(1.0, index=t)
    loc = tsa.to_local(s, "Europe/Brussels", "1h", agg="sum")
    assert np.isnan(loc.loc["2021-03-28 02:00"])                      # no such local hour
    with pytest.warns(UserWarning, match="duplicate"):
        tsa.as_series(pd.Series([1.0, 2.0], index=[t[0], t[0]]))
def test_group_test_blocked_power_and_size():
    """Week-blocked tests keep power on persistent series (the run-mean tests
    found a weekend effect 0 % of the time at φ = 0.9) and their size."""
    import warnings as _w
    rng = np.random.default_rng(34)
    t = pd.date_range("2020-01-06", periods=728, freq="1D")
    wk = (t.dayofweek >= 5).astype(float)
    hits = fp = 0
    with _w.catch_warnings():
        _w.simplefilter("ignore")
        for _ in range(30):
            x = _ar1(728, 0.9, rng)
            fp += tsa.group_test(pd.Series(x, index=t), "weekday")["p"] < 0.05
            y = x - 0.3 * np.sqrt(1 - 0.81) * wk                 # −0.3 innovation σ
            hits += tsa.group_test(pd.Series(y, index=t), "weekend")["p"] < 0.05
    assert fp <= 5 and hits >= 8
    with pytest.raises(ValueError, match="5 complete blocks"):
        tsa.group_test(pd.Series(rng.normal(size=20), index=t[:20]), "weekday")
def _ma(n, k, rng):
    """k-sample moving average of white noise (a moving stack)."""
    return np.convolve(rng.standard_normal(n + k), np.ones(k) / k, "valid")[:n]


def test_lrv_prewhitened_ar1():
    rng = np.random.default_rng(30)
    x = _ar1(40_000, 0.5, rng)              # unit variance: LRV = (1 − φ²)/(1 − φ)² = 3
    lrv, rho = tsa._lrv_prewhitened(x)
    assert lrv == pytest.approx(3.0, rel=0.1) and rho == pytest.approx(0.5, abs=0.03)


def test_ma_length_detector():
    rng = np.random.default_rng(31)
    assert tsa._ma_length(_ma(730, 30, rng)) in (29, 30, 31)
    assert tsa._ma_length(_ar1(730, 0.9, rng)) is None


def test_change_points_moving_stack_and_persistent():
    """A 30-day moving stack gave breaks in every 2-year noise series with the
    former AR(1) penalty (φ capped at 0.8); the long-run-variance penalty
    keeps them rare and still finds a 3σ step."""
    import warnings as _w
    rng = np.random.default_rng(32)
    t = pd.date_range("2020-01-06", periods=730, freq="1D")
    with _w.catch_warnings():
        _w.simplefilter("ignore")
        fb = sum(len(tsa.change_points(pd.Series(_ma(730, 30, rng), index=t))) > 1
                 for _ in range(20))
        fb += sum(len(tsa.change_points(pd.Series(_ar1(730, 0.9, rng), index=t))) > 1
                  for _ in range(20))
        hits = 0
        for _ in range(10):
            x = _ar1(730, 0.95, rng)
            x = x + 3 * x.std() * (np.arange(730) >= 365)
            seg = tsa.change_points(pd.Series(x, index=t))
            hits += any(abs((st - t[365]).days) <= 30 for st in seg["start"].iloc[1:])
    assert fb <= 3 and hits >= 8
    with pytest.warns(UserWarning, match="moving stack"):
        seg = tsa.change_points(pd.Series(_ma(730, 30, rng), index=t))
    assert seg.attrs["ma_length"] in (29, 30, 31) and seg.attrs["iterations"] >= 1


@pytest.mark.slow
def test_change_points_null_rate_slow():
    import warnings as _w
    rng = np.random.default_rng(33)
    t = pd.date_range("2020-01-06", periods=730, freq="1D")
    with _w.catch_warnings():
        _w.simplefilter("ignore")
        for gen, lim in ((lambda: _ar1(730, 0.95, rng), 0.12), (lambda: _ma(730, 30, rng), 0.05),
                         (lambda: rng.standard_normal(730), 0.03)):
            fb = sum(len(tsa.change_points(pd.Series(gen(), index=t))) > 1 for _ in range(150))
            assert fb / 150 <= lim


def test_granger_size_moving_stacks():
    """Independent 30-day moving stacks: 10–18 % false positives before; with
    the detected step and Toda–Yamamoto, nominal."""
    import warnings as _w
    rng = np.random.default_rng(35)
    t = pd.date_range("2020-01-06", periods=730, freq="1D")
    with _w.catch_warnings():
        _w.simplefilter("ignore")
        fp = sum(tsa.granger(pd.Series(_ma(730, 30, rng), index=t),
                             pd.Series(_ma(730, 30, rng), index=t))["p"] < 0.05
                 for _ in range(40))
    assert fp <= 5


def test_amplitude_ci_anisotropic_contains_estimate():
    """Unequal / correlated cos-sin variances: the interval contains |β|
    (the noncentral-χ² inversion with det(S)^¼ could exclude it)."""
    from msnoise.core.tsa import _amp_ci
    beta = np.array([-0.477, -0.153])
    S = np.array([[2.8e-5, 1.5e-5], [1.5e-5, 2.9e-5]])
    lo, hi = _amp_ci(beta, S)
    a = float(np.hypot(*beta))
    assert lo < a < hi
    # isotropic S: the profile interval is ≈ Â ± 1.96 σ
    lo, hi = _amp_ci(np.array([0.3, 0.4]), np.eye(2) * 1e-4)
    assert abs(lo - (0.5 - 1.96e-2)) < 2e-3 and abs(hi - (0.5 + 1.96e-2)) < 2e-3
    # not significant (W < χ²₂ 95 %): lower end 0
    lo, hi = _amp_ci(np.array([0.01, 0.0]), np.eye(2) * 1e-4)
    assert lo == 0.0 and hi > 0.01


def test_seasonal_amplitude_coverage_white_noise():
    """2-year record (not a whole number of years), white noise: the 95 %
    interval covers the true amplitude in most realisations (was ~12 %)."""
    rng = np.random.default_rng(0)
    idx = pd.date_range("2020-03-12", "2022-04-13")
    t = np.arange(len(idx))
    hits = 0
    for _ in range(20):
        s = pd.Series(0.5 * np.cos(2 * np.pi * t / 365.25) + 0.1 * rng.standard_normal(len(t)), index=idx)
        h = tsa.robust_trend(s, freq="1D", harmonics=("365.25D",))["harmonics"].iloc[0]
        assert h.amp_lo <= h.amplitude <= h.amp_hi
        hits += h.amp_lo <= 0.5 <= h.amp_hi
    assert hits >= 16


def test_amplitude_ci_high_snr_and_degenerate():
    """High A/σ, anisotropic S: width ≈ 2·1.96·√(uᵀSu) (a grid search was
    too narrow there); singular S: NaN."""
    from msnoise.core.tsa import _amp_ci
    S = np.array([[9e-6, 0.0], [0.0, 1e-6]])
    beta = np.array([0.6, 0.8])
    lo, hi = _amp_ci(beta, S)
    u = beta / np.hypot(*beta)
    assert abs((hi - lo) / (2 * 1.959964 * np.sqrt(u @ S @ u)) - 1) < 0.01
    assert all(np.isnan(_amp_ci(np.array([0.3, 0.4]), np.diag([1e-4, 1e-18]))))
    assert all(np.isnan(_amp_ci(np.array([0.3, 0.4]), np.full((2, 2), np.nan))))


def test_slow_variation_under_noise_needs_ten_day_values():
    # AR(1) φ 0.95 + white noise of the same size, no trend: the lag-1
    # correction misses the slow part on daily values
    rng = np.random.default_rng(99)
    n, t = 1460, pd.date_range("2018-01-01", periods=1460, freq="1D")
    false = 0
    for _ in range(40):
        e = rng.normal(size=n + 300) * np.sqrt(1 - 0.95 ** 2)
        y = np.zeros(n + 300)
        for i in range(1, n + 300):
            y[i] = 0.95 * y[i - 1] + e[i]
        false += tsa.trend(pd.Series(y[300:] + rng.normal(size=n), index=t), freq="10D")["p"] < 0.05
    assert false <= 7                       # 5 % expected; about 20 of 40 on daily values


def test_robust_trend_monthly_values_on_a_short_record():
    t = pd.date_range("2018-01-01", periods=730, freq="1D")
    x = pd.Series(np.random.default_rng(2).normal(size=730), index=t)
    r = tsa.robust_trend(x, freq="30D", harmonics=())
    assert r["n"] >= 24 and np.isfinite(r["slope_per_day"])


def test_slow_variation_under_noise_is_detected():
    import warnings
    rng = np.random.default_rng(11)
    n, t = 1000, pd.date_range("2018-01-01", periods=1000, freq="1D")

    def ar(phi):
        e = rng.normal(size=n + 300) * np.sqrt(1 - phi ** 2)
        y = np.zeros(n + 300)
        for i in range(1, n + 300):
            y[i] = phi * y[i - 1] + e[i]
        return y[300:]
    hit = [tsa._slow_under_noise(ar(0.95) + rng.normal(size=n)) for _ in range(40)]
    assert np.mean(hit) > 0.7
    stack30 = lambda: np.convolve(rng.normal(size=n + 29), np.ones(30), "valid")   # noqa: E731
    for other in (lambda: ar(0.5), lambda: ar(0.95), stack30):
        assert np.mean([tsa._slow_under_noise(other()) for _ in range(40)]) < 0.1
    y = pd.Series(ar(0.97) + 0.7 * rng.normal(size=n), index=t)
    with pytest.warns(UserWarning, match="slow variation"):
        tsa.trend(y)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        tsa.trend(y, freq="10D")
    # every function that corrects for the lag-1 correlation warns
    for call in (lambda: tsa.robust_trend(y, harmonics=()), lambda: tsa.change_points(y),
                 lambda: tsa.compare_periods(y, ("2018-01-01", "2019-05-01"),
                                             ("2019-05-02", "2020-09-20"))):
        with pytest.warns(UserWarning, match="slow variation"):
            call()
