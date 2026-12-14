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
    assert r["p_kruskal"] < 1e-6 and r["epsilon2"] > 0.3 and r["n_groups"] == 2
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
    g = tsa.granger(x, y, max_lag=6, freq="1h")
    assert g["p"].iloc[-1] < 1e-6
    g2 = tsa.granger(pd.Series(rng.normal(size=2000), index=t),
                     pd.Series(rng.normal(size=2000), index=t), max_lag=2, freq="1h")
    assert (g2["p"] > 0.001).all()


def test_hysteresis_lag_and_area():
    t = pd.date_range("2018-01-01", periods=3 * 365, freq="1D")
    x = pd.Series(np.sin(2 * np.pi * t.day_of_year / 365.25), index=t)
    y = pd.Series(np.sin(2 * np.pi * (t.day_of_year - 28) / 365.25), index=t)
    cyc, area, lag = tsa.hysteresis(x, y, by="week")
    assert len(cyc) >= 52 and lag == 4 and area != 0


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
