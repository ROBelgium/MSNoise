"""Plots: WCT heatmap variables, psd_rms resampling and file names."""
import logging
import types
import matplotlib
import numpy as np
import pandas as pd
import xarray as xr


matplotlib.use("Agg")


def test_heatmap_uppercase_variables(monkeypatch):
    from msnoise.plots import wavelet_dtt_dvv as w
    t = pd.date_range("2020-01-01", periods=5)
    f = np.array([0.5, 1.0, 2.0])
    da = lambda: xr.DataArray(np.random.rand(5, 3), dims=("times", "frequency"),
                              coords={"times": t, "frequency": f})
    ds = xr.Dataset({"DTT": da(), "ERR": da(), "COH": da()})
    sta = types.SimpleNamespace(net="XX", sta="A", locs=lambda: ["00"])
    stb = types.SimpleNamespace(net="XX", sta="B", locs=lambda: ["00"])
    monkeypatch.setattr(w, "get_station_pairs", lambda db: [(sta, stb)])
    res = types.SimpleNamespace(_db=None, get_wct_dtt=lambda *a: ds)
    fig = w._plot_heatmap(res, ("5D", "1D"), "ZZ", logging.getLogger("t"))
    assert fig is not None and len(fig.axes) >= 3


def test_resample_not_finer_than_data():
    from msnoise.plots.psd_rms import localize_tz_and_reindex
    idx = pd.date_range("2024-01-01", periods=48, freq="1h")
    df = pd.DataFrame({"b": np.arange(48.0)}, index=idx)
    for freq in ("auto", "30min", "15min"):
        out = localize_tz_and_reindex(df, freq)
        assert len(out) == 48 and not out["b"].isna().any()
    out = localize_tz_and_reindex(df, "2h")              # coarser: honoured
    assert len(out) == 24


def _rms_data():
    idx = pd.date_range("2024-01-01", periods=24 * 30, freq="1h")  # naive UTC, as stored
    hour = idx.hour.values
    rng = np.random.default_rng(0)
    out = {}
    for k, sid in enumerate(("XX.AAA.00.HHZ", "XX.BBB.00.HHZ")):
        v = 1e-9 * (2 + np.sin(2 * np.pi * hour / 24) + 0.1 * rng.standard_normal(idx.size))
        out[sid] = pd.DataFrame({"1.0-10.0": v * (k + 1), "4.0-14.0": v}, index=idx)
    return out


def test_psd_rms_plots_write_files(tmp_path):
    import matplotlib.pyplot as plt
    import pytest
    from msnoise.plots import psd_rms as p
    data = _rms_data()
    ann = {"2024-01-10": "Holiday"}
    calls = {
        "timeseries": lambda f: p.plot_timeseries(data, annotations=ann, outfile=f,
                                                  show=False, time_zone="Europe/Brussels"),
        "clock": lambda f: p.plot_clockplot(data, split_date="2024-01-15",
                                            outfile=f, show=False),
        "hourmap": lambda f: p.plot_hourmap(data, band="4.0-14.0", annotations=ann,
                                            outfile=f, show=False),
        "gridmap": lambda f: p.plot_gridmap(data, outfile=f, show=False),
        "daily": lambda f: p.plot_dailyplot(data, split_date="2024-01-15",
                                            outfile=f, show=False),
    }
    for name, call in calls.items():
        fn = tmp_path / f"{name}.png"
        fig = call(str(fn))
        assert fn.stat().st_size > 0, name
        plt.close(fig)
        empty = {"timeseries": p.plot_timeseries, "clock": p.plot_clockplot,
                 "hourmap": p.plot_hourmap, "gridmap": p.plot_gridmap,
                 "daily": p.plot_dailyplot}[name]
        with pytest.raises(ValueError):
            empty({}, show=False)
