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
