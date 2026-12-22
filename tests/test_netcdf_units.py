"""Every CC to dv/v file says its units and conventions."""
import numpy as np
import pandas as pd
import xarray as xr

from msnoise.core import io

T = pd.date_range("2020-01-02", periods=3)
LAG = np.arange(-2.0, 2.5, 0.5)
ARGS = ("out", ["filter_1"], "step_1", "XX.A.00", "XX.B.00", "ZZ", ("1D", "1D"))


def _reopen(name="step_1"):
    return xr.open_dataset(f"out/filter_1/{name}/_output/1D_1D/ZZ/XX.A.00_XX.B.00.nc")


def test_ccf_lag_and_time_conventions(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    da = xr.DataArray(np.zeros((3, LAG.size), "f4"), dims=["times", "taxis"],
                      coords={"times": T, "taxis": LAG}, name="CCF")
    io.xr_save_ccf(*ARGS, LAG, da.to_dataset())
    io.xr_save_ccf(*ARGS, LAG, da.to_dataset())          # merged with the stored file
    with _reopen() as ds:
        assert ds.taxis.attrs["units"] == "s" and "first to the second" in ds.taxis.attrs["long_name"]
        assert ds.times.attrs["time_label"] == "window_end"
        assert list(ds.times.values) == list(T.values)
        assert "cc_normalisation" in ds.CCF.attrs["long_name"]


def test_dtt_files_of_mwcs_and_wct_differ(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    keys = ["m", "em", "a", "ea", "m0", "em0"]
    mw = xr.DataArray(np.zeros((3, 6), "f4"), dims=["times", "keys"],
                      coords={"times": T, "keys": keys}, name="DTT").to_dataset()
    io.xr_save_dtt(*ARGS, mw)
    with _reopen() as ds:
        assert "a, ea: s" in ds.DTT.attrs["units_by_key"] and "units" not in ds.DTT.attrs
    f = np.array([0.1, 0.2])
    wct = xr.Dataset({v: (("times", "frequency"), np.zeros((3, 2), "f4"))
                      for v in ("DTT", "ERR", "COH")}, coords={"times": T, "frequency": f})
    a = list(ARGS)
    a[2] = "step_2"
    io.xr_save_wct_dtt(*a, f, wct)
    with _reopen("step_2") as ds:
        assert "fraction" in ds.DTT.attrs["units"] and "-dt/t" in ds.DTT.attrs["long_name"]
        assert ds.frequency.attrs["units"] == "Hz"
