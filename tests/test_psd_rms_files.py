"""PSD RMS: one file per station-channel and day (no file shared by workers)."""
import numpy as np
import pandas as pd
import xarray as xr


def _rms(times):
    return xr.DataArray(np.arange(len(times) * 2, dtype=float).reshape(-1, 2),
                        coords=[pd.DatetimeIndex(times), ["1-10", "4-14"]],
                        dims=["times", "bands"], name="RMS").to_dataset()


def test_rms_day_files_and_reload(tmp_path):
    from msnoise.core.io import xr_save_rms, xr_load_rms
    t = pd.date_range("2019-06-19T22:00", "2019-06-21T23:00", freq="1h")
    ds = _rms(t)
    xr_save_rms(str(tmp_path), ["psd_1"], "psd_rms_1", "XX.AAA..HHZ", ds,
                days=["2019-06-20", "2019-06-21"])
    base = tmp_path / "psd_1" / "psd_rms_1" / "_output" / "XX.AAA..HHZ"
    assert sorted(f.name for f in base.iterdir()) == ["2019-06-20.nc", "2019-06-21.nc"]
    # a later batch of another day writes its own file, the others are untouched
    before = (base / "2019-06-20.nc").stat().st_mtime_ns
    xr_save_rms(str(tmp_path), ["psd_1"], "psd_rms_1", "XX.AAA..HHZ", ds,
                days=["2019-06-19"])
    assert (base / "2019-06-20.nc").stat().st_mtime_ns == before
    out = xr_load_rms(str(tmp_path), ["psd_1"], "psd_rms_1", "XX.AAA..HHZ")
    assert out.sizes["times"] == len(t)
    assert (np.diff(out.times.values) > np.timedelta64(0)).all()
    np.testing.assert_array_equal(out.RMS.values, ds.RMS.values)
    assert xr_load_rms(str(tmp_path), ["psd_1"], "psd_rms_1", "XX.BBB..HHZ") is None
