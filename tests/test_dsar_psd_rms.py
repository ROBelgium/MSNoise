"""get_dsar from a psd_rms lineage (ratio of the band RMS)."""
import numpy as np
import pandas as pd
import pytest
import xarray as xr

from msnoise.core.io import xr_save_rms
from msnoise.results import MSNoiseResult


def _result(tmp_path, unit="m"):
    times = pd.date_range("2016-01-01", periods=2 * 144, freq="10min")
    lo = np.full(times.size, 2.0)
    lo[:144] = 4.0                                  # day 1: DSAR 4, day 2: DSAR 2
    ds = xr.DataArray(np.column_stack([lo, np.ones(times.size)]),
                      coords=[times, ["4.5-8.0", "8.0-16.0"]],
                      dims=["times", "bands"], name="RMS").to_dataset()
    ds.attrs["rms_unit"] = unit
    xr_save_rms(str(tmp_path), ["psd_1"], "psd_rms_1", "OV.CRPO..HHZ", ds)
    return MSNoiseResult._from_folder(["psd_1", "psd_rms_1"], str(tmp_path),
                                      lambda names: None)


@pytest.mark.filterwarnings("error::UserWarning")
def test_dsar_from_psd_rms(tmp_path):
    res = _result(tmp_path)
    dsar = res.get_dsar("OV.CRPO..HHZ")
    assert dsar.name == "DSAR" and dsar.sizes["times"] == 288
    assert dsar.attrs["unit"] == "m" and dsar.attrs["displacement"] == 1
    daily = dsar.resample(times="1D").median()
    np.testing.assert_allclose(daily.values, [4.0, 2.0])
    # tuple bands, native windows, time cut
    d2 = res.get_dsar("OV.CRPO..HHZ", (4.5, 8), (8, 16), start="2016-01-02", window=None)
    assert d2.sizes["times"] == 144 and np.allclose(d2.values, 2.0)
    # hourly median
    assert res.get_dsar("OV.CRPO..HHZ", window="1h", agg="median").sizes["times"] == 48


def test_dsar_psd_rms_unknown_band(tmp_path):
    with pytest.raises(ValueError, match="not in psd_rms bands"):
        _result(tmp_path).get_dsar("OV.CRPO..HHZ", "1-5", "8-16")


def test_dsar_psd_rms_not_displacement(tmp_path):
    with pytest.warns(UserWarning, match="not displacement"):
        d = _result(tmp_path, unit="m/s").get_dsar("OV.CRPO..HHZ")
    assert d.attrs["displacement"] == 0 and d.attrs["unit"] == "m/s"


@pytest.mark.filterwarnings("error::UserWarning")
def test_seed_id_dashes_location(tmp_path):
    """The CC convention for an empty location (--) works on per-channel outputs."""
    res = _result(tmp_path)
    a = res.get_dsar("OV.CRPO..HHZ")
    b = res.get_dsar("OV.CRPO.--.HHZ")
    np.testing.assert_allclose(a.values, b.values)
    assert res.get_psd_rms("OV.CRPO.--.HHZ") is not None
