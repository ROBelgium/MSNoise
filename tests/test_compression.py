"""NetCDF compression settings (msnoise.core.io)."""
import netCDF4
import numpy as np
import xarray as xr

from msnoise.core import io


def _ds():
    taxis = np.linspace(-120, 120, 4801)
    rng = np.random.default_rng(0)
    return xr.Dataset({"CCF": (["times", "taxis"], rng.standard_normal((5, 4801)))},
                      coords={"taxis": taxis, "times": np.arange(5)})


def _filters(fn, var):
    with netCDF4.Dataset(fn) as d:
        return d[var].filters(), d[var].dtype


def test_default_zstd_lossless_and_coords(tmp_path):
    io.configure_compression("zstd", 0)
    ds = _ds()
    fn = str(tmp_path / "a.nc")
    io._xr_save_and_close(ds, fn)
    f, dt = _filters(fn, "CCF")
    assert dt == np.float32
    assert f["zstd"] or f["zlib"]            # zlib when the plugin is missing
    ft, dtt = _filters(fn, "taxis")
    assert dtt == np.float64 and (ft["zstd"] or ft["zlib"])
    back = xr.load_dataset(fn)
    np.testing.assert_array_equal(back.CCF.values, ds.CCF.values.astype(np.float32))
    np.testing.assert_array_equal(back.taxis.values, ds.taxis.values)


def test_zlib_none_bitround_and_portable(tmp_path):
    ds = _ds()
    io.configure_compression("zlib", 0)
    assert io._f32_encoding(ds)["CCF"]["zlib"]
    io.configure_compression("none", 0)
    assert "zlib" not in io._f32_encoding(ds)["CCF"]
    io.configure_compression("zstd", 16)
    fn = str(tmp_path / "b.nc")
    io._xr_save_and_close(ds, fn)
    back = xr.load_dataset(fn).CCF.values
    ref = ds.CCF.values.astype(np.float32)
    assert np.max(np.abs(back - ref) / np.abs(ref)) < 2e-5
    enc = io._f32_encoding(ds, portable=True)
    assert enc["CCF"]["zlib"] and "quantize_mode" not in enc["CCF"]
    io.configure_compression("zstd", 0)


def test_bitround_spares_stretching(tmp_path):
    """STR (Delta = 1 + dv/v) is not bit-rounded: 12 bits would round dv/v
    to 0.012 % steps."""
    import pandas as pd
    t = pd.date_range("2020", periods=50)
    delta = 1 + np.linspace(-1e-3, 1e-3, 50)
    ds = xr.Dataset({"STR": (("times", "keys"), np.c_[delta, np.full(50, 0.9), np.full(50, 1e-4)])},
                    coords={"times": t, "keys": ["Delta", "Coeff", "Error"]})
    io.configure_compression("zstd", 12)
    try:
        assert "quantize_mode" not in io._f32_encoding(ds)["STR"]
        fn = str(tmp_path / "s.nc")
        io._xr_save_and_close(ds, fn)
        back = xr.load_dataset(fn).STR.sel(keys="Delta").values
        assert np.unique(back).size == 50
        assert np.max(np.abs(back - delta.astype(np.float32))) == 0
    finally:
        io.configure_compression("zstd", 0)
