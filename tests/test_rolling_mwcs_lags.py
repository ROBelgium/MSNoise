"""Rolling reference: MWCS keeps a fixed lag axis (window centres) and the
effective lags per row (TEFF), so incremental batches merge into one file."""
import numpy as np
import pandas as pd
import xarray as xr

from msnoise.core.compute import mwcs_dtt_fit, mwcs_dtt_fit_rows


def _rows(rng, n=6, nw=20):
    t = np.linspace(-60, 60, nw)
    M = 0.001 * t[None, :] + 1e-4 * rng.standard_normal((n, nw))
    EM = np.full((n, nw), 0.01)
    C = np.full((n, nw), 0.9)
    return t, M, EM, C


KW = dict(start=10.0, width=40.0, wlen=6.0, mincoh=0.5, maxerr=0.5,
          maxdtt=0.1, fit="huber", pmax=0)


def test_rows_without_teff_is_the_plain_fit():
    t, M, EM, C = _rows(np.random.default_rng(0))
    a, b = mwcs_dtt_fit(M, EM, C, t, **KW), mwcs_dtt_fit_rows(M, EM, C, t, None, **KW)
    np.testing.assert_array_equal(a["m"], b["m"])


def test_rows_grouped_by_lag_axis():
    t, M, EM, C = _rows(np.random.default_rng(1))
    teff = np.vstack([np.broadcast_to(t * 1.02, (3, t.size)),
                      np.broadcast_to(t * 0.97, (3, t.size))])
    f = mwcs_dtt_fit_rows(M, EM, C, t, teff, **KW)
    g1 = mwcs_dtt_fit(M[:3], EM[:3], C[:3], t * 1.02, **KW)
    g2 = mwcs_dtt_fit(M[3:], EM[3:], C[3:], t * 0.97, **KW)
    np.testing.assert_allclose(f["m"], np.r_[g1["m"], g2["m"]])


def test_incremental_batches_merge(tmp_path):
    from msnoise.core.io import xr_get_mwcs, xr_save_mwcs
    t = np.linspace(-60, 60, 20)

    def batch(days, scale):
        times = pd.to_datetime(days)
        M = np.zeros((len(days), t.size, 3))
        return xr.Dataset({
            "MWCS": xr.DataArray(M, dims=["times", "taxis", "keys"],
                                 coords={"times": times, "taxis": t,
                                         "keys": ["M", "EM", "MCOH"]}),
            "TEFF": xr.DataArray(np.broadcast_to(t * scale, (len(days), t.size)).copy(),
                                 dims=["times", "taxis"],
                                 coords={"times": times, "taxis": t})})

    args = (str(tmp_path), ["lin"], "mwcs_1", "A.B.00", "A.C.00", "ZZ", ("1D", "1D"), t)
    xr_save_mwcs(*args[:7], args[7], batch(["2020-01-02", "2020-01-03"], 1.02))
    xr_save_mwcs(*args[:7], args[7], batch(["2020-01-04"], 0.97))
    ds = xr_get_mwcs(str(tmp_path), ["lin", "mwcs_1"], "A.B.00", "A.C.00", "ZZ", ("1D", "1D"))
    assert ds.sizes["times"] == 3
    np.testing.assert_allclose(ds["TEFF"].values[:, -1], [61.2, 61.2, 58.2])
