"""Math/physics red-team fixes (round 2)."""
from types import SimpleNamespace as NS

import numpy as np
import xarray as xr

from msnoise.core.io import _freq_average_wct
from msnoise.core.signal import stack
from msnoise.s03_compute_no_rotation import _pair_indexes


def test_ac_not_routed_as_sc_when_ac_off():
    names = [["BE", "A", "00", "HHE"], ["BE", "A", "00", "HHN"],
             ["BE", "A", "00", "HHZ"]]
    params = NS(cc=NS(components_to_compute=[],
                      components_to_compute_single_station=["ZZ", "EN", "EZ"]))
    _, ac, sc = _pair_indexes(names, {"BE.A.00:BE.A.00"}, params,
                              NS(CC=False, AC=False, SC=True))
    assert ac == []
    comps = {p[0].rsplit("_", 1)[1] for p in sc}
    assert "ZZ" not in comps and comps == {"EN", "EZ"}


def test_pws_gate_longer_than_trace():
    rng = np.random.default_rng(0)
    data = rng.standard_normal((8, 21))
    out = stack(data, "pws", pws_timegate=100.0, goal_sampling_rate=20.0)
    assert out.shape == (21,) and np.isfinite(out).all()


def _wct_ds(nf, valid):
    f = np.linspace(1.0, 2.0, nf)
    t = np.arange(3)
    dtt = np.zeros((3, nf))
    dtt[:, valid:] = np.nan
    mk = lambda a: xr.DataArray(a, dims=("times", "frequency"),
                                coords={"times": t, "frequency": f})
    return xr.Dataset({"DTT": mk(dtt), "ERR": mk(np.ones((3, nf))),
                       "COH": mk(np.ones((3, nf)))})


def test_wct_n_ind_capped_by_valid_frequencies():
    # one valid frequency: the error cannot shrink
    _, err = _freq_average_wct(_wct_ds(40, 1), 1.0, 2.0, 0.0, "mean", ns=0.0)
    np.testing.assert_allclose(err.values, 1.0)


def test_wct_median_error_larger_than_mean():
    ds = _wct_ds(40, 40)
    _, e_mean = _freq_average_wct(ds, 1.0, 2.0, 0.0, "mean", ns=0.0)
    _, e_med = _freq_average_wct(ds, 1.0, 2.0, 0.0, "median", ns=0.0)
    np.testing.assert_allclose(e_med.values / e_mean.values,
                               np.sqrt(np.pi / 2), rtol=1e-6)
