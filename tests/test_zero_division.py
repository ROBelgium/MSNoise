"""Degenerate inputs (zeros, constants, NaN rows): no division by zero, and
the outputs say "no measurement" (NaN / zero coherence) instead of garbage."""
import warnings

import numpy as np
import pytest

from msnoise.demo.data import reference_ccf

REF, T = reference_ccf("CC")
FS = 20.0


@pytest.fixture(autouse=True)
def _errors():
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        yield


def test_mwcs_identical_zero_and_nan_rows():
    from msnoise.core.compute import mwcs, mwcs_windows
    o = mwcs(REF, REF.copy(), 0.1, 1.0, FS, T[0], 12, 2)       # coherence 1
    assert np.nanmax(np.abs(o[:, 1])) < 1e-12
    z = REF.copy()
    z[:1500] = 0
    t, M, E, C = mwcs_windows(np.array([z, np.full_like(REF, np.nan)]), z,
                              0.1, 1.0, FS, T[0], 12, 2)
    assert np.isnan(M[0, 0]) and C[0, 0] == 0          # window of zeros
    assert np.isfinite(M[0, -10])
    assert np.isnan(M[1]).all() and (C[1] == 0).all()   # NaN row


def test_whiten_zero_traces_stay_zero():
    from msnoise.core.compute import whiten2
    from msnoise.core.signal import whiten_ccf
    out = whiten_ccf(np.array([REF, np.zeros_like(REF)]), T, FS, 0.1, 1.0)
    assert np.isfinite(out).all() and not out[1].any()
    n = 1000
    for wt in ("B", "HANN", "PSD"):
        f = np.fft.fft(np.zeros((1, n)), axis=1)
        whiten2(f, n, 8, 110, 10, 100, np.zeros((1, n // 2 + 1)), wt)
        assert not np.abs(f).any(), wt


def test_wct_zero_and_nan_current():
    from obspy.core import AttribDict
    from msnoise.core.compute import compute_wct_dtt_batch
    from msnoise.core.signal import xwt
    from msnoise.demo import defaults
    p = AttribDict(wavelet_dtt=defaults("wavelet_dtt"))
    for cur in (np.zeros_like(REF), np.full_like(REF, np.nan)):
        o = xwt(REF, cur, FS, 5, 0.25, 12, 0.1, 1.0, 30)
        compute_wct_dtt_batch(o[5], T, o[0], o[3], o[4], p, dist=0)


def test_stacks_and_stretching_of_zeros():
    from msnoise.core.signal import stack
    from msnoise.s10_stretching import stretch_mat_creation, stretching_measure
    z = np.zeros((3, REF.size))
    for m in ("linear", "pws", "tfpws"):
        stack(z, stack_method=m, goal_sampling_rate=FS, freqmin=0.1, freqmax=1.0)
    rs, d = stretch_mat_creation(REF, 0.02, 101)
    stretching_measure(rs, d, z, 0.02, 101)


def test_aggregation_single_pair_std_is_nan():
    from types import SimpleNamespace as NS
    import pandas as pd
    import xarray as xr
    import msnoise.core.io as io
    t = pd.date_range("2020-01-01", periods=4).values
    ds = xr.Dataset({"STR": (("times", "keys"),
                             np.c_[1 + np.zeros(4), np.full(4, .9), np.full(4, 1e-4)])},
                    coords={"times": t, "keys": ["Delta", "Coeff", "Error"]})
    mp = pytest.MonkeyPatch()
    mp.setattr(io, "_xr_get_stretching", lambda *a, **k: ds)
    p = NS(refstack=NS(ref_begin="2020-01-01", ref_end="2020-02-01"),
           category_layer=NS(dvv_quality_min=0.0, dvv_weighted_mean="Y",
                             dvv_trimmed_mean="N", dvv_trim_limit=3.0,
                             dvv_output_percent="Y", dvv_percentiles=""))
    out, _ = io.aggregate_dvv_pairs("/x", ["a"], "a", "stretching", ("1D", "1D"),
                                    "ZZ", "CC", [("A.B.00", "C.D.00")], p)
    mp.undo()
    assert np.isnan(out["std"].values).all()


def test_ppsd_max_period_no_empty_bins():
    from obspy import Trace, UTCDateTime
    from obspy.signal import PPSD
    from msnoise.core.signal import ppsd_max_period
    fs, L, w = 20.0, 3600.0, 0.125
    pmax = ppsd_max_period(L, fs, w)
    assert 60 < pmax < 80
    tr = Trace(np.random.default_rng(0).standard_normal(int(2 * L * fs)))
    tr.stats.update(dict(sampling_rate=fs, starttime=UTCDateTime(2024, 1, 1)))
    p = PPSD(tr.stats, metadata={"gain": 1., "poles": [], "zeros": [],
                                 "sensitivity": 1.}, ppsd_length=L,
             period_smoothing_width_octaves=w, period_step_octaves=0.0125,
             period_limits=(0.1, pmax))
    p.add(tr)                                # warnings are errors here


def test_check_flags_unresolved_long_periods():
    from types import SimpleNamespace as NS
    from msnoise.core.checks import _rule_psd
    p = NS(_layers={"psd": NS(psd_ppsd_period_limits="(0.01,100)", psd_ppsd_length=3600.0,
                              psd_ppsd_period_smoothing_width_octaves=0.125)})
    codes = [i.code for i in _rule_psd(p, ["psd_1"], {"raw_sr": 20.0})]
    assert "psd.periods_long" in codes
    p._layers["psd"].psd_ppsd_period_limits = "(0.01,50)"
    assert "psd.periods_long" not in [i.code for i in _rule_psd(p, ["psd_1"], {"raw_sr": 20.0})]
