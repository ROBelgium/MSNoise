"""Per-octave WCT dv/v, frequency-dependence diagnostic, dvv_freq_agg=octave."""
import logging
from types import SimpleNamespace as NS

import numpy as np
import pytest
import xarray as xr

import msnoise.core.io as io

F = np.geomspace(2.0, 8.0, 40)
T = np.arange("2020-01-01", "2020-12-31", dtype="datetime64[D]").astype(
    "datetime64[ns]")
NT = len(T)


def _ds(dvv_lo, dvv_hi, err_lo=1e-3, err_hi=1e-4, noise=0.0, seed=0):
    """WCT dt/t dataset: dv/v *dvv_lo* below 4 Hz, *dvv_hi* above (arrays)."""
    rng = np.random.default_rng(seed)
    lo = F < 4.0
    dvv = np.where(lo[None, :], np.asarray(dvv_lo)[:, None],
                   np.asarray(dvv_hi)[:, None])
    err = np.where(lo, err_lo, err_hi)[None, :] * np.ones((NT, 1))
    dvv = dvv + noise * err * rng.standard_normal(dvv.shape)
    mk = lambda a: (("times", "frequency"), a)
    return xr.Dataset({"DTT": mk(-dvv), "ERR": mk(err),
                       "COH": mk(np.full(dvv.shape, 0.9))},
                      coords={"times": T, "frequency": F})


def test_octave_edges():
    np.testing.assert_allclose(io.octave_edges(2, 8), [2, 4, 8])
    assert len(io.octave_edges(2, 3)) == 2          # one bin
    assert len(io.octave_edges(0.1, 1.0)) == 4       # 3.3 octaves: 3 bins


def test_octave_agg_gives_each_octave_same_weight():
    ds = _ds(np.full(NT, 0.02), np.full(NT, 0.002))
    wm, _ = io._freq_average_wct(ds, 2, 8, 0.0, "wmean", ns=0.6)
    oc, oe = io._freq_average_wct(ds, 2, 8, 0.0, "octave", ns=0.6)
    # 1/ERR² weights: the 4-8 Hz octave has 100 times the weight
    assert float(wm[0]) == pytest.approx(0.002, abs=5e-4)
    assert float(oc[0]) == pytest.approx(0.011, rel=1e-6)
    # independent bins: sqrt(err_lo² + err_hi²) / 2
    bands, dv, err = io._wct_octave_series(ds, 2, 8, 0.0, ns=0.6)
    np.testing.assert_allclose(oe, np.sqrt((err ** 2).sum(1)) / 2)
    np.testing.assert_allclose(dv[0], [0.02, 0.002])


def _params(agg="wmedian"):
    return NS(category_layer=NS(
        dvv_quality_min=0.0, dvv_weighted_mean="Y", dvv_trimmed_mean="N",
        dvv_trim_limit=3.0, dvv_output_percent="Y", dvv_percentiles="",
        dvv_freqmin=2.0, dvv_freqmax=8.0, dvv_freq_agg=agg),
        wavelet=NS(wct_ns_octaves=0.6))


def _run(monkeypatch, ds, agg="wmedian", ms=("1D", "1D")):
    monkeypatch.setattr(io, "xr_get_wct_dtt", lambda *a, **k: ds)
    return io.aggregate_dvv_pairs(
        "/x", ["a"], "a", "wavelet_dtt", ms, "ZZ", "CC",
        [("A.B.00", "C.D.00")], _params(agg))


def test_frequency_dependence_flagged(monkeypatch, caplog):
    season = 0.01 * np.sin(2 * np.pi * np.arange(NT) / 365.0)
    ds = _ds(3 * season, season, noise=1.0)
    with caplog.at_level(logging.WARNING, logger="msnoise"):
        out, dp = _run(monkeypatch, ds)
    assert dp["dvv_oct"].dims == ("pair", "fband", "times")
    np.testing.assert_allclose(dp["fband"], [np.sqrt(8), np.sqrt(32)])
    g = dp["oct_gain"].values[0]
    assert g[0] == pytest.approx(3, rel=0.05)
    assert g[1] == pytest.approx(1 / 3, rel=0.05)
    assert g[0] * g[1] == pytest.approx(1.0, rel=1e-12)   # symmetric
    assert (dp["oct_common_signal"].values == 1).all()
    assert out.attrs["oct_frequency_dependent"] == 1
    assert "depends on frequency" in caplog.text
    # octave series in percent, like dvv
    assert float(np.nanmax(dp["dvv_oct"][0, 0])) == pytest.approx(3.0, rel=0.05)


def test_no_frequency_dependence(monkeypatch, caplog):
    season = 0.01 * np.sin(2 * np.pi * np.arange(NT) / 365.0)
    ds = _ds(season, season, noise=1.0)
    with caplog.at_level(logging.WARNING, logger="msnoise"):
        out, dp = _run(monkeypatch, ds, ms=("10D", "1D"))
    np.testing.assert_allclose(dp["oct_gain"].values[0], 1.0, atol=0.05)
    assert out.attrs["oct_frequency_dependent"] == 0
    assert "depends on frequency" not in caplog.text


def test_octave_agg_in_aggregate(monkeypatch):
    ds = _ds(np.full(NT, 0.02), np.full(NT, 0.002))
    out, dp = _run(monkeypatch, ds, agg="octave")
    np.testing.assert_allclose(out["mean"].values, 1.1)
    np.testing.assert_allclose(dp["dvv"].values,
                               dp["dvv_oct"].mean("fband").values)


def test_one_band_no_octave_output(monkeypatch):
    ds = _ds(np.full(NT, 0.01), np.full(NT, 0.01))
    p = _params()
    p.category_layer.dvv_freqmin, p.category_layer.dvv_freqmax = 2.0, 3.5
    monkeypatch.setattr(io, "xr_get_wct_dtt", lambda *a, **k: ds)
    out, dp = io.aggregate_dvv_pairs(
        "/x", ["a"], "a", "wavelet_dtt", ("1D", "1D"), "ZZ", "CC",
        [("A.B.00", "C.D.00")], p)
    assert "dvv_oct" not in dp and "oct_gain" not in out.attrs


def test_mov_stack_rows():
    assert io._mov_stack_rows(("30D", "2D")) == pytest.approx(15)
    assert io._mov_stack_rows(("1D", "1D")) == 1


def _noise(nt, err, r=0.0, seed=0):
    """Two-octave noise, correlation *r* between octaves."""
    rng = np.random.default_rng(seed)
    a, b = rng.standard_normal((2, nt))
    return err * np.column_stack([a, r * a + np.sqrt(1 - r * r) * b])


def _days(n):
    return np.arange(n).astype("timedelta64[D]") + np.datetime64("2020-01-01", "ns")


def test_gain_symmetric_with_correlated_noise():
    # true gain 1, SNR 1, noise correlated r = 0.2 between bins
    # (the old ERR-corrected OLS gave g_lo·g_hi ≈ 3.8 here)
    nt = 1100
    s = 1e-3 * np.sin(2 * np.pi * np.arange(nt) / 180.0)
    dv = s[:, None] + _noise(nt, 1e-3 / np.sqrt(2), r=0.2, seed=3)
    g, lge, coh, com = io.octave_gain(dv, _days(nt), ("1D", "1D"))
    assert com.all()
    assert g[0] * g[1] == pytest.approx(1.0, rel=1e-12)
    assert abs(np.log(g[0])) < 0.25


def test_gain_noise_only_no_common_signal():
    dv = _noise(NT, 1e-3, seed=1)
    g, lge, coh, com = io.octave_gain(dv, T, ("1D", "1D"))
    assert not com.any() and np.isnan(g).all()


def test_gain_moving_stack_noise_ignored():
    # 30-day moving average every 2 days: noise correlated over 15 rows,
    # gone at a lag of one window; signal amplitude 2:1
    rng = np.random.default_rng(0)  # 40-seed MC: median g 1.99, ln scatter 0.10 vs SE 0.09
    daily = rng.standard_normal((2000, 2)) * 3e-3
    sm = np.array([daily[i:i + 30].mean(0) for i in range(0, 1970, 2)])
    nt = len(sm)
    s = 1e-3 * np.sin(2 * np.pi * np.arange(nt) * 2 / 365.0)
    dv = np.column_stack([2 * s, s]) + sm
    t = np.arange(nt).astype("timedelta64[D]") * 2 + np.datetime64("2020-01-01", "ns")
    g, lge, coh, com = io.octave_gain(dv, t, ("30D", "2D"))
    assert com.all()
    assert abs(np.log(g[0] / 2)) < 3 * lge[0]
    assert coh[0] == pytest.approx(1, abs=0.2)
    g0, _, _, com0 = io.octave_gain(sm, t, ("30D", "2D"))
    assert not com0.any()


def test_noise_only_reconstructed_no_warning(monkeypatch, caplog):
    # red noise after reconstruction used to be flagged (g ≈ 0 ± 0.08)
    nz = _noise(NT, 1e-3, seed=2)
    ds = _ds(nz[:, 0], nz[:, 1], err_lo=1e-3, err_hi=1e-3)
    p = _params(agg="wmean")
    p.refstack = NS(ref_begin="-10", ref_end="-6")
    p.category_layer.dvv_reconstruct = "Y"
    p.category_layer.dvv_reconstruct_smooth = 0.01
    p.category_layer.dvv_reconstruct_anchor = ""
    monkeypatch.setattr(io, "xr_get_wct_dtt", lambda *a, **k: ds)
    with caplog.at_level(logging.WARNING, logger="msnoise"):
        out, dp = io.aggregate_dvv_pairs(
            "/x", ["a"], "a", "wavelet_dtt", ("1D", "1D"), "ZZ", "CC",
            [("A.B.00", "C.D.00")], p)
    assert out.attrs["oct_frequency_dependent"] == 0
    assert (out.attrs["oct_common_signal"] == 0).all()
    assert "depends on frequency" not in caplog.text


def test_octave_combine_needs_all_bins():
    dv = np.array([[1.0, 3.0], [np.nan, 3.0]])
    err = np.ones_like(dv)
    m, e = io._octave_combine(dv, err)
    assert m[0] == 2.0 and np.isnan(m[1]) and np.isnan(e[1])


def test_edges_clipped_to_grid():
    # band wider than the grid: no empty bin
    ds = _ds(np.full(NT, 0.01), np.full(NT, 0.01))
    bands, dv, err = io._wct_octave_series(ds, 0.5, 8.0, 0.0)
    assert bands[0, 0] == pytest.approx(2.0) and np.isfinite(dv).all()


def test_octaves_reconstructed_with_rolling_reference(monkeypatch):
    # relative measurements (rolling reference): each octave reconstructed
    ds = _ds(np.full(NT, 0.001), np.full(NT, 0.001))
    p = _params(agg="wmean")
    p.refstack = NS(ref_begin="-10", ref_end="-6")
    p.category_layer.dvv_reconstruct = "Y"
    p.category_layer.dvv_reconstruct_smooth = 0.01
    p.category_layer.dvv_reconstruct_anchor = ""
    monkeypatch.setattr(io, "xr_get_wct_dtt", lambda *a, **k: ds)
    out, dp = io.aggregate_dvv_pairs(
        "/x", ["a"], "a", "wavelet_dtt", ("1D", "1D"), "ZZ", "CC",
        [("A.B.00", "C.D.00")], p)
    assert "reconstructed" in out.attrs["dvv_reference"]
    rec = dp["dvv_oct"].values[0]
    assert np.isfinite(rec).mean() > 0.9
    # same input in both octaves: same reconstruction as the band
    np.testing.assert_allclose(rec[0], dp["dvv"].values[0], atol=1e-6)
    np.testing.assert_allclose(rec[1], dp["dvv"].values[0], atol=1e-6)


def test_pairs_on_different_grids_no_crash(monkeypatch, caplog):
    # stale files from another run: different WCT grids per pair
    ds_a = _ds(np.full(NT, 0.01), np.full(NT, 0.01))
    f2 = np.geomspace(0.5, 8.0, 40)
    ds_b = ds_a.assign_coords(frequency=f2)
    monkeypatch.setattr(io, "xr_get_wct_dtt",
                        lambda r, l, s1, *a, **k: ds_a if s1 == "A.B.00" else ds_b)
    with caplog.at_level(logging.WARNING, logger="msnoise"):
        out, dp = io.aggregate_dvv_pairs(
            "/x", ["a"], "a", "wavelet_dtt", ("1D", "1D"), "ZZ", "CC",
            [("A.B.00", "C.D.00"), ("E.F.00", "G.H.00")], _params())
    assert "dvv_oct" not in dp and dp.sizes["pair"] == 2
    assert "different WCT frequency grids" in caplog.text


def test_no_frequency_message_lists_grid():
    ds = _ds(np.full(NT, 0.01), np.full(NT, 0.01))
    with pytest.raises(ValueError, match="Available: 2.000"):
        io._wct_octave_series(ds, 10.0, 20.0, 0.0)


def test_band_errors_use_all_the_times(monkeypatch):
    """The errors of a pair are steadied (_wct_shared_errors) before the band value."""
    ds = _ds(np.full(NT, 0.01), np.full(NT, 0.01), noise=1.0)
    chi = np.random.default_rng(3).chisquare(2, ds["ERR"].shape) / 2
    ds["ERR"] = ds["ERR"] * np.sqrt(chi)
    out, dp = _run(monkeypatch, ds, agg="wmean")
    raw = io._freq_average_wct(ds, 2, 8, 0.0, "wmean", ns=0.6)[1]
    new = io._freq_average_wct(io._wct_shared_errors(ds), 2, 8, 0.0, "wmean", ns=0.6)[1]
    np.testing.assert_allclose(dp["err"].values[0], 100 * new)
    assert np.std(new) < 0.8 * np.std(raw)
