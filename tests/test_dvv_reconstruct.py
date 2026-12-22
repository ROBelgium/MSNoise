"""dv/v against a rolling reference → reconstructed dv/v series."""
from types import SimpleNamespace as NS

import numpy as np
import pandas as pd
import pytest

from msnoise.core.dvv_reconstruct import (
    moving_stack_operator, n_rows_without_ref, parse_anchor, reconstruct, recursive,
    rolling_ref_operator)
from msnoise.core.workflow import compute_rolling_ref

N = 120
DAY = np.arange(N)
T = np.datetime64("2020-01-01", "ns") + DAY * np.timedelta64(1, "D")


def scenario(name):
    e = np.zeros(N)
    if name == "trend":
        e = 0.004 * DAY
    elif name == "drop":
        e[60:] = -0.3
    elif name == "recovery":
        e[60:] = -0.3 * np.exp(-(DAY[60:] - 60) / 15.0)
    return e


def stack(eps, R):
    return moving_stack_operator(T, T, f"{R}D") @ eps


def measure(x, b, e):
    """Relative measurements as written by the dv/v steps (first rows dropped)."""
    H, _ = rolling_ref_operator(N, b, e)
    lead = n_rows_without_ref(e)
    return T[lead:], (H @ x)[lead:], lead


def rms(a, b):
    return np.sqrt(np.mean((a - a.mean() - (b - b.mean())) ** 2))


@pytest.mark.parametrize("b,e", [(-1, -1), (-5, -1), (-10, -6), (-3, 0)])
def test_operator_matches_compute_rolling_ref(b, e):
    rng = np.random.default_rng(0)
    data = rng.standard_normal((30, 4))
    H, has_ref = rolling_ref_operator(30, b, e)
    ref = compute_rolling_ref(data, b, e)
    ok = np.isfinite(ref).all(1)
    np.testing.assert_array_equal(ok, has_ref)
    np.testing.assert_allclose((H @ data)[ok], (data - ref)[ok], atol=1e-12)
    assert (~ok).sum() == n_rows_without_ref(e)


def test_previous_window_is_cumsum():
    x = scenario("recovery")
    t, m, lead = measure(x, -1, -1)
    r, _ = reconstruct(t, m, np.full(len(m), 1e-3), -1, -1, smooth=1e-6)
    np.testing.assert_allclose(r - r.mean(), np.cumsum(m) - np.cumsum(m).mean(),
                               atol=1e-6)


@pytest.mark.parametrize("scen,R,b,e", [("trend", 5, -5, -1), ("drop", 5, -10, -6),
                                         ("recovery", 5, -10, -5)])
def test_recovers_fixed_reference_series(scen, R, b, e):
    eps_s = stack(scenario(scen), R)
    t, m, lead = measure(eps_s, b, e)
    r, err = reconstruct(t, m, np.full(len(m), 1e-3), b, e)
    assert rms(r, eps_s[lead:]) < 0.002
    # the naive cumsum is wrong when the reference is not the previous window
    assert rms(np.cumsum(m), eps_s[lead:]) > 0.1


@pytest.mark.parametrize("b,e", [(-1, -1), (-2, -1), (-10, -6)])
def test_least_squares_equals_exact_recursion(b, e):
    """Noise-free: the least squares solution is the forward substitution
    x_i = m_i + mean(previous x it was compared with)."""
    eps_s = stack(scenario("recovery"), 5)
    t, m, lead = measure(eps_s, b, e)
    xr_ = recursive(m, b, e)
    r, _ = reconstruct(t, m, np.full(len(m), 1e-3), b, e, smooth=1e-9)
    # the first rows depend on the unmeasured leading rows (set to 0 by the
    # recursion, to the smoothest values by least squares): compare after them
    r, x2 = r[lead:], xr_[lead:]
    np.testing.assert_allclose(r - r.mean(), x2 - x2.mean(), atol=5e-4)
    np.testing.assert_allclose(xr_ - xr_[0], eps_s[lead:] - eps_s[lead], atol=1e-3)


def test_drop_level_is_kept():
    eps_s = stack(scenario("drop"), 5)
    t, m, lead = measure(eps_s, -10, -6)
    assert abs(m[-1]) < 1e-12           # the relative measurement forgot the drop
    r, _ = reconstruct(t, m, np.full(len(m), 1e-3), -10, -6)
    assert r[-1] - r[0] == pytest.approx(-0.3, abs=0.005)


def test_rejected_rows_and_errors():
    rng = np.random.default_rng(3)
    eps_s = stack(scenario("recovery"), 5)
    t, m, lead = measure(eps_s, -10, -6)
    sig = 0.02
    res = []
    for k in range(20):
        mn = m + sig * rng.standard_normal(len(m))
        mn[40:45] = np.nan                       # quality-rejected rows
        r, err = reconstruct(t, mn, np.full(len(m), sig), -10, -6)
        assert np.isnan(r[40:45]).all() and np.isfinite(np.delete(r, range(40, 45))).all()
        keep = np.isfinite(r)
        r, err, truth_ = r[keep], err[keep], eps_s[lead:][keep]
        res.append((r - r.mean()) - (truth_ - truth_.mean()))
        assert np.all(err > 0)
    # posterior errors are of the right size (not calibrated to the anchor
    # convention exactly: allow a factor 2)
    z = np.std(res, axis=0) / err
    assert 0.5 < np.median(z) < 2.0


def test_anchor_period():
    eps_s = stack(scenario("drop"), 5)
    t, m, lead = measure(eps_s, -10, -6)
    anc = parse_anchor("2020-03-15,2020-04-15")
    r, _ = reconstruct(t, m, np.full(len(m), 1e-3), -10, -6, anchor=anc)
    sel = (t >= anc[0]) & (t <= anc[1])
    assert abs(r[sel].mean()) < 1e-6
    assert r[0] == pytest.approx(0.3, abs=0.005)
    assert parse_anchor("") is None
    with pytest.raises(ValueError):
        parse_anchor("2020-01-01")


def test_deconvolve_moving_stack():
    eps = scenario("drop")
    t, m, lead = measure(stack(eps, 5), -10, -6)
    full, _ = reconstruct(t, m, np.full(len(m), 1e-3), -10, -6,
                          smooth=1e-3, mov_stack=("5D", "1D"), deconvolve=True)
    stage1, _ = reconstruct(t, m, np.full(len(m), 1e-3), -10, -6)
    assert rms(full, eps[lead:]) < rms(stage1, eps[lead:])


@pytest.mark.slow
def test_waveform_level_stretching():
    """Moving stacks of stretched waveforms, rolling reference, stretching."""
    from msnoise.s10_stretching import stretch_mat_creation
    rng = np.random.default_rng(5)
    fs, n = 10.0, 801
    t = (np.arange(n) - n // 2) / fs
    from scipy.signal import butter, sosfiltfilt
    ref = sosfiltfilt(butter(4, [0.2, 1.0], "bandpass", fs=fs, output="sos"),
                      rng.standard_normal(n)) * np.exp(-np.abs(t) / 20)
    eps = scenario("recovery")
    daily = np.array([np.interp(t * (1 + x / 100), t, ref) for x in eps])
    S = moving_stack_operator(T, T, "5D") @ daily
    b, e = -10, -6
    R = compute_rolling_ref(S, b, e)
    lag = (np.abs(t) > 5) & (np.abs(t) < 35)
    m = np.full(N, np.nan)
    for i in range(N):
        if not np.isfinite(R[i]).all():
            continue
        mat, d = stretch_mat_creation(R[i], 0.01, 400)
        c = S[i, lag] - S[i, lag].mean()
        mm = mat[:, lag] - mat[:, lag].mean(1, keepdims=True)
        cc = mm @ c / np.linalg.norm(mm, axis=1) / np.linalg.norm(c)
        m[i] = (d[np.argmax(cc)] - 1) * 100
    lead = n_rows_without_ref(e)
    r, _ = reconstruct(T[lead:], m[lead:], np.full(N - lead, 0.005), b, e)
    eps_s = moving_stack_operator(T, T, "5D") @ eps
    assert rms(r, eps_s[lead:]) < 0.02          # 0.3 % step


# ── aggregation step ───────────────────────────────────────────────────

def _params(reconstruct_="Y", ref_begin="-10", ref_end="-6", anchor=""):
    return NS(refstack=NS(ref_begin=ref_begin, ref_end=ref_end),
              category_layer=NS(
                  dvv_quality_min=0.0, dvv_weighted_mean="Y", dvv_trimmed_mean="N",
                  dvv_trim_limit=3.0, dvv_output_percent="Y", dvv_percentiles="",
                  dvv_reconstruct=reconstruct_, dvv_reconstruct_smooth=0.01,
                  dvv_reconstruct_anchor=anchor))


def _patch(monkeypatch, delta):
    import xarray as xr
    import msnoise.core.io as io
    lead = len(T) - len(delta)

    def str_ds(*a, **k):
        v = np.stack([1 + delta, np.full(len(delta), 0.9),
                      np.full(len(delta), 1e-5)], axis=1)
        return xr.Dataset({"STR": (("times", "keys"), v)},
                          coords={"times": T[lead:], "keys": ["Delta", "Coeff", "Error"]})
    monkeypatch.setattr(io, "_xr_get_stretching", str_ds)


def test_aggregate_reconstructs_rolling(monkeypatch):
    import msnoise.core.io as io
    eps_s = stack(scenario("drop"), 5) / 100            # fraction
    t, m, lead = measure(eps_s, -10, -6)
    _patch(monkeypatch, m)
    ds, dp = io.aggregate_dvv_pairs(
        "/x", ["a"], "a", "stretching", ("5D", "1D"), "ZZ", "CC",
        [("A.B.00", "C.D.00")], _params())
    assert "reconstructed" in ds.attrs["dvv_reference"]
    assert float(ds["mean"][-1] - ds["mean"][0]) == pytest.approx(-0.3, abs=0.01)
    np.testing.assert_allclose(dp["dvv_relative"].values[0], m * 100, atol=1e-12)

    ds, dp = io.aggregate_dvv_pairs(
        "/x", ["a"], "a", "stretching", ("5D", "1D"), "ZZ", "CC",
        [("A.B.00", "C.D.00")], _params(reconstruct_="N"))
    assert "not reconstructed" in ds.attrs["dvv_reference"]
    assert "dvv_relative" not in dp
    np.testing.assert_allclose(ds["mean"].values, m * 100, atol=1e-12)


def test_aggregate_fixed_reference_untouched(monkeypatch):
    import msnoise.core.io as io
    _patch(monkeypatch, np.full(N, 0.002))
    ds, dp = io.aggregate_dvv_pairs(
        "/x", ["a"], "a", "stretching", ("1D", "1D"), "ZZ", "CC",
        [("A.B.00", "C.D.00")], _params(ref_begin="2020-01-01", ref_end="2020-02-01"))
    assert ds.attrs["time_label"] == dp.attrs["time_label"] == "window_end"
    assert ds.attrs["dvv_reference"].startswith("fixed")
    np.testing.assert_allclose(ds["mean"].values, 0.2)
    assert np.isnan(ds["std"].values).all()        # one pair: no std


# ── checks ─────────────────────────────────────────────────────────────

def test_check_warns_without_reconstruction():
    from msnoise.core.checks import _rule_dvv_reconstruct
    p = NS(_layers={"refstack": NS(ref_begin="-5", ref_end="-1"),
                    "stretching_dvv": NS(dvv_reconstruct="N", dvv_reconstruct_anchor="")})
    codes = [i.code for i in _rule_dvv_reconstruct(p, ["stretching_dvv_1"], {})]
    assert codes == ["stretching_dvv.reconstruct"]
    p._layers["stretching_dvv"] = NS(dvv_reconstruct="Y", dvv_reconstruct_anchor="2020-02-01,2020-01-01")
    codes = [i.code for i in _rule_dvv_reconstruct(p, ["stretching_dvv_1"], {})]
    assert codes == ["stretching_dvv.reconstruct_anchor"]
    p._layers["refstack"] = NS(ref_begin="2020-01-01", ref_end="2020-02-01")
    assert _rule_dvv_reconstruct(p, ["stretching_dvv_1"], {}) == []


def test_rolling_ref_time_span():
    """Time-span rolling reference: same as windows on a regular grid,
    and a gap leaves fewer rows, never older ones."""
    import xarray as xr
    from msnoise.core.workflow import compute_rolling_ref, rolling_ref_rows
    t = pd.date_range("2020-01-01", periods=12, freq="1D")
    a = np.random.default_rng(0).normal(size=(12, 4))
    d = xr.DataArray(a, dims=("times", "taxis"), coords={"times": t})
    np.testing.assert_allclose(compute_rolling_ref(d, "-5D", "-2D"),
                               compute_rolling_ref(d, -5, -2))
    assert rolling_ref_rows("-5D", "-2D", "1D") == (-5, -2)
    assert rolling_ref_rows("-36h", "0", "12h") == (-3, -1)
    assert rolling_ref_rows(-4, 0, "1D") == (-4, -1)
    g = d.isel(times=[0, 1, 2, 6, 7])                # days 3-5 missing
    r = compute_rolling_ref(g, "-2D", "-1D")
    assert np.isnan(r[3]).all()                      # day 6: days 4-5 empty
    np.testing.assert_allclose(r[4], a[6])           # day 7: day 6 only
    r_rows = compute_rolling_ref(g, -2, -1)
    np.testing.assert_allclose(r_rows[3], a[1:3].mean(0))   # reaches across


def test_rolling_ref_parse_errors():
    from msnoise.core.workflow import parse_rolling_ref
    for b, e in [(-2, "-1D"), ("-1D", "-2D"), ("5D", "6D"), ("x", "-1")]:
        with pytest.raises(ValueError):
            parse_rolling_ref(b, e)


def test_reconstruct_time_span_gap():
    """Spans: the reconstruction uses the same time windows as the
    measurement; a short gap is bridged exactly."""
    days = pd.date_range("2020-01-01", periods=120, freq="D")
    keep = np.ones(120, bool)
    keep[30:32] = False                                  # 2-day gap < 5 days
    t = days[keep]
    x = np.where(t >= days[31], -0.1, 0.0) + 0.02 * np.sin(np.arange(len(t)) / 9)
    ref = compute_rolling_ref(x[:, None], "-5D", "-1D", times=t.values)[:, 0]
    m = x - ref
    ok = np.isfinite(m)
    xr, _ = reconstruct(t.values[ok], m[ok], np.full(ok.sum(), 0.001), "-5D", "-1D",
                        mov_stack=("1D", "1D"), smooth=1e-6)
    tr = x[ok] - x[ok].mean()
    assert np.nanmax(np.abs(xr - tr)) < 0.01 * 0.1


def test_anchor_end_day_included():
    from msnoise.core.dvv_reconstruct import parse_anchor
    a0, a1 = parse_anchor("2020-03-15,2020-04-15")
    assert a1 > np.datetime64("2020-04-15T18:00", "ns")
    assert a1 < np.datetime64("2020-04-16", "ns")


def test_no_errors_gives_nan_errors():
    t = np.arange(np.datetime64("2020-01-01"), np.datetime64("2020-03-01")).astype("datetime64[ns]")
    m = np.random.default_rng(0).normal(0, 0.01, t.size)
    x, xe = reconstruct(t, m, np.full(t.size, np.nan), -5, -1)
    assert np.isfinite(x[np.isfinite(m)][10:]).all()
    assert np.isnan(xe).all()


def test_network_common_anchor(monkeypatch):
    """Two pairs with the same dv/v, the second measured only from day 30:
    with the common anchor period their series agree (no constant offset)."""
    import xarray as xr
    import msnoise.core.io as io
    eps_s = stack(scenario("drop"), 5) / 100
    t, m, lead = measure(eps_s, -10, -6)

    def str_ds(root, lin, s1, s2, comp, ms):
        mm = m.copy()
        if s1.startswith("E"):
            mm[:30] = np.nan
        v = np.stack([1 + mm, np.full(len(mm), 0.9), np.full(len(mm), 1e-5)], axis=1)
        return xr.Dataset({"STR": (("times", "keys"), v)},
                          coords={"times": T[lead:], "keys": ["Delta", "Coeff", "Error"]})
    monkeypatch.setattr(io, "_xr_get_stretching", str_ds)
    ds, dp = io.aggregate_dvv_pairs(
        "/x", ["a"], "a", "stretching", ("5D", "1D"), "ZZ", "CC",
        [("A.B.00", "C.D.00"), ("E.F.00", "G.H.00")], _params())
    d = dp["dvv"].values
    both = np.isfinite(d).all(0)
    assert both.sum() > 20
    assert np.abs(d[0, both] - d[1, both]).max() < 0.01        # percent
    assert "mean_err" in ds and "weighted_mean_err" in ds


def test_smooth_must_be_positive():
    t, mm, _ = measure(scenario("drop"), -5, -1)
    for bad in (0.0, -1.0, np.nan):
        with pytest.raises(ValueError, match="dvv_reconstruct_smooth"):
            reconstruct(t, mm, np.full(len(mm), 0.01), -5, -1, smooth=bad)
    mm = mm.copy()
    mm[[10, 40, 70]] = np.nan                                  # missing rows: fine with λ > 0
    x, _ = reconstruct(t, mm, np.full(len(mm), 0.01), -5, -1, smooth=1e-8)
    ok = np.isfinite(mm)
    assert rms(x[ok], scenario("drop")[-len(mm):][ok]) < 1e-3


@pytest.mark.parametrize("b,e", [(-5, -1), (-10, -6), (-20, -10)])
def test_robust_ignores_outlier_steps(b, e):
    """A few wild measurements (cycle skips) shift every later value of the
    least-squares solution; they are left out when each row
    is compared with several earlier rows (redundant measurements)."""
    rng = np.random.default_rng(5)
    eps_s = stack(scenario("recovery"), 5)
    t, m, lead = measure(eps_s, b, e)
    m = m + rng.normal(0, 0.005, len(m))
    bad = rng.choice(np.arange(10, len(m) - 10), 6, replace=False)
    m[bad] += rng.choice([-1, 1], 6) * 2.0
    err = np.full(len(m), 0.005)
    truth = eps_s[lead:] - eps_s[lead:].mean()
    plain, _ = reconstruct(t, m, err, b, e, robust=False)
    rob, _ = reconstruct(t, m, err, b, e)
    assert rms(rob - rob.mean(), truth) < 0.1
    assert rms(plain - plain.mean(), truth) > 3 * rms(rob - rob.mean(), truth)


def test_robust_previous_window_not_worse():
    """Reference = the previous window: one measurement per link, an outlier
    looks like a step, and is kept as one."""
    rng = np.random.default_rng(5)
    eps_s = stack(scenario("recovery"), 5)
    t, m, lead = measure(eps_s, -1, -1)
    m = m + rng.normal(0, 0.005, len(m))
    m[[20, 60]] += 2.0
    err = np.full(len(m), 0.005)
    truth = eps_s[lead:] - eps_s[lead:].mean()
    plain, _ = reconstruct(t, m, err, -1, -1, robust=False)
    rob, _ = reconstruct(t, m, err, -1, -1)
    assert rms(rob - rob.mean(), truth) <= 1.01 * rms(plain - plain.mean(), truth)


def test_robust_is_neutral_on_clean_data():
    eps_s = stack(scenario("trend"), 5)
    t, m, lead = measure(eps_s, -5, -1)
    err = np.full(len(m), 1e-3)
    a, _ = reconstruct(t, m, err, -5, -1, robust=False)
    r, _ = reconstruct(t, m, err, -5, -1)
    np.testing.assert_allclose(a, r, atol=1e-4)


def test_row_window_gap_warns(caplog):
    eps_s = stack(scenario("trend"), 5)
    t, m, lead = measure(eps_s, -3, -1)
    m = m.copy()
    m[40:50] = np.nan
    with caplog.at_level("WARNING", logger="msnoise.dvv_reconstruct"):
        reconstruct(t, m, np.full(len(m), 1e-3), -3, -1)
    assert "not measured against each other" in caplog.text


def test_long_gap_not_extrapolated():
    """A gap longer than the rolling reference breaks the chain. The levels
    across it were set by the curvature penalty alone, which extrapolates the
    slope before the gap (here 3x the true change); they are now linked by
    'no change since the last row', with the median error."""
    days = pd.date_range("2020-01-01", periods=200, freq="D")
    i = np.arange(200)
    truth = np.where(i < 100, 0.0005 * i, 0.05)
    keep = (i < 100) | (i >= 140)
    t, x = days[keep], truth[keep]
    ref = compute_rolling_ref(x[:, None], "-10D", "-1D", times=t.values)[:, 0]
    m = x - ref
    ok = np.isfinite(m)
    tt = t[ok]
    xr, _ = reconstruct(tt.values, m[ok], np.full(ok.sum(), 1e-3), "-10D", "-1D",
                        mov_stack=("1D", "1D"))
    step = (np.nanmean(xr[tt >= days[150]])
            - np.nanmean(xr[(tt >= days[80]) & (tt < days[100])]))
    true_step = 0.05 - np.mean(0.0005 * np.arange(80, 100))
    assert step == pytest.approx(true_step, abs=0.002)


@pytest.mark.parametrize("b,e", [(-1, -1), (-3, -1), (-10, -6), (-30, -6)])
@pytest.mark.parametrize("ratio", [20, 300])
def test_real_step_is_kept_on_its_day(b, e, ratio):
    """An earthquake step far above the errors (300 sigma: -1 % at 2-8 Hz) was
    rejected as outliers: 0 % left with -1/-1, 30 % the day before with -10/-6."""
    truth = np.where(DAY >= 60, -1.0, 0.0)
    noise = np.random.default_rng(1).normal(0, 1 / ratio, N)
    t, m, lead = measure(truth + noise, b, e)
    x, err = reconstruct(t, m, np.full(len(m), 1.4 / ratio), b, e, mov_stack=("1D", "1D"))
    x = x - x[DAY[lead:] < 55].mean()
    tol = 4 / ratio
    assert x[60 - lead:].mean() == pytest.approx(-1, abs=tol)
    assert x[59 - lead] == pytest.approx(0, abs=tol) and x[60 - lead] == pytest.approx(-1, abs=tol)


@pytest.mark.parametrize("apart", [1, 2, 3])
def test_step_and_two_bad_measurements_together(apart):
    truth = np.where(DAY >= 60, -0.3, 0.0)
    t, m, lead = measure(truth + np.random.default_rng(2).normal(0, 0.003, N), -10, -6)
    m = m.copy()
    m[[85, 85 + apart]] += 2.0
    x, _ = reconstruct(t, m, np.full(len(m), 0.0033), -10, -6)
    assert rms(x, truth[lead:]) < 0.01


@pytest.mark.parametrize("b,e", [(-1, -1), (-5, -1), (-10, -6)])
@pytest.mark.parametrize("W", [1, 5])
def test_errors_do_not_grow_with_the_series(b, e, W):
    """The noise of a stack is in its measurement and in later references:
    taken as independent, the errors were 5 times too large after 90 days."""
    H, _ = rolling_ref_operator(N, b, e)
    K = moving_stack_operator(T, T, f"{W}D")
    lead = n_rows_without_ref(e)
    sig = 0.01 * np.sqrt(np.sum((H @ K) ** 2, axis=1))[lead:]
    rng, xs = np.random.default_rng(4), []
    for _ in range(60):
        t, m, _ = measure(K @ rng.normal(0, 0.01, N), b, e)
        x, err = reconstruct(t, m, sig, b, e, mov_stack=(f"{W}D", "1D"))
        xs.append(x)
    ratio = np.sqrt(np.mean(err[10:] ** 2)) / np.sqrt(np.mean(np.array(xs)[:, 10:] ** 2))
    assert 0.85 < ratio < 1.25
    assert err[-1] < 2 * np.median(err)


def test_deconvolve_keeps_a_real_step(caplog):
    m_true = scenario("drop")
    t, m, lead = measure(stack(m_true, 5), -10, -6)
    with caplog.at_level("WARNING", logger="msnoise.dvv_reconstruct"):
        x, _ = reconstruct(t, m, np.full(len(m), 1e-3), -10, -6, mov_stack=("5D", "1D"),
                           deconvolve=True)
    assert "left out" not in caplog.text
    assert rms(x, m_true[lead:]) < 0.02
