"""robust_trend: recoveries (exp, log) and slope changes."""
import warnings

import numpy as np
import pandas as pd
import pytest

from msnoise.core.tsa import _rec_basis, robust_trend

T = pd.date_range("2012-01-01", "2016-12-31", freq="1D")
TD = np.arange(len(T), dtype=float)
EV = pd.Timestamp("2013-06-01")
T0 = (EV - T[0]).days


def _ar1(phi, sd, seed):
    rng = np.random.default_rng(seed)
    z = rng.normal(0, sd, len(T))
    e = np.zeros(len(T))
    for i in range(1, len(T)):
        e[i] = phi * e[i - 1] + z[i]
    return e


def _series(tau=150, phi=0.5, seed=0):
    y = (1e-4 * TD + 0.1 * np.sin(2 * np.pi * TD / 365.25)
         + np.where(TD >= T0, -0.3 - 0.3 * np.exp(-(TD - T0) / tau), 0) + _ar1(phi, 0.02, seed))
    return pd.Series(y, index=T)


def test_basis_shapes():
    x = _rec_basis(TD, 100, "exp", 50)
    assert x[99] == 0 and x[100] == 1 and x[150] == pytest.approx(np.exp(-1))
    g = _rec_basis(TD, 100, "log", (1.0, 1000.0))
    assert g[99] == 0 and g[100] == pytest.approx(1, abs=1e-3)
    assert np.all(np.diff(g[100:]) < 0) and g[-1] > 0


def test_exp_recovery_found():
    r = robust_trend(_series(), steps=[EV], recoveries=[(EV, "exp")])
    rec = r["recoveries"].iloc[0]
    assert rec["kind"] == "exp" and not rec["at_edge"]
    assert rec["tau_lo"] < 150 < rec["tau_hi"]
    c = r["coef"]
    assert c.loc[f"recovery {EV.date()}", "estimate"] == pytest.approx(-0.3, abs=0.05)
    assert c.loc[f"step {EV.date()}", "estimate"] == pytest.approx(-0.3, abs=0.05)
    f = r["fit"]
    assert np.allclose(f["trend"] + f["seasonal"] + f["steps"] + f["recoveries"], f["fitted"])


def test_fixed_tau_no_search():
    r = robust_trend(_series(), steps=[EV], recoveries=[(EV, "exp", 150)])
    rec = r["recoveries"].iloc[0]
    assert rec["tau"] == 150 and np.isnan(rec["tau_lo"])


def test_no_recovery_unchanged():
    s = _series()
    r = robust_trend(s, steps=[EV])
    assert r["recoveries"].empty and (r["fit"]["recoveries"] == 0).all()


def test_slope_change():
    y = 1e-4 * TD + np.where(TD >= T0, -4e-4 * (TD - T0), 0) + _ar1(0.5, 0.02, 1)
    r = robust_trend(pd.Series(y, index=T), harmonics=(), slope_changes=[EV])
    est = r["coef"].loc[f"slope change {EV.date()}"]
    assert est["ci_lo"] < -4e-4 < est["ci_hi"]
    assert r["slope_per_day"] == pytest.approx(1e-4, abs=3e-5)


def test_warnings_edge_and_log_tail():
    s = _series()
    with pytest.warns(UserWarning, match="τmax"):
        robust_trend(s, steps=[EV], recoveries=[(EV, "log", (1, 5000))])
    flat = pd.Series(_ar1(0.5, 0.02, 2), index=T)        # no recovery at all
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        r = robust_trend(flat, steps=[EV], recoveries=[(EV, "exp")])
    rec = r["recoveries"].iloc[0]
    assert rec["at_edge"] or np.isnan(rec["tau_lo"]) or np.isnan(rec["tau_hi"])
    assert rec["at_edge"] == any("edge" in str(x.message) for x in w)


def test_errors():
    s = _series()
    with pytest.raises(ValueError, match="kind"):
        robust_trend(s, recoveries=[(EV, "power")])
    with pytest.raises(ValueError, match="τ"):
        robust_trend(s, recoveries=[(EV, "exp", -1)])
    with pytest.raises(ValueError, match="τmax"):
        robust_trend(s, recoveries=[(EV, "log", (10, 5))])
    with pytest.raises(ValueError, match="identifiable"):
        robust_trend(s, recoveries=["2030-01-01"])


def test_drop_identified():
    r = robust_trend(_series(), steps=[EV], recoveries=[(EV, "exp")])
    rec = r["recoveries"].iloc[0]
    assert rec["drop"] == pytest.approx(-0.6, abs=0.05)
    assert rec["drop_lo"] < -0.6 < rec["drop_hi"]
    # long τ: step and amplitude trade off, the drop stays narrow
    y = _series(tau=3000)
    r = robust_trend(y, steps=[EV], recoveries=[(EV, "exp")])
    rec = r["recoveries"].iloc[0]
    c = r["coef"].loc[f"step {EV.date()}"]
    assert rec["drop_hi"] - rec["drop_lo"] < 0.5 * (c["ci_hi_tau"] - c["ci_lo_tau"])
    no_step = robust_trend(_series(), recoveries=[(EV, "exp", 150)])["recoveries"]
    assert np.isnan(no_step["drop"].iloc[0])                # no step at the event


def test_tau_bounds_and_unidentified():
    s = _series()
    with pytest.warns(UserWarning, match="below 30 samples"):
        r = robust_trend(s, steps=[EV], recoveries=[(EV, "exp")], tau_bounds=("10D", 1000))
    rec = r["recoveries"].iloc[0]
    assert rec["identified"] and 10 <= rec["tau"] <= 1000
    sens = r["tau_sensitivity"]
    assert len(sens) == 5 and np.isclose(sens.index.get_level_values("tau")[0], 10)
    assert np.allclose(sens["drop"], sens["step"] + sens["amplitude"])
    with pytest.raises(ValueError, match="tau_bounds"):
        robust_trend(s, recoveries=[(EV, "exp")], tau_bounds=(100, 10))
    flat = pd.Series(_ar1(0.9, 0.05, 3), index=T)             # nothing to find
    with pytest.warns(UserWarning, match="not identified"):
        r = robust_trend(flat, steps=[EV], recoveries=[(EV, "exp")])
    c = r["coef"]
    assert not r["recoveries"]["identified"].iloc[0]
    # union over the open τ set (was: conditional on τ, coverage 63–86 %)
    assert (c["ci_lo_tau"] <= c["ci_lo"] + 1e-12).all() and (c["ci_hi_tau"] >= c["ci_hi"] - 1e-12).all()
    assert r["ci95"] == tuple(c.loc["slope_per_day", ["ci_lo_tau", "ci_hi_tau"]])
    assert np.isnan(r["se"]) and r["se_cond"] > 0 and r["p"] == c.loc["slope_per_day", "p_tau"]


def test_harmonics_amplitude_and_peak():
    t = pd.date_range("2012-01-01", "2016-12-31", freq="1D")
    td = np.arange(len(t), dtype=float)
    peak_doy = 200                                           # mid-July
    y = 0.1 * np.cos(2 * np.pi * (t.dayofyear.values - peak_doy) / 365.25) + _ar1(0.5, 0.02, 4)[:len(t)]
    r = robust_trend(pd.Series(y, index=t), harmonics=("365.25D",))
    h = r["harmonics"].loc["365.25D"]
    assert h["amp_lo"] < 0.1 < h["amp_hi"]
    assert abs(h["peak_day_of_year"] - peak_doy) <= 4
    assert h["peak_days_se"] < 5


def test_harmonics_wald_and_intervals():
    """Zero-amplitude Wald test and noncentral-χ² amplitude interval: the
    delta method gave amp_lo > 0 in 14 % of seasonless series."""
    import warnings as _w
    rng = np.random.default_rng(40)
    t = pd.date_range("2020-01-01", periods=3 * 365, freq="1D")
    tt = np.arange(len(t))
    se = 0.1 * np.sqrt(2 / len(t))
    rej = cov = 0
    with _w.catch_warnings():
        _w.simplefilter("ignore")
        for _ in range(80):
            h = robust_trend(pd.Series(0.1 * rng.standard_normal(len(t)), index=t))[
                "harmonics"].iloc[0]
            rej += h["p"] < 0.05
            cov += h["amp_lo"] <= 0 <= h["amp_hi"]
            assert h["amp_lo"] >= 0
        y = 0.1 * rng.standard_normal(len(t)) + 10 * se * np.cos(2 * np.pi * tt / 365.25 - 0.7)
        r = robust_trend(pd.Series(y, index=t))
    assert rej <= 9 and cov >= 72
    h = r["harmonics"].iloc[0]
    assert h["p"] < 1e-10 and h["amp_lo"] < 10 * se < h["amp_hi"]
    assert h["phase_lo_deg"] < np.degrees(0.7) < h["phase_hi_deg"]
    # high SNR: close to the delta method (half width ≈ q · se)
    assert (h["amp_hi"] - h["amp_lo"]) / 2 == pytest.approx(1.96 * se, rel=0.15)


def test_recovery_presence_test():
    """p_present (sup-score, Davies bound): the amplitude p with τ searched
    called a recovery in 31 % of series without one."""
    rng = np.random.default_rng(41)
    t = pd.date_range("2012-01-01", periods=3 * 365, freq="1D")
    td = np.arange(len(t))
    ev = t[273]
    fp = 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for _ in range(12):
            y = 0.1 * rng.standard_normal(len(t)) - 0.3 * (td >= 273)
            r = robust_trend(pd.Series(y, index=t), steps=[ev], recoveries=[(ev, "exp")])
            fp += r["recoveries"]["p_present"].iloc[0] < 0.05
        y = (0.1 * rng.standard_normal(len(t)) - 0.3 * (td >= 273)
             - 0.3 * np.exp(-(td - 273) / 100) * (td >= 273))
        r = robust_trend(pd.Series(y, index=t), steps=[ev], recoveries=[(ev, "exp")])
    assert fp <= 2
    assert r["recoveries"]["p_present"].iloc[0] < 1e-3


def test_two_events_on_one_date_have_their_own_drop():
    t = pd.date_range("2020-01-01", periods=24 * 60, freq="1h")
    e1, e2 = pd.Timestamp("2020-01-20 02:00"), pd.Timestamp("2020-01-20 20:00")
    y = pd.Series(np.random.default_rng(0).normal(0, 0.05, len(t)), index=t)
    for e, step, amp in ((e1, -1.0, -1.0), (e2, -2.0, -0.5)):
        dt = (t - e) / pd.Timedelta("1D")
        y += np.where(dt >= 0, step + amp * np.exp(-np.maximum(dt, 0) / 3), 0)
    r = robust_trend(y, freq="1h", harmonics=(), steps=[e1, e2],
                         recoveries=[(e1, "exp", 3.0), (e2, "exp", 3.0)])
    assert np.allclose(r["recoveries"]["drop"], [-2.0, -2.5], atol=0.1)
    assert r["recoveries"].index.is_unique
