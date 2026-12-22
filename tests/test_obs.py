"""Ocean-bottom tools: clock errors, orientation, tilt/compliance cleaning.

Synthetics built from first principles (correlations of shifted signals and
plane Rayleigh waves) check the sign conventions end to end.
"""
import itertools

import numpy as np
import pandas as pd
import pytest
from scipy.signal import hilbert

from msnoise.core import clock as ck
from msnoise.core.orientation import pair_orientation, orient_station, resolve_180
from msnoise.core.obs_clean import (clean_vertical, infragravity_cutoff,
                                    coherence_threshold, compliance)


def _fshift(x, d, fs):
    """x(t - d): delay by d seconds (frequency domain, fractional)."""
    X = np.fft.rfft(x)
    f = np.fft.rfftfreq(len(x), 1 / fs)
    return np.fft.irfft(X * np.exp(-2j * np.pi * f * d), len(x))


def _band(x, fs, f1, f2):
    X = np.fft.rfft(x)
    f = np.fft.rfftfreq(len(x), 1 / fs)
    X[(f < f1) | (f > f2)] = 0
    return np.fft.irfft(X, len(x))


def _cc(a, b, maxlag):
    """MSNoise convention: C_ab(tau) = sum_t a(t) b(t + tau)."""
    n = len(a)
    A = np.fft.rfft(a, 2 * n)
    B = np.fft.rfft(b, 2 * n)
    c = np.fft.irfft(np.conj(A) * B)
    return np.r_[c[-maxlag:], c[:maxlag + 1]]


@pytest.fixture(scope="module")
def two_station():
    rng = np.random.default_rng(1)
    fs, n = 5.0, 54000
    T = 20.0
    s1 = _band(rng.standard_normal(n), fs, 0.1, 0.4)
    s2 = _band(rng.standard_normal(n), fs, 0.1, 0.4)
    ui = s1 + s2
    uj = _fshift(s1, T, fs) + _fshift(s2, -T, fs)
    maxlag = int(60 * fs)
    tax = np.arange(-maxlag, maxlag + 1) / fs
    return dict(fs=fs, T=T, s1=s1, s2=s2, ui=ui, uj=uj, maxlag=maxlag, tax=tax)


def test_clock_shift_sign_and_symmetry(two_station):
    """A clock late by d_j moves C_ij by d_j - d_i: symmetry and lapse agree."""
    g = two_station
    di, dj = 0.137, -0.211
    C = _cc(_fshift(g["ui"], di, g["fs"]), _fshift(g["uj"], dj, g["fs"]), g["maxlag"])
    C0 = _cc(g["ui"], g["uj"], g["maxlag"])
    d, e, coh = ck.symmetry_shift(C, g["tax"], g["fs"], 0.1, 0.4, 10, 40, method="phase")
    assert d == pytest.approx(dj - di, abs=0.006)
    d, e, snr = ck.symmetry_shift(C, g["tax"], g["fs"], 0.1, 0.4, 10, 40)
    assert d == pytest.approx(dj - di, abs=0.05)
    clk, dvv, e, coh = ck.lapse_shift(C, C0, g["tax"], g["fs"], 0.1, 0.4, 10, 40)
    assert clk == pytest.approx(dj - di, abs=0.002)
    assert abs(dvv) < 0.002


def test_clock_separates_velocity_change(two_station):
    """A stretch moves the two sides oppositely; a clock shift moves both."""
    g = two_station
    eps = 0.002
    uj2 = _fshift(g["s1"], g["T"] * (1 + eps), g["fs"]) + _fshift(g["s2"], -g["T"] * (1 + eps), g["fs"])
    C2 = _cc(g["ui"], _fshift(uj2, 0.05, g["fs"]), g["maxlag"])
    C0 = _cc(g["ui"], g["uj"], g["maxlag"])
    clk, dvv, e, coh = ck.lapse_shift(C2, C0, g["tax"], g["fs"], 0.1, 0.4, 10, 40)
    assert clk == pytest.approx(0.05, abs=0.003)
    assert dvv == pytest.approx(eps * g["T"], rel=0.1)


def _network_obs(rng, jump=True):
    sta = ["L1", "L2", "O1", "O2", "O3", "O4"]
    drift = {"L1": 0, "L2": 0, "O1": 0.004, "O2": -0.0088, "O3": 0.0002, "O4": 0.0}
    off = {"L1": 0, "L2": 0, "O1": 0.1, "O2": -0.3, "O3": 0.0, "O4": 0.05}
    times = pd.date_range("2012-10-10", "2013-10-30", freq="5D")

    def delta(s, t):
        v = off[s] + drift[s] * (t - times[0]).days
        if jump and s == "O4" and t >= pd.Timestamp("2013-04-01"):
            v += 1.0
        return v
    rows = []
    for t in times:
        for a, b in itertools.combinations(sta, 2):
            for _ in range(4):
                e = 0.02 * rng.uniform(0.5, 2)
                rows.append(dict(time=t, sta1=a, sta2=b,
                                 shift=delta(b, t) - delta(a, t) + rng.normal(0, e), err=e))
    return sta, drift, off, pd.DataFrame(rows)


def test_clock_network_inversion_and_jumps():
    sta, drift, off, obs = _network_obs(np.random.default_rng(0))
    d, s = ck.invert_epochs(obs, sta, reference=["L1", "L2"])
    for k in ["O1", "O2", "O3"]:
        r = ck.fit_drift(d[k], jump_threshold=0.3)
        assert r["drift_s_per_day"] == pytest.approx(drift[k], abs=5e-5)
        assert r["offset_s"] == pytest.approx(off[k], abs=0.01)
        assert r["jumps"] == []
    r = ck.fit_drift(d["O4"], jump_threshold=0.3)
    assert len(r["jumps"]) == 1
    assert r["jumps"][0][1] == pytest.approx(1.0, abs=0.05)
    assert abs(r["jumps"][0][0] - pd.Timestamp("2013-04-01")) <= pd.Timedelta("5D")
    obs2 = obs[~((obs.sta1 == "O4") | (obs.sta2 == "O4"))]
    lin = ck.invert_network(obs2, ["L1", "L2", "O1", "O2", "O3"], reference=["L1", "L2"], nboot=20)
    for k in ["O1", "O2", "O3"]:
        assert lin.loc[k, "drift_s_per_day"] == pytest.approx(drift[k], abs=5e-5)
        assert lin.loc[k, "drift_lo"] <= lin.loc[k, "drift_s_per_day"] <= lin.loc[k, "drift_hi"]


def _rayleigh_field(rng, pos, theta0, left=False, n=32400, fs=2.0, c=3.5, nw=200,
                    prograde=False):
    """Plane retrograde Rayleigh waves from random azimuths (u_z = H[u_prop])."""
    f = np.fft.rfftfreq(n, 1 / fs)
    out = {k: {cc: np.zeros(n) for cc in "Z12"} for k in pos}
    for _ in range(nw):
        psi = rng.uniform(0, 2 * np.pi)
        S = np.fft.rfft(rng.standard_normal(n))
        S[(f < 0.05) | (f > 0.2)] = 0
        for k, (x, y) in pos.items():
            tau = (x * np.sin(psi) + y * np.cos(psi)) / c
            up = np.fft.irfft(S * np.exp(-2j * np.pi * f * tau), n)
            uz = np.imag(hilbert(up)) * (-1 if prograde else 1)
            uE, uN = up * np.sin(psi), up * np.cos(psi)
            th = np.radians(theta0.get(k, 0.0))
            u1 = uN * np.cos(th) + uE * np.sin(th)
            u2 = -uN * np.sin(th) + uE * np.cos(th)
            if left and k == "A":
                u2 = -u2
            out[k]["Z"] += uz
            out[k]["1"] += u1
            out[k]["2"] += u2
    return out


@pytest.mark.parametrize("left", [False, True])
def test_orientation_recovers_azimuth_and_handedness(left):
    rng = np.random.default_rng(3)
    fs, maxlag = 2.0, 300
    tax = np.arange(-maxlag, maxlag + 1) / fs
    partners = {"B": (150., 80.), "C": (-120., 60.), "D": (30., -200.), "E": (-60., -90.)}
    pos = {"A": (0., 0.), **partners}
    u = _rayleigh_field(rng, pos, {"A": 37.0}, left=left)
    rows = []
    for k, (x, y) in partners.items():
        az = np.degrees(np.arctan2(x, y)) % 360
        d = np.hypot(x, y)
        args = (_cc(u["A"]["1"], u[k]["Z"], maxlag), _cc(u["A"]["2"], u[k]["Z"], maxlag),
                _cc(u["A"]["Z"], u[k]["Z"], maxlag), tax, fs, 0.05, 0.2, d)
        r = pair_orientation(*args, azimuth=az)
        rl = pair_orientation(*args, azimuth=az, left_handed=True)
        r["theta_left"], r["rrz_left"] = rl["theta"], rl["rrz"]
        rows.append(r)
    res = orient_station(pd.DataFrame(rows), min_snr=0)
    assert res["handedness"] == ("left" if left else "right")
    err = (res["theta"] - 37.0 + 180) % 360 - 180
    assert abs(err) < 6


def test_clean_vertical_removes_tilt_and_compliance_only():
    rng = np.random.default_rng(5)
    fs, n = 1.0, 86400
    f = np.fft.rfftfreq(n, 1 / fs)

    def red(fc):
        X = np.fft.rfft(rng.standard_normal(n)) / (1 + (f / fc) ** 4)
        return np.fft.irfft(X, n)
    cur = red(0.05)
    h1 = 3 * cur + red(0.05)
    h2 = 0.5 * cur + 3 * red(0.05)
    p = 10 * red(0.015)
    X = np.fft.rfft(rng.standard_normal(n)) / (1 + (f / 0.4) ** 8)
    sig = 0.05 * np.fft.irfft(X, n)
    z = sig + 0.08 * h1 - 0.05 * h2 + np.fft.irfft(np.fft.rfft(0.02 * p) * np.exp(-0.3j), n)
    zc = clean_vertical(z, h1, h2, p, fs=fs, depth_m=4000)

    def bandvar(x, a, b):
        X = np.fft.rfft(x)
        s = (f > a) & (f < b)
        return np.sum(np.abs(X[s]) ** 2)
    for a, b in [(0.002, 0.01), (0.01, 0.05), (0.05, 0.1)]:
        before = bandvar(z - sig, a, b)
        after = bandvar(zc - sig, a, b)
        assert after < before / 15
    # above the correction band nothing changes
    w = np.hanning(n)                       # no wrap-around at the day edges
    hi_c, hi_z = _band(zc * w, fs, 0.15, 0.4), _band(z * w, fs, 0.15, 0.4)
    mid = slice(n // 10, -n // 10)
    assert np.std(hi_c[mid] - hi_z[mid]) < 0.01 * np.std(hi_z[mid])


def test_obs_clean_helpers():
    assert infragravity_cutoff(4000) == pytest.approx(np.sqrt(9.81 / (2 * np.pi * 4000)))
    assert 0 < coherence_threshold(50) < coherence_threshold(5) < 1


def test_compliance_deep_water_limit():
    """A_z = c P gives xi = k c / w^2; for kH >> 1 (k = w^2 / g) xi -> c / g."""
    rng = np.random.default_rng(2)
    fs, n = 1.0, 86400
    p = rng.standard_normal(n)
    a = 1e-4 * p
    f, xi, c2 = compliance(a, p, fs=fs, depth_m=4000)
    sel = (f > 0.015) & (f < 0.03)          # kH = 3.6 .. 14: deep water
    assert np.all(c2[sel] > 0.99)
    assert np.allclose(xi[sel], 1e-4 / 9.81, rtol=0.02)


def test_orientation_prograde_and_resolve_180():
    rng = np.random.default_rng(4)
    fs, maxlag = 2.0, 300
    tax = np.arange(-maxlag, maxlag + 1) / fs
    partners = {"B": (150., 80.), "C": (-120., 60.), "D": (30., -200.)}
    pos = {"A": (0., 0.), **partners}
    u = _rayleigh_field(rng, pos, {"A": 200.0}, prograde=True)
    th, thp = [], []
    for k, (x, y) in partners.items():
        az = np.degrees(np.arctan2(x, y)) % 360
        args = (_cc(u["A"]["1"], u[k]["Z"], maxlag), _cc(u["A"]["2"], u[k]["Z"], maxlag),
                _cc(u["A"]["Z"], u[k]["Z"], maxlag), tax, fs, 0.05, 0.2, np.hypot(x, y))
        th.append(pair_orientation(*args, azimuth=az)["theta"])
        thp.append(pair_orientation(*args, azimuth=az, prograde=True)["theta"])
    for a, b in zip(th, thp):
        assert abs((a - 20.0 + 180) % 360 - 180) < 12     # retrograde assumption: 180° off
        assert abs((b - 200.0 + 180) % 360 - 180) < 12
    assert resolve_180(20.0, 190.0) == pytest.approx(200.0)
    assert resolve_180(20.0, 350.0) == pytest.approx(20.0)


# ---------------------------------------------------------------- audit fixes
def test_symmetry_envelope_with_different_sides():
    """Causal and acausal sides carry different waveforms (dispersed wave
    trains of different shape and phase): the envelope method recovers the
    clock offset where the phase method fails."""
    fs, maxlag = 1.0, 300
    tax = np.arange(-maxlag, maxlag + 1) / fs

    def train(t0, f0, phase, width):
        tt = tax - t0
        return np.exp(-0.5 * (tt / width) ** 2) * np.cos(2 * np.pi * f0 * tt + phase)
    for delta in (0.0, 0.4, -1.0):
        c = train(100.0 + delta, 0.12, 0.3, 10.0) + 0.6 * train(-100.0 + delta, 0.16, 2.1, 14.0)
        d, e, snr = ck.symmetry_shift(c, tax, fs, 0.05, 0.25, 40, 200)
        assert d == pytest.approx(delta, abs=0.1)
        dp = ck.symmetry_shift(c, tax, fs, 0.05, 0.25, 40, 200, method="phase")[0]
        if delta != 0.0:
            assert abs(dp - delta) > 0.2        # phase-slope symmetry is fooled


def test_lag_td_large_shift(two_station):
    g = two_station
    C0 = _cc(g["ui"], g["uj"], g["maxlag"])
    C1 = _fshift(C0, 1.05, g["fs"])
    lag, cc = ck.lag_td(C1, C0, g["fs"], max_lag=3.0)
    assert lag == pytest.approx(1.05, abs=0.05)
    assert cc > 0.95


def test_detect_steps_and_fit_with_known_jumps():
    rng = np.random.default_rng(1)
    t = pd.date_range("2013-01-01", periods=120, freq="1D")
    y = 0.001 * np.arange(120) + rng.normal(0, 0.02, 120)
    y[60:] -= 1.1
    s = pd.Series(y, index=t)
    steps = ck.detect_steps(s, 0.3)
    assert len(steps) == 1
    assert steps[0][0] == t[60]
    assert steps[0][1] == pytest.approx(-1.1 + 0.001 * 0, abs=0.1)
    f = ck.fit_drift(s, jumps=[t[60]])
    assert f["drift_s_per_day"] == pytest.approx(0.001, abs=2e-4)
    assert f["jumps"][0][1] == pytest.approx(-1.1, abs=0.05)


def test_check_references_flags_drifting_reference():
    sta, drift, off, obs = _network_obs(np.random.default_rng(3), jump=False)
    # make L2 drift: a "GPS" reference that is not
    tday = (pd.to_datetime(obs.time) - pd.to_datetime(obs.time).min()).dt.days.values
    obs = obs.copy()
    obs.loc[obs.sta2 == "L2", "shift"] += 0.0006 * tday[obs.sta2 == "L2"]
    obs.loc[obs.sta1 == "L2", "shift"] -= 0.0006 * tday[obs.sta1 == "L2"]
    # a third, good reference: treat O3 (drift 0.0002) as not good either; add L3 = O4 (flat)
    q = ck.check_references(obs, ["L1", "L2", "O4"], sta, max_drift=1e-4)
    assert not q.loc["L2", "ok"]
    assert q.loc["L1", "ok"] and q.loc["O4", "ok"]


def test_default_band_from_depth():
    from msnoise.core.orientation import default_band
    assert default_band(None) == (0.05, 0.15)
    lo, hi = default_band(4500)
    assert hi == pytest.approx(1 / (2.8 * 4.5))
    assert lo <= 0.05 and lo < hi
    assert default_band(1000)[1] == 0.15


def test_orient_station_block_bootstrap_wider():
    rng = np.random.default_rng(0)
    times = pd.date_range("2013-01-01", periods=12, freq="10D")
    rows = []
    for t in times:
        th = 40 + rng.normal(0, 15)          # one value per window, shared by partners
        for _ in range(8):
            rows.append(dict(theta=th + rng.normal(0, 2), rrz=0.8, snr=10.0, time=t))
    df = pd.DataFrame(rows)
    ci_block = orient_station(df, min_snr=0, block=1)["ci95"]
    ci_rows = orient_station(df.drop(columns="time"), min_snr=0)["ci95"]
    assert ci_block > 1.5 * ci_rows


def test_pressure_coherence_healthy_and_dead():
    from msnoise.core.obs_clean import pressure_coherence
    rng = np.random.default_rng(2)
    fs, n = 1.0, 86400
    v = _band(rng.standard_normal(n), fs, 0.08, 0.3)
    p_good = np.gradient(v) + 0.05 * rng.standard_normal(n) * np.std(np.gradient(v))
    c_good, ph = pressure_coherence(v, p_good, fs)
    c_dead, _ = pressure_coherence(v, rng.standard_normal(n), fs)
    assert c_good > 0.8 and abs(abs(ph) - 90) < 15
    assert c_dead < 0.1


def test_clean_vertical_reuses_transfer_functions():
    rng = np.random.default_rng(5)
    fs, n = 1.0, 86400
    f = np.fft.rfftfreq(n, 1 / fs)

    def day():
        cur = np.fft.irfft(np.fft.rfft(rng.standard_normal(n)) / (1 + (f / 0.05) ** 4), n)
        h1, h2 = 3 * cur, 0.5 * cur + rng.standard_normal(n) * 0.1
        sig = 0.05 * np.fft.irfft(np.fft.rfft(rng.standard_normal(n)) / (1 + (f / 0.4) ** 8), n)
        return sig + 0.08 * h1 - 0.05 * h2, h1, h2, sig
    z, h1, h2, sig = day()
    _, info = clean_vertical(z, h1, h2, fs=fs, return_info=True)
    assert info["tilt_deg"] > 0
    z2, h12, h22, sig2 = day()
    zc = clean_vertical(z2, h12, h22, fs=fs, tf=info)
    lo = (f > 0.005) & (f < 0.05)
    before = np.sum(np.abs(np.fft.rfft(z2 - sig2))[lo] ** 2)
    after = np.sum(np.abs(np.fft.rfft(zc - sig2))[lo] ** 2)
    assert after < before / 10


def test_phase_delay_unbiased_on_noisy_stacks():
    # incoherent bins pull a single phase-slope fit towards zero; the
    # iterated (demodulated) fit is not biased
    rng = np.random.default_rng(3)
    fs, n = 1.0, 400
    out1, outk = [], []
    for _ in range(100):
        sig = _band(rng.standard_normal(n), fs, 0.05, 0.3)
        cur = _fshift(sig, 0.5, fs) + 2.0 * _band(rng.standard_normal(n), fs, 0.05, 0.3)
        out1.append(ck.phase_delay(cur, sig, fs, 0.05, 0.3, iterations=1)[0])
        outk.append(ck.phase_delay(cur, sig, fs, 0.05, 0.3)[0])
    assert np.mean(out1) < 0.45            # the bias exists
    assert np.mean(outk) == pytest.approx(0.5, abs=0.03)


def test_detect_steps_ignores_short_excursion():
    rng = np.random.default_rng(2)
    t = pd.date_range("2013-01-01", periods=200, freq="D")
    y = 0.05 * rng.standard_normal(200)
    y[60:66] += 0.4                      # 6-day excursion, not a jump
    y[120:] -= 1.0                       # real jump
    st = ck.detect_steps(pd.Series(y, index=t), 0.3)
    assert len(st) == 1
    assert st[0][0] == t[120] and st[0][1] == pytest.approx(-1.0, abs=0.1)


def test_get_clock_mwcs_from_intercepts():
    import xarray as xr
    from msnoise.results import MSNoiseResult
    t = pd.date_range("2013-01-01", periods=60, freq="5D")
    days = (t - t[0]).days.values
    delta = {"N.A": 0 * days, "N.R": 0 * days, "N.B": 1e-3 * days, "N.C": -5e-4 * days}
    data = {}
    for s1, s2 in itertools.combinations(sorted(delta), 2):
        a = delta[s2] - delta[s1]
        arr = np.c_[0 * a, 0 * a + 1e-4, a, 0 * a + 0.01, 0 * a, 0 * a + 1e-4]
        da = xr.DataArray(arr, dims=["times", "keys"],
                          coords={"times": t, "keys": ["m", "em", "a", "ea", "m0", "em0"]})
        data[(f"{s1}:{s2}", "ZZ", ("10D", "5D"))] = xr.Dataset({"DTT": da})
    r = object.__new__(MSNoiseResult)
    r._present_categories = frozenset({"mwcs_dtt"})
    r.get_mwcs_dtt = lambda mov_stack=None: data
    c = r.get_clock_mwcs(reference=["N.A", "N.R"])
    assert float(c["fit"].loc["N.B", "drift_s_per_day"]) == pytest.approx(1e-3, rel=1e-3)
    assert float(c["fit"].loc["N.C", "drift_s_per_day"]) == pytest.approx(-5e-4, rel=1e-3)


def test_clean_vertical_no_ringing_at_record_edges():
    """Non-periodic records (trend, red noise): the correction must not ring
    at the first and last samples (zero-padded FFT did)."""
    rng = np.random.default_rng(11)
    fs, n = 1.0, 86400
    t = np.arange(n)
    walk = np.cumsum(rng.standard_normal(n))          # red, non-periodic
    h1 = walk + 2000 + 0.01 * t
    h2 = np.cumsum(rng.standard_normal(n)) - 500
    sig = rng.standard_normal(n)
    z = sig + 0.05 * h1 - 0.03 * h2
    zc = clean_vertical(z, h1, h2, None, fs=fs, fmax_tilt=0.1)
    err = zc - zc.mean() - (sig - sig.mean())
    edge = np.abs(np.r_[err[:600], err[-600:]]).max()
    mid = np.abs(err[n // 4: 3 * n // 4]).max()
    assert edge < 3 * mid
    assert abs(zc.mean() - z.mean()) < 0.01 * np.std(z)    # mean of Z kept


def test_compliance_signal_and_fit():
    from msnoise.core.obs_clean import compliance_fit, compliance_signal
    rng = np.random.default_rng(21)
    fs, n = 1.0, 2 * 86400
    f = np.fft.rfftfreq(n, 1 / fs)

    def red(fc, k=4):
        X = np.fft.rfft(rng.standard_normal(n)) / (1 + (f / fc) ** k)
        return np.fft.irfft(X, n)
    cur = red(0.05)
    h1, h2 = 3 * cur + red(0.05), 0.5 * cur + 3 * red(0.05)
    p = 10 * red(0.015)
    comp = np.fft.irfft(np.fft.rfft(0.02 * p) * np.exp(-0.3j), n)    # compliance part
    sig = 0.05 * red(0.4, 8)
    z = sig + 0.08 * h1 - 0.05 * h2 + comp
    cs = compliance_signal(z, h1, h2, p, fs=fs, depth_m=4000)
    band = (f > 0.003) & (f < 0.02)
    E, C = np.fft.rfft(cs - comp), np.fft.rfft(comp)
    assert np.sum(np.abs(E[band]) ** 2) < 0.05 * np.sum(np.abs(C[band]) ** 2)
    with pytest.raises(ValueError):
        compliance_signal(z, h1, h2, None)
    # smooth fit: power law; pressure noise biases the raw estimate low
    # where the coherence is low (both ends of the band)
    ff = np.linspace(0.002, 0.04, 80)
    true = 1e-11 * (ff / 0.01) ** 1.2
    c2 = np.clip(1 - np.abs(np.log(ff / 0.01)) / 3, 0.1, 0.99)
    raw = true * c2 * np.exp(0.03 * rng.standard_normal(ff.size))   # H1 = c2 * H
    raw[c2 >= 0.7] = true[c2 >= 0.7] * np.exp(0.03 * rng.standard_normal((c2 >= 0.7).sum()))
    fit, u = compliance_fit(ff, raw, c2, deg=2, coh_min=0.7, extrapolate=1.0)
    ok = c2 >= 0.7
    assert np.max(np.abs(fit[ok] / true[ok] - 1)) < 0.08
    assert np.all(u[~ok] > u[ok].max())          # extrapolation widens the bounds
    lo_b, hi_b = fit * np.exp(-u), fit * np.exp(u)
    assert np.all((true >= lo_b) & (true <= hi_b))
    assert np.median(np.abs(fit[~ok] / true[~ok] - 1)) < np.median(np.abs(raw[~ok] / true[~ok] - 1))
    # beyond the extrapolation limit: NaN; too few coherent bins
    f2, u2 = compliance_fit(np.r_[1e-4, ff], np.r_[1e-12, raw], np.r_[0.1, c2], extrapolate=0.5)
    assert np.isnan(f2[0]) and np.isnan(u2[0])
    assert np.all(np.isnan(compliance_fit(ff, raw, c2 * 0, on_fail="nan")[0]))
    with pytest.raises(ValueError):
        compliance_fit(ff, raw, c2 * 0)


@pytest.mark.parametrize("n, noise", [(1200, 0.1), (1200, 1.0), (4000, 0.5)])
def test_phase_delay_error_is_the_scatter(n, noise):
    """Neighbouring bins are correlated: the error was 2.5-3.3 times too small."""
    fs = 4.0
    rng = np.random.default_rng(1)
    f = np.fft.rfftfreq(3 * n, 1 / fs)
    band = (f > 0.05) & (f < 0.3)

    def series():
        X = (rng.normal(size=f.size) + 1j * rng.normal(size=f.size)) * band
        x = np.fft.irfft(X, 3 * n)[n:2 * n]
        return x / x.std()
    ref = series()
    out = np.array([ck.phase_delay(ref + noise * series(), ref, fs, 0.05, 0.3)[:2]
                    for _ in range(150)])
    assert 0.75 < np.sqrt(np.mean(out[:, 1] ** 2)) / np.std(out[:, 0]) < 1.35


def test_phase_delay_error_unknown_in_a_narrow_band(caplog):
    """3 frequency bins, all correlated: the error was 2-25 times too small."""
    t = np.arange(-30, 30.25, 0.25)
    x = np.random.default_rng(1).normal(size=(3, t.size))
    d, e, _ = ck.phase_delay(x[0, :80], x[0, :80] + 0.1 * x[1, :80], 4.0, 0.10, 0.15)
    assert np.isfinite(d) and np.isnan(e)
    with caplog.at_level("WARNING", logger="msnoise.clock"):
        out = ck.pair_shifts(x, x.mean(0), t, 4.0, 0.10, 0.15, 5, 25)
    assert out["shift"].notna().all() and "too narrow" in caplog.text
