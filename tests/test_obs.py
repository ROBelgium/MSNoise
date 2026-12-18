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
    d, e, coh = ck.symmetry_shift(C, g["tax"], g["fs"], 0.1, 0.4, 10, 40)
    assert d == pytest.approx(dj - di, abs=0.003)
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
