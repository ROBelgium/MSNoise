"""Horizontal sensor orientation from noise cross-correlations (Zha et al. 2013).

For a station A with unoriented horizontals 1, 2 (channel 2 assumed 90°
clockwise from channel 1, seen from above) and a partner B, the Rayleigh
waves in the correlations of A's horizontals with B's vertical are tied to
the vertical-vertical correlation by a quarter-period phase shift.

Convention (MSNoise): ``C_AB(tau) = sum_t A(t) B(t + tau)``; positive lags hold
waves travelling from A to B.  With R the horizontal direction at A that
points towards B (azimuth :math:`\\varphi`), and retrograde Rayleigh motion
(:math:`u_z = \\mathcal{H}[u_{prop}]`, with :math:`\\mathcal{H}` the Hilbert
transform, :math:`\\mathcal{H}[\\cos] = \\sin`):

- waves A→B (causal): :math:`C_{RZ} = +\\mathcal{H}[C_{ZZ}]`
- waves B→A (acausal): :math:`C_{RZ} = -\\mathcal{H}[C_{ZZ}]`

(using :math:`C_{\\mathcal{H}a,b} = -\\mathcal{H}[C_{ab}]`).  So the target is
:math:`G(\\tau) = \\mathrm{sgn}(\\tau)\\,\\mathcal{H}[C_{ZZ}](\\tau)`.  With
:math:`\\theta` the azimuth of channel 1,
:math:`C_{RZ}(\\theta) = \\cos(\\varphi-\\theta) C_{1Z} + \\sin(\\varphi-\\theta) C_{2Z}`
and the maximum of :math:`\\langle C_{RZ}, G\\rangle` is reached for
:math:`\\varphi - \\theta = \\operatorname{atan2}(\\langle C_{2Z},G\\rangle, \\langle C_{1Z},G\\rangle)`
(closed form; no grid search needed).

Quality: :math:`R_{RZ}`, the normalised correlation of :math:`C_{RZ}` with
:math:`G` at the optimum (Zha et al. keep :math:`R_{RZ} > 0.5`), and the
transverse/radial energy ratio.  A reversed channel 2 (left-handed sensor)
gives the same :math:`R_{RZ}` per pair but inconsistent azimuths across
partners; :func:`orient_station` tests both and reports the more consistent.
A reversed vertical turns the answer by 180° and cannot be seen from noise
alone.
"""

import numpy as np
from scipy.signal import hilbert

__all__ = ["pair_orientation", "orient_station", "sign_target", "resolve_180",
           "default_band"]


def _band(x, fs, fmin, fmax):
    X = np.fft.rfft(x)
    f = np.fft.rfftfreq(len(x), 1.0 / fs)
    X[(f < fmin) | (f > fmax)] = 0
    return np.fft.irfft(X, len(x))


def sign_target(czz, taxis):
    """:math:`G(\\tau) = \\mathrm{sgn}(\\tau)\\,\\mathcal{H}[C_{ZZ}](\\tau)`."""
    return np.sign(np.asarray(taxis)) * np.imag(hilbert(np.asarray(czz, float)))


def pair_orientation(c1z, c2z, czz, taxis, fs, fmin, fmax, dist_km,
                     vmin=2.5, vmax=5.0, azimuth=0.0, left_handed=False,
                     prograde=False):
    """Orientation of A's channel 1 from one partner B.

    :param c1z, c2z, czz: correlations ``C(A1, BZ)``, ``C(A2, BZ)``,
        ``C(AZ, BZ)`` on lags *taxis* (A first).
    :param dist_km: A–B distance; the window keeps group velocities in
        [vmin, vmax] km/s on both sides.
    :param azimuth: azimuth from A to B (degrees, clockwise from North).
    :param prograde: the particle motion is prograde in the band: the
        target changes sign, i.e. the answer turns by 180°.  On the deep
        seafloor the fundamental mode is prograde at periods below about
        2.3 s per km of water (water-coupled mode, group velocity
        1.0–1.4 km/s), even without sediments; see :func:`default_band`.
    :returns: dict ``theta`` (azimuth of channel 1, degrees in [0, 360)),
        ``rrz``, ``t_over_r``, ``snr``.
    """
    taxis = np.asarray(taxis, float)
    x = _band(np.asarray(c1z, float), fs, fmin, fmax)
    y = _band(np.asarray(c2z, float), fs, fmin, fmax)
    z = _band(np.asarray(czz, float), fs, fmin, fmax)
    if left_handed:
        y = -y
    g = sign_target(z, taxis)
    if prograde:
        g = -g
    tmin, tmax = dist_km / vmax, dist_km / vmin
    win = (np.abs(taxis) >= tmin) & (np.abs(taxis) <= tmax)
    if win.sum() < 3:
        return {"theta": np.nan, "rrz": np.nan, "t_over_r": np.nan, "snr": np.nan}
    xg, yg = np.dot(x[win], g[win]), np.dot(y[win], g[win])
    alpha = np.arctan2(yg, xg)
    r = np.cos(alpha) * x + np.sin(alpha) * y
    t = -np.sin(alpha) * x + np.cos(alpha) * y
    rrz = np.dot(r[win], g[win]) / np.sqrt(np.dot(r[win], r[win]) * np.dot(g[win], g[win]) + 1e-300)
    tr = np.sqrt(np.sum(t[win] ** 2) / max(np.sum(r[win] ** 2), 1e-300))
    noise = ~win & (np.abs(taxis) > tmax * 1.2)
    snr = (np.max(np.abs(z[win])) / np.std(z[noise])) if noise.sum() > 10 else np.nan
    theta = (azimuth - np.degrees(alpha)) % 360.0
    return {"theta": float(theta), "rrz": float(rrz), "t_over_r": float(tr), "snr": float(snr)}


def _circ_mean_deg(a, w=None):
    a = np.radians(np.asarray(a, float))
    w = np.ones_like(a) if w is None else np.asarray(w, float)
    C, S = np.sum(w * np.cos(a)), np.sum(w * np.sin(a))
    R = np.hypot(C, S) / np.sum(w)
    return np.degrees(np.arctan2(S, C)) % 360.0, R


def orient_station(rows, min_rrz=0.5, min_snr=5.0, nboot=500, seed=0, left_margin=0.15,
                   block=3):
    """Combine per-partner (and per-epoch) estimates for one station.

    :param rows: DataFrame with columns ``theta, rrz, snr`` and optionally
        ``theta_left, rrz_left`` (from ``left_handed=True``).
    :param left_margin: a left-handed (reversed channel 2) sensor is
        reported only when its azimuths are clearly more consistent: mean
        resultant length larger by this margin.  With few partners in a
        narrow range of azimuths both hypotheses fit; right-handed (the SEED
        convention) is then kept.
    :param block: with a ``time`` column, the bootstrap resamples blocks of
        *block* consecutive windows (all partners of those windows together):
        overlapping moving stacks (30D every 10D: ``block=3``) and the
        partners of one window are not independent, so resampling rows would
        understate the interval.
    :returns: dict ``theta``, ``ci95`` (half-width, bootstrap, degrees),
        ``R`` (mean resultant length), ``n``, ``handedness``
        (``"right"``/``"left"``) and ``R_left``.
    """
    rows = rows.dropna(subset=["theta"])
    good_snr = (rows.snr >= min_snr) | rows.snr.isna()
    out = {}
    for hand, col, rcol in (("right", "theta", "rrz"), ("left", "theta_left", "rrz_left")):
        if col not in rows:
            continue
        sel = rows[good_snr & (rows[rcol] >= min_rrz)]
        if len(sel) == 0:
            continue
        m, R = _circ_mean_deg(sel[col], sel[rcol])
        out[hand] = (m, R, sel[col].values, sel[rcol].values)
    if not out:
        return {"theta": np.nan, "ci95": np.nan, "R": np.nan, "n": 0, "handedness": None,
                "R_left": np.nan}
    hand = "right" if "right" in out else "left"
    if "left" in out and "right" in out and out["left"][1] > out["right"][1] + left_margin:
        hand = "left"
    m, R, th, w = out[hand]
    sel_rows = rows[good_snr & (rows["rrz" if hand == "right" else "rrz_left"] >= min_rrz)]
    rng = np.random.default_rng(seed)
    bs = []
    if "time" in sel_rows and sel_rows["time"].nunique() > 1:
        times = np.sort(sel_rows["time"].unique())
        bid = {t: k // max(1, block) for k, t in enumerate(times)}
        groups = sel_rows.assign(_b=sel_rows["time"].map(bid)).groupby("_b").indices
        keys = list(groups)
        for _ in range(nboot):
            pick = rng.choice(keys, len(keys))
            idx = np.concatenate([groups[k] for k in pick])
            bs.append(_circ_mean_deg(th[idx], w[idx])[0])
    else:
        for _ in range(nboot if len(th) > 1 else 0):
            k = rng.integers(0, len(th), len(th))
            bs.append(_circ_mean_deg(th[k], w[k])[0])
    ci = np.nan
    if bs:
        d = (np.asarray(bs) - m + 180) % 360 - 180
        ci = float(np.percentile(np.abs(d), 95))
    return {"theta": float(m), "ci95": ci, "R": float(R), "n": int(len(th)), "handedness": hand,
            "R_left": float(out["left"][1]) if "left" in out else np.nan}


def resolve_180(theta_precise, theta_coarse):
    """*theta_precise* or *theta_precise* + 180°, whichever is closer to *theta_coarse*.

    Use it to combine a precise azimuth from a band where the sense of the
    particle motion is uncertain (microseisms on the seafloor) with a coarse one
    from a band where it is retrograde (longer periods).
    """
    a = theta_precise % 360.0
    b = (a + 180.0) % 360.0
    da = abs((a - theta_coarse + 180) % 360 - 180)
    db = abs((b - theta_coarse + 180) % 360 - 180)
    return a if da <= db else b


def default_band(depth_m=None, land=(0.05, 0.15)):
    """Orientation band ``(fmin, fmax)`` (Hz) where the fundamental mode is retrograde.

    On land: *land*.  On the seafloor, the fundamental Rayleigh mode is
    prograde below a period of about 2.3 s per km of water and retrograde
    above it (layered ocean models computed with disba; water 2.2–4.9 km over
    oceanic crust).  The band is kept at periods above 2.8 s per km (20 %
    margin): ``fmax = min(0.15, 1 / (2.8 H_km))``, ``fmin = min(0.05, 0.6 fmax)``.
    On RHUM-RUM (4.3–4.9 km) this gives 0.05–0.08 Hz and a median 6.6° from
    the published orientations, against 12° in 0.05–0.15 Hz.

    :param depth_m: water depth (m, positive); ``None`` or < 200 m: land.
    """
    if depth_m is None or depth_m < 200:
        return land
    fmax = min(land[1], 1.0 / (2.8 * depth_m / 1000.0))
    return (min(land[0], 0.6 * fmax), fmax)
