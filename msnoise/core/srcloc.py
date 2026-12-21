"""Source location from cross-correlations: observables and grid engine.

2-D back-projection of CCFs (one map per time window):

- observable per pair: smoothed envelope of the CCF (default) or ``|CCF|``,
  optionally summed over ``+-halfwidth`` around the predicted lag
  (Ballmer et al. 2013; Nowé et al. 2021), normalised per pair;
- combination over pairs: ``"sum"`` (shift-and-stack, Ballmer et al. 2013,
  Droznin et al. 2015) or ``"product"`` (log-likelihoods with a floor, after
  Li & Gudmundsson 2020), the latter normalised to a sum of 1;
- peak, contrast, edge flag and highest-density regions (``product``), or a
  pair-bootstrap stability ellipse (``sum``).

Predicted lags come from :func:`msnoise.core.traveltime.differential_times`
(sign: ``t(x -> sta2) - t(x -> sta1)``, the MSNoise CCF convention).
"""
import logging

import numpy as np
from scipy.signal import hilbert, butter, sosfiltfilt

__all__ = [
    "observable", "backproject", "map_peak", "hdr_ellipse", "map_entropy",
    "velocity_scan", "moveout_velocity", "locate",
]


def observable(ccf, fs, kind="envelope", smooth=0.0, norm="max",
               band=None, zero_lag_mask=0.0):
    """Per-pair observable of CCFs.

    :param ccf: ``(n_pairs, n_lags)`` array (lags ``-maxlag..+maxlag``).
    :param fs: CCF sampling rate (Hz).
    :param kind: ``"envelope"`` (modulus of the analytic signal) or ``"abs"``.
    :param smooth: moving-average length (s), applied forward and backward.
    :param norm: ``"max"``, ``"rms"`` or ``None``, per pair.
    :param band: ``(fmin, fmax)`` zero-phase band-pass before (refilter).
    :param zero_lag_mask: set ``|lag| < zero_lag_mask`` (s) to 0.
    :returns: array like *ccf*; rows that are all NaN or zero stay NaN.
    """
    c = np.atleast_2d(np.asarray(ccf, float))
    bad = ~np.isfinite(c).all(1) | (np.abs(c).max(1) == 0)
    c = np.where(np.isfinite(c), c, 0.0)
    if band is not None:
        sos = butter(4, band, btype="band", fs=fs, output="sos")
        c = sosfiltfilt(sos, c, axis=1)
    e = np.abs(hilbert(c, axis=1)) if kind == "envelope" else np.abs(c)
    n = int(round(smooth * fs))
    if n > 1:
        k = np.ones(n) / n
        e = np.apply_along_axis(lambda r: np.convolve(r, k, "same"), 1, e)
        e = np.apply_along_axis(lambda r: np.convolve(r[::-1], k, "same")[::-1], 1, e)
    if zero_lag_mask > 0:
        lag = (np.arange(e.shape[1]) - e.shape[1] // 2) / fs
        e[:, np.abs(lag) < zero_lag_mask] = 0.0
    if norm == "max":
        s = e.max(1, keepdims=True)
    elif norm == "rms":
        s = np.sqrt((e ** 2).mean(1, keepdims=True))
    else:
        s = np.ones((e.shape[0], 1))
    e = e / np.where(s > 0, s, 1)
    e[bad] = np.nan
    return e


def _sample(obs, fs, dt, halfwidth=0.0):
    """Value of each pair's observable at its predicted lag (per node).

    :param obs: ``(n_pairs, n_lags)``; :param dt: ``(n_pairs, ...)`` seconds.
    With *halfwidth* > 0, the mean over ``dt +- halfwidth`` (cumulative sum).
    Lags outside the CCF give NaN.
    """
    npair, nl = obs.shape
    mid = nl // 2
    pos = dt.reshape(npair, -1) * fs + mid
    out = np.empty(pos.shape, float)
    if halfwidth > 0:
        h = halfwidth * fs
        cs = np.concatenate([np.zeros((npair, 1)), np.cumsum(obs, 1)], 1)
        idx = np.arange(nl + 1)
        for p in range(npair):
            lo = np.interp(pos[p] - h + 0.5, idx, cs[p])
            hi = np.interp(pos[p] + h + 0.5, idx, cs[p])
            out[p] = (hi - lo) / (2 * h)
    else:
        idx = np.arange(nl)
        for p in range(npair):
            out[p] = np.interp(pos[p], idx, obs[p])
    halfw = halfwidth * fs if halfwidth > 0 else 0.0
    out[(pos - halfw < 0) | (pos + halfw > nl - 1)] = np.nan
    return out.reshape(dt.shape)


def backproject(obs, fs, dt, mode="sum", floor=0.05, sharpness=1.0,
                halfwidth=0.0, weights=None):
    """Combine pairs into one map.

    :param obs: ``(n_pairs, n_lags)`` from :func:`observable` (max-normalised
        for ``product``).
    :param dt: ``(n_pairs, ny, nx)`` predicted lags (s).
    :param mode: ``"sum"``: weighted mean of the sampled observables;
        ``"product"``: ``sum log(floor + (1 - floor) * value**sharpness)``,
        returned as ``exp`` of it, normalised to a sum of 1. It is not a
        calibrated probability: its 68 % region holds nearly every source.
        A pair whose predicted lag is outside the CCF says nothing about the
        node: the sum is scaled to the number of pairs.
    :returns: ``(map, n_pairs_used)``.
    """
    ok = np.isfinite(obs).all(1)
    if not ok.any():
        return np.full(dt.shape[1:], np.nan), 0
    obs, dt = obs[ok], dt[ok]
    w = np.ones(ok.sum()) if weights is None else np.asarray(weights, float)[ok]
    v = _sample(obs, fs, dt, halfwidth)
    valid = np.isfinite(v)
    if mode == "sum":
        num = np.nansum(v * w[:, None, None], 0)
        den = (valid * w[:, None, None]).sum(0)
        return np.where(den > 0, num / np.where(den > 0, den, 1), np.nan), int(ok.sum())
    if mode != "product":
        raise ValueError(f"unknown mode {mode!r}")
    # values in 0–1, whatever the normalisation of *obs*
    v = v / np.maximum(np.nanmax(obs, axis=1), 1.0)[:, None, None]
    v = np.clip(np.where(valid, v, 0.0), 0, 1)
    ww = w[:, None, None] * valid
    used = ww.sum(0)
    ll = (ww * np.log(floor + (1 - floor) * v ** sharpness)).sum(0)
    ll = np.where(used > 0, ll * w.sum() / np.where(used > 0, used, 1), -np.inf)
    p = np.exp(ll - ll.max()) if np.isfinite(ll).any() else np.full(ll.shape, np.nan)
    return p / p.sum(), int(ok.sum())


def map_peak(m, gx, gy):
    """Peak of a map: sub-grid position, value, contrast and edge flag.

    :returns: dict ``x, y, value, contrast, edge, ix, iy``.
    """
    if not np.isfinite(m).any():
        return dict(x=np.nan, y=np.nan, value=np.nan, contrast=np.nan,
                    edge=True, ix=-1, iy=-1)
    iy, ix = np.unravel_index(np.nanargmax(m), m.shape)
    x, y = float(gx[ix]), float(gy[iy])
    for axis, i, n in ((1, ix, gx.size), (0, iy, gy.size)):
        if 0 < i < n - 1:
            a = m[iy, ix - 1:ix + 2] if axis == 1 else m[iy - 1:iy + 2, ix]
            den = a[0] - 2 * a[1] + a[2]
            if np.isfinite(den) and den < 0:
                d = 0.5 * (a[0] - a[2]) / den
                if axis == 1:
                    x += d * (gx[1] - gx[0])
                else:
                    y += d * (gy[1] - gy[0])
    med = np.nanmedian(m)
    edge = ix < 2 or iy < 2 or ix > gx.size - 3 or iy > gy.size - 3
    return dict(x=x, y=y, value=float(m[iy, ix]),
                contrast=float(m[iy, ix] / med) if med > 0 else np.inf,
                edge=bool(edge), ix=int(ix), iy=int(iy))


def hdr_ellipse(p, gx, gy, level=0.68):
    """Ellipse of the highest-density region of a probability map.

    :returns: ``(major, minor, azimuth_deg)`` — semi-axes (m) of the ellipse
        with the region's area and second moments; azimuth clockwise from
        north of the major axis.
    """
    q = np.where(np.isfinite(p), p, 0).ravel()
    o = np.argsort(q)[::-1]
    cs = np.cumsum(q[o])
    if cs[-1] <= 0:
        return np.nan, np.nan, np.nan
    sel = o[:np.searchsorted(cs, level * cs[-1]) + 1]
    X, Y = np.meshgrid(gx, gy)
    x, y, w = X.ravel()[sel], Y.ravel()[sel], q[sel]
    mx, my = np.average(x, weights=w), np.average(y, weights=w)
    cov = np.cov(np.vstack([x - mx, y - my]), aweights=w) if sel.size > 2 else np.zeros((2, 2))
    # each cell is a square, not a point: a row of cells has a width
    cov = cov + np.diag([(gx[1] - gx[0]) ** 2, (gy[1] - gy[0]) ** 2]) / 12.0
    vals, vecs = np.linalg.eigh(cov)
    area = sel.size * abs((gx[1] - gx[0]) * (gy[1] - gy[0]))
    ratio = np.sqrt(vals[0] / vals[1])
    major = np.sqrt(area / (np.pi * ratio))
    az = np.degrees(np.arctan2(vecs[0, 1], vecs[1, 1])) % 180
    return float(major), float(major * ratio), float(az)


def map_entropy(m):
    """Shannon entropy of a non-negative map normalised to sum 1."""
    q = np.where(np.isfinite(m), np.clip(m, 0, None), 0).ravel()
    s = q.sum()
    if s <= 0:
        return np.nan
    q = q[q > 0] / s
    return float(-(q * np.log(q)).sum())


def velocity_scan(obs, fs, dist, pairs, velocities, mode="sum",
                  metric="likelihood", **kw):
    """Map focusing versus velocity.

    :param metric: ``"likelihood"`` (default): the joint maximum over
        position and velocity — peak of the sum map, or peak log-likelihood
        of the product (before normalisation); ``"contrast"``: peak / median;
        ``"entropy"``: minimum map entropy (Li et al. 2017; biased towards low
        velocities, which shrink the map — use with a narrow scan).
    :returns: ``(best_v, metric_values)``.
    """
    from .traveltime import ConstantVelocity, differential_times
    floor = kw.pop("floor", 0.05)
    sharp = kw.pop("sharpness", 1.0)
    halfw = kw.pop("halfwidth", 0.0)
    ok = np.isfinite(obs).all(1)
    vals = []
    for v in velocities:
        dt = differential_times(dist, pairs, ConstantVelocity(v))
        if metric == "likelihood":
            s = _sample(obs[ok], fs, dt[ok], halfw)
            if mode == "product":
                s = np.clip(np.where(np.isfinite(s), s, 0), 0, 1)
                score = np.log(floor + (1 - floor) * s ** sharp).sum(0)
            else:
                score = np.nanmean(s, 0)
            vals.append(np.nanmax(score))
            continue
        m, _ = backproject(obs, fs, dt, mode=mode, floor=floor,
                           sharpness=sharp, halfwidth=halfw)
        if metric == "entropy":
            vals.append(map_entropy(m if mode == "product" else m - np.nanmin(m)))
        else:
            vals.append(map_peak(m, np.arange(m.shape[1]), np.arange(m.shape[0]))["contrast"])
    vals = np.array(vals, float)
    if not np.isfinite(vals).any():
        return np.nan, vals
    best = np.nanargmin(vals) if metric == "entropy" else np.nanargmax(vals)
    return float(velocities[best]), vals


def moveout_velocity(obs, fs, pair_dist, quantiles=None):
    """Apparent velocity from |lag of maximum| versus inter-station distance.

    Huber-robust fit of ``|lag| = d / v`` through the origin. With
    *quantiles* (e.g. ``(0.05, 0.95)``), also the velocities of the lines
    through those quantiles of ``d / |lag|`` (Nowé et al. 2021 envelopes).

    :returns: dict ``v, v_err, lag, v_quantiles``.
    """
    obs = np.asarray(obs, float)
    ok = np.isfinite(obs).all(1)
    nl = obs.shape[1]
    lag = np.full(obs.shape[0], np.nan)
    lag[ok] = np.abs(np.argmax(obs[ok], 1) - nl // 2) / fs
    d = np.asarray(pair_dist, float)
    sel = ok & (lag > 0) & (d > 0)
    out = dict(v=np.nan, v_err=np.nan, lag=lag, v_quantiles=None)
    if sel.sum() < 2:
        return out
    x, y = d[sel], lag[sel]
    s = (x @ y) / (x @ x)                       # slowness, LS start
    for _ in range(20):                         # IRLS Huber
        r = y - s * x
        mad = 1.4826 * np.median(np.abs(r - np.median(r))) or 1e-12
        k = 1.345 * mad
        w = np.where(np.abs(r) <= k, 1.0, k / np.maximum(np.abs(r), 1e-300))
        s_new = (w * x @ y) / (w * x @ x)
        if abs(s_new - s) < 1e-12:
            break
        s = s_new
    r = y - s * x
    s_err = np.sqrt((w * r ** 2).sum() / max(sel.sum() - 1, 1) / (w * x @ x))
    out.update(v=1 / s, v_err=s_err / s ** 2)
    if quantiles is not None:
        out["v_quantiles"] = tuple(float(np.quantile(x / y, q)) for q in quantiles)
    return out


def locate(obs, fs, dt, gx, gy, mode="sum", bootstrap=0, rng=None, **kw):
    """Map, peak and uncertainty for one window.

    :param bootstrap: ``sum`` mode: number of pair resamplings for the
        stability ellipse (0 = none).
    :returns: dict with ``map``, ``n_pairs``, peak fields and
        ``unc68`` / ``unc95`` ``(major, minor, azimuth)``.
    """
    m, n = backproject(obs, fs, dt, mode=mode, **kw)
    res = dict(map=m, n_pairs=n, **map_peak(m, gx, gy))
    nan3 = (np.nan, np.nan, np.nan)
    res["unc68"], res["unc95"] = nan3, nan3
    if mode == "product" and n:
        res["unc68"] = hdr_ellipse(m, gx, gy, 0.68)
        res["unc95"] = hdr_ellipse(m, gx, gy, 0.95)
    elif mode == "sum" and bootstrap and n > 2:
        rng = np.random.default_rng(rng)
        ok = np.flatnonzero(np.isfinite(obs).all(1))
        pts = []
        for _ in range(int(bootstrap)):
            pick = rng.choice(ok, ok.size, replace=True)
            mb, _ = backproject(obs[pick], fs, dt[pick], mode="sum", **kw)
            pk = map_peak(mb, gx, gy)
            pts.append((pk["x"], pk["y"]))
        pts = np.array(pts)
        pts = pts[np.isfinite(pts).all(1)]
        if len(pts) > 2:
            c = np.cov(pts.T)
            vals, vecs = np.linalg.eigh(c)
            vals = np.clip(vals, 0, None)
            az = float(np.degrees(np.arctan2(vecs[0, 1], vecs[1, 1])) % 180)
            for key, k in (("unc68", 1.515), ("unc95", 2.448)):   # chi2 2 dof
                res[key] = (float(k * np.sqrt(vals[1])), float(k * np.sqrt(vals[0])), az)
    return res


def locate_ccfs(ccfs, stations, fs, velocity=None, tt=None, mode="sum",
                kind="envelope", smooth=None, norm="max", band=None,
                parent_band=None, halfwidth=0.0, floor=0.05, sharpness=1.0,
                zero_lag_mask=0.0, min_dist=0.0, max_dist=np.inf,
                dx=None, margin=0.5, extent=None, center=None, src_elev=None,
                nmax=250000, bootstrap=0, vscan=None, vscan_metric="likelihood",
                save_maps=True, times=None, log=None):
    """Locate sources window by window from moving-stack CCFs.

    :param ccfs: ``{"N.S.L:N.S.L": DataArray(times, taxis)}`` of one
        component and one moving stack (e.g. from
        :meth:`msnoise.results.MSNoiseResult.get_ccf`).
    :param stations: ``{"N.S": (X, Y, altitude_m, coordinates)}``;
        coordinates ``"DEG"`` or ``"UTM"`` (one system for all).
    :param fs: CCF sampling rate (Hz).
    :param velocity: m/s (constant velocity), or *tt* a travel-time model.
    :param band: ``(fmin, fmax)`` refilter; must lie inside *parent_band*.
    :param velocity: m/s, of the energy: the group velocity in the band for
        the envelopes.
    :param smooth: envelope smoothing (s); ``None``: ``1 / fmin`` of the band.
    :param vscan: velocities (m/s) scanned per window (``tt`` ignored); the
        chosen one is stored as ``v_used``.
    :param times: subset of the CCF times to process.
    :returns: :class:`xarray.Dataset` with the peak table ``(times)``,
        ``map(times, y, x)`` (if *save_maps*), ``vscan(times, v)`` and the
        grid coordinates (``x``, ``y`` in m; ``lon``/``lat`` or ``E``/``N``).
    """
    from . import traveltime as ttm

    if band is not None and parent_band is not None:
        if band[0] < parent_band[0] - 1e-9 or band[1] > parent_band[1] + 1e-9:
            raise ValueError(f"band {band} outside the filter band {parent_band}")
    systems = {str(s[3] or "DEG").upper() for s in stations.values()}
    if len(systems) != 1:
        raise ValueError(f"stations mix coordinate systems {sorted(systems)}")
    coords = systems.pop()

    names, pairs, keys, X, Y, Z = _select_pairs(ccfs, stations)
    proj = ttm.Projection.for_stations(X, Y, coords, center=center)
    xs, ys = proj.forward(X, Y)
    pdist = np.array([np.hypot(xs[i] - xs[j], ys[i] - ys[j]) for i, j in pairs])
    keep = (pdist >= min_dist) & (pdist <= max_dist)
    pairs = [p for p, k in zip(pairs, keep) if k]
    keys = [k for k, ok in zip(keys, keep) if ok]
    pdist = pdist[keep]
    gx, gy = ttm.make_grid(xs, ys, dx=dx, margin=margin, extent=extent, nmax=nmax)
    dist = ttm.station_distances(gx, gy, xs, ys,
                                 zs=Z if src_elev is not None else None,
                                 z_src=src_elev)

    if vscan is None:
        model = tt if tt is not None else ttm.ConstantVelocity(velocity)
        dt_fixed = ttm.differential_times(dist, pairs, model)
        maxlag = (ccfs[keys[0]].shape[-1] // 2) / fs
        far = float(np.mean(np.abs(dt_fixed) > maxlag))
        if far > 0:
            (log or logging.getLogger("msnoise.srcloc")).warning(
                f"locate: {100 * far:.0f} % of the predicted lags are outside the CCFs "
                f"(up to {np.abs(dt_fixed).max():.3g} s, maxlag {maxlag:g} s): nodes seen "
                f"by few pairs. Raise cc.maxlag, use max_dist, or check the velocity (m/s).")
    # common time axis
    tset = sorted(set().union(*[set(ccfs[k].times.values) for k in keys]))
    if times is not None:
        want = set(np.asarray(times, "datetime64[ns]"))
        tset = [t for t in tset if t in want]
    fmin = (band or parent_band or (None, None))[0]
    if smooth is None:
        smooth = 1.0 / fmin if fmin else 0.0
    nlag = ccfs[keys[0]].shape[-1]

    peak = {k: [] for k in ("x", "y", "value", "contrast", "edge", "n_pairs",
                            "v_used", "unc68_major", "unc68_minor", "unc68_az",
                            "unc95_major", "unc95_minor", "unc95_az")}
    maps, scans = [], []
    kw = dict(floor=floor, sharpness=sharpness, halfwidth=halfwidth)
    for t in tset:
        rows = []
        for k in keys:
            da = ccfs[k]
            rows.append(da.sel(times=t).values if t in da.times.values
                        else np.full(nlag, np.nan))
        obs = observable(np.array(rows), fs, kind=kind, smooth=smooth, norm=norm,
                         band=band, zero_lag_mask=zero_lag_mask)
        if vscan is not None:
            v_used, sc = velocity_scan(obs, fs, dist, pairs, np.asarray(vscan, float),
                                       mode=mode, metric=vscan_metric, **kw)
            scans.append(sc)
            dt = ttm.differential_times(dist, pairs, ttm.ConstantVelocity(v_used)) \
                if np.isfinite(v_used) else None
        else:
            v_used = getattr(tt, "velocity", velocity) if tt is not None else velocity
            dt = dt_fixed
        if dt is None:
            r = dict(map=np.full((gy.size, gx.size), np.nan), n_pairs=0,
                     **map_peak(np.full((gy.size, gx.size), np.nan), gx, gy))
            r["unc68"] = r["unc95"] = (np.nan,) * 3
        else:
            r = locate(obs, fs, dt, gx, gy, mode=mode, bootstrap=bootstrap, **kw)
        for k in ("x", "y", "value", "contrast", "edge", "n_pairs"):
            peak[k].append(r[k])
        peak["v_used"].append(np.nan if v_used is None else v_used)
        for lev in ("unc68", "unc95"):
            for i, s in enumerate(("major", "minor", "az")):
                peak[f"{lev}_{s}"].append(r[lev][i])
        if save_maps:
            maps.append(r["map"].astype(np.float32))
        if log is not None:
            log.debug(f"locate {t}: x={r['x']:.0f} y={r['y']:.0f} "
                      f"contrast={r['contrast']:.2f} pairs={r['n_pairs']}")

    attrs = dict(
        coordinates=coords, center_X=proj.x0, center_Y=proj.y0,
        projection="azimuthal equidistant (sphere, local radius)" if coords == "DEG" else "UTM plane",
        mode=mode, observable=kind, smooth_s=float(smooth), norm=str(norm),
        halfwidth_s=float(halfwidth), floor=float(floor), sharpness=float(sharpness),
        model=repr(tt) if tt is not None else (f"vscan {vscan_metric}" if vscan is not None
                                               else f"ConstantVelocity({velocity} m/s)"),
        band=str(band or parent_band), fs=float(fs), dx_m=float(gx[1] - gx[0]),
        map_type="normalised product (not calibrated)" if mode == "product" else "mean observable",
    )
    return _to_dataset(peak, tset, gx, gy, proj, coords,
                       maps if save_maps else None, vscan, scans,
                       names, xs, ys, X, Y, keys, pdist, attrs)


def _select_pairs(ccfs, stations):
    """Inter-station pairs with coordinates: names, index pairs, keys, X, Y, Z."""
    names, pairs, keys = [], [], []
    for key in sorted(ccfs):
        a, b = key.split(":")
        sa, sb = ".".join(a.split(".")[:2]), ".".join(b.split(".")[:2])
        if sa == sb or sa not in stations or sb not in stations:
            continue
        for s in (sa, sb):
            if s not in names:
                names.append(s)
        pairs.append((names.index(sa), names.index(sb)))
        keys.append(key)
    if len(names) < 3:
        raise ValueError("need at least 3 stations with coordinates")
    X = np.array([stations[n][0] for n in names], float)
    Y = np.array([stations[n][1] for n in names], float)
    Z = np.array([stations[n][2] or 0.0 for n in names], float)
    return names, pairs, keys, X, Y, Z


def _to_dataset(peak, tset, gx, gy, proj, coords, maps, vscan, scans,
                names, xs, ys, X, Y, keys, pdist, attrs):
    """Assemble the output Dataset of :func:`locate_ccfs`."""
    import xarray as xr
    tt_ax = np.array(tset, dtype="datetime64[ns]")
    ren = {"x": "peak_x", "y": "peak_y"}
    ds = xr.Dataset({ren.get(k, k): ("times", np.array(v)) for k, v in peak.items()},
                    coords={"times": tt_ax, "x": gx, "y": gy})
    px, py = proj.inverse(np.array(peak["x"]), np.array(peak["y"]))
    lab = ("lon", "lat") if coords == "DEG" else ("E", "N")
    ds[f"peak_{lab[0]}"] = ("times", px)
    ds[f"peak_{lab[1]}"] = ("times", py)
    GX, GY = np.meshgrid(gx, gy)
    LX, LY = proj.inverse(GX, GY)
    ds[lab[0]] = (("y", "x"), LX)
    ds[lab[1]] = (("y", "x"), LY)
    if maps:
        ds["map"] = (("times", "y", "x"), np.array(maps))
    if vscan is not None:
        ds = ds.assign_coords(v=np.asarray(vscan, float))
        ds["vscan"] = (("times", "v"), np.array(scans).reshape(len(tset), -1))
    for k, v in (("station", names), ("station_x", xs), ("station_y", ys),
                 ("station_X", X), ("station_Y", Y)):
        ds[k] = ("station", np.asarray(v))
    ds["pair"] = ("pair", keys)
    ds["pair_dist"] = ("pair", pdist)
    ds.attrs.update(attrs)
    return ds


def hyperbola_lags(ccfs, kind="envelope", fs=None, smooth=0.0, band=None):
    """Lag of the maximum of each pair (input of the hyperbola plot).

    :param ccfs: ``{pair: 1-D array}`` (one window or a period mean).
    :returns: ``{pair: lag_s}``.
    """
    out = {}
    for k, c in ccfs.items():
        o = observable(np.asarray(c, float)[None], fs, kind=kind, smooth=smooth,
                       band=band)[0]
        if np.isfinite(o).all():
            out[k] = (np.argmax(o) - o.size // 2) / fs
    return out
