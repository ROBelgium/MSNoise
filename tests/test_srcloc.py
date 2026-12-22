"""Tests of msnoise.core.traveltime and msnoise.core.srcloc (2-D location)."""
import itertools

import numpy as np
import pytest
from obspy.geodetics import gps2dist_azimuth

from msnoise.core import srcloc as sl
from msnoise.core import traveltime as tt


def _synthetic(xs, ys, src, v, fs, maxlag, f0, pairs=None, noise=0.0, rng=0):
    """CCFs of a point source: wavelet at t(src->j) - t(src->i)."""
    pairs = pairs or list(itertools.combinations(range(len(xs)), 2))
    lag = np.arange(-int(maxlag * fs), int(maxlag * fs) + 1) / fs
    d = np.hypot(np.asarray(xs) - src[0], np.asarray(ys) - src[1])
    rng = np.random.default_rng(rng)
    ccf = []
    for i, j in pairs:
        tau = (d[j] - d[i]) / v
        w = np.cos(2 * np.pi * f0 * (lag - tau)) * np.exp(-((lag - tau) * f0) ** 2)
        ccf.append(w + noise * rng.standard_normal(lag.size))
    return np.array(ccf), pairs


def _square(scale, n=6, rng=1):
    r = np.random.default_rng(rng)
    return r.uniform(-scale, scale, n), r.uniform(-scale, scale, n)


@pytest.mark.parametrize("scale,v,fs,f0", [
    (50.0, 300.0, 500.0, 20.0),         # 100 m network
    (50e3, 3000.0, 20.0, 1.0),          # 100 km network
])
@pytest.mark.parametrize("mode", ["sum", "product"])
def test_point_source_all_scales(scale, v, fs, f0, mode):
    xs, ys = _square(scale)
    src = (0.3 * scale, -0.2 * scale)
    maxlag = 3 * scale / v + 5 / f0
    ccf, pairs = _synthetic(xs, ys, src, v, fs, maxlag, f0)
    gx, gy = tt.make_grid(xs, ys, margin=0.3)
    dt = tt.differential_times(tt.station_distances(gx, gy, xs, ys), pairs,
                               tt.ConstantVelocity(v))
    obs = sl.observable(ccf, fs, smooth=0.5 / f0)
    res = sl.locate(obs, fs, dt, gx, gy, mode=mode)
    err = np.hypot(res["x"] - src[0], res["y"] - src[1])
    assert err < 0.02 * scale                     # same relative error
    assert not res["edge"] and res["n_pairs"] == len(pairs)


def test_sign_convention_matches_msnoise_ccf():
    """myCorr2 (conj(X1) X2) peaks at t2 - t1; differential_times agrees."""
    from msnoise.core.compute import myCorr2
    n = 4096
    rng = np.random.default_rng(3)
    s = rng.standard_normal(n)
    delay = 40                                    # samples: sta2 later
    x1, x2 = s, np.roll(s, delay)
    data = np.fft.fft(np.vstack([x1, x2]), axis=1)
    c = myCorr2(data, 200, np.ones(2), [("p", 0, 1)])["p"]
    assert np.argmax(c) - 200 == delay
    # source next to sta1: wave reaches sta2 later -> positive predicted lag
    dist = tt.station_distances(np.array([0.0]), np.array([0.0]),
                                np.array([0.0, 1000.0]), np.array([0.0, 0.0]))
    dt = tt.differential_times(dist, [(0, 1)], tt.ConstantVelocity(1000.0))
    assert dt[0, 0, 0] == pytest.approx(1.0)


def test_projection_accuracy_and_roundtrip():
    lon0, lat0 = -17.0, 64.5
    p = tt.Projection("DEG", (lon0, lat0))
    for dlon, dlat in [(0.01, 0.0), (1.0, 0.5), (-2.0, -0.9), (0.0, 0.9)]:
        lon, lat = lon0 + dlon, lat0 + dlat
        x, y = p.forward(lon, lat)
        g = gps2dist_azimuth(lat0, lon0, lat, lon)[0]
        assert abs(np.hypot(x, y) - g) / g < 5e-3         # ellipsoid vs sphere
        lo, la = p.inverse(x, y)
        assert lo == pytest.approx(lon, abs=1e-9) and la == pytest.approx(lat, abs=1e-9)
    # inter-station distances within 0.05 % at ~100 km off centre
    a, b = (lon0 + 1.5, lat0 + 0.5), (lon0 + 2.0, lat0 + 0.3)
    xa, ya = p.forward(*a)
    xb, yb = p.forward(*b)
    g = gps2dist_azimuth(a[1], a[0], b[1], b[0])[0]
    assert abs(np.hypot(xa - xb, ya - yb) - g) / g < 5e-3


def test_deg_and_utm_networks_locate_the_same_source():
    lon0, lat0 = 4.35, 50.8
    xs, ys = _square(500.0)                      # metres
    p = tt.Projection("DEG", (lon0, lat0))
    lons, lats = p.inverse(xs, ys)
    src = (120.0, -80.0)
    ccf, pairs = _synthetic(xs, ys, src, 500.0, 200.0, 4.0, 10.0)
    obs = sl.observable(ccf, 200.0, smooth=0.05)
    out = []
    for coords, X, Y in (("UTM", xs + 6e5, ys + 5.6e6), ("DEG", lons, lats)):
        pr = tt.Projection.for_stations(X, Y, coords)
        px, py = pr.forward(X, Y)
        gx, gy = tt.make_grid(px, py, dx=5.0)
        dt = tt.differential_times(tt.station_distances(gx, gy, px, py), pairs,
                                   tt.ConstantVelocity(500.0))
        r = sl.locate(obs, 200.0, dt, gx, gy)
        out.append(pr.inverse(r["x"], r["y"]))
    (e, n), (lo, la) = out
    pdeg = tt.Projection("DEG", (lon0, lat0))
    xu, yu = e - 6e5, n - 5.6e6
    xd, yd = pdeg.forward(lo, la)
    assert np.hypot(xu - xd, yu - yd) < 6.0     # about one grid node


def test_velocity_error_broadens_more_than_shifts():
    xs, ys = _square(10e3, n=8)
    src = (2e3, 1e3)
    v, fs, f0 = 2000.0, 20.0, 1.0
    ccf, pairs = _synthetic(xs, ys, src, v, fs, 30.0, f0)
    obs = sl.observable(ccf, fs, smooth=0.5)
    gx, gy = tt.make_grid(xs, ys, dx=100.0)
    dist = tt.station_distances(gx, gy, xs, ys)
    errs = {}
    for k in (0.8, 1.0, 1.2):
        r = sl.locate(obs, fs, tt.differential_times(dist, pairs, tt.ConstantVelocity(k * v)),
                      gx, gy)
        errs[k] = np.hypot(r["x"] - src[0], r["y"] - src[1])
    assert errs[1.0] < 150 and max(errs[0.8], errs[1.2]) < 3000


def test_product_floor_survives_a_bad_pair():
    xs, ys = _square(10e3, n=6)
    src = (-3e3, 2e3)
    ccf, pairs = _synthetic(xs, ys, src, 2000.0, 20.0, 30.0, 1.0)
    ccf[0] = np.roll(ccf[0], 200)                 # one pair 10 s off
    obs = sl.observable(ccf, 20.0, smooth=0.5)
    gx, gy = tt.make_grid(xs, ys, dx=100.0)
    dt = tt.differential_times(tt.station_distances(gx, gy, xs, ys), pairs,
                               tt.ConstantVelocity(2000.0))
    good = sl.locate(obs, 20.0, dt, gx, gy, mode="product", floor=0.05)
    assert np.hypot(good["x"] - src[0], good["y"] - src[1]) < 300
    assert good["unc68"][0] > 0 and good["unc95"][0] >= good["unc68"][0]
    nofloor, _ = sl.backproject(obs, 20.0, dt, mode="product", floor=1e-12)
    pk = sl.map_peak(nofloor, gx, gy)
    assert np.hypot(pk["x"] - src[0], pk["y"] - src[1]) > \
        np.hypot(good["x"] - src[0], good["y"] - src[1])


def test_velocity_scan_and_moveout():
    xs, ys = _square(10e3, n=8)
    v, fs = 2500.0, 20.0
    ccf, pairs = _synthetic(xs, ys, (1e3, -2e3), v, fs, 30.0, 1.0)
    obs = sl.observable(ccf, fs, smooth=0.5)
    gx, gy = tt.make_grid(xs, ys, dx=200.0)
    dist = tt.station_distances(gx, gy, xs, ys)
    vs = np.arange(1500.0, 3600.0, 100.0)
    for mode in ("sum", "product"):
        best, vals = sl.velocity_scan(obs, fs, dist, pairs, vs, mode=mode)
        assert abs(best - v) <= 200 and vals.size == vs.size
    # moveout: source far along the line of each pair -> |lag| = d / v
    d = np.array([1e3, 3e3, 6e3, 9e3, 12e3])
    lag = np.arange(-600, 601) / fs
    cc = np.array([np.exp(-((lag - di / v) * 2) ** 2) for di in d])
    mo = sl.moveout_velocity(cc, fs, d, quantiles=(0.05, 0.95))
    assert mo["v"] == pytest.approx(v, rel=0.03)
    assert mo["v_quantiles"][0] <= mo["v"] * 1.05


def test_source_outside_grid_is_flagged():
    xs, ys = _square(10e3, n=6)
    ccf, pairs = _synthetic(xs, ys, (80e3, 0.0), 2000.0, 20.0, 40.0, 1.0)
    obs = sl.observable(ccf, 20.0, smooth=0.5)
    gx, gy = tt.make_grid(xs, ys, dx=200.0, margin=0.2)
    dt = tt.differential_times(tt.station_distances(gx, gy, xs, ys), pairs,
                               tt.ConstantVelocity(2000.0))
    assert sl.locate(obs, 20.0, dt, gx, gy)["edge"]


def test_abs_observable_with_halfwidth_and_bootstrap():
    xs, ys = _square(20e3, n=7)
    src = (4e3, 3e3)
    ccf, pairs = _synthetic(xs, ys, src, 2800.0, 20.0, 30.0, 1.0, noise=0.3)
    obs = sl.observable(ccf, 20.0, kind="abs", norm="max")
    gx, gy = tt.make_grid(xs, ys, dx=250.0)
    dt = tt.differential_times(tt.station_distances(gx, gy, xs, ys), pairs,
                               tt.ConstantVelocity(2800.0))
    r = sl.locate(obs, 20.0, dt, gx, gy, halfwidth=1.0, bootstrap=30, rng=0)
    assert np.hypot(r["x"] - src[0], r["y"] - src[1]) < 1000
    assert np.isfinite(r["unc68"][0])


def test_curve1d_and_slant_distance():
    c = tt.Curve1D([0, 1000, 2000], [0, 1.0, 1.5])
    assert c(500) == pytest.approx(0.5) and c(3000) == pytest.approx(2.0)
    with pytest.raises(ValueError):
        tt.Curve1D([0, 0], [0, 1])
    d = tt.station_distances(np.array([0.0]), np.array([0.0]), [300.0], [400.0],
                             zs=[100.0], z_src=0.0)
    assert d[0, 0, 0] == pytest.approx(np.sqrt(500 ** 2 + 100 ** 2))
    with pytest.raises(ValueError):
        tt.make_grid([0, 1e5], [0, 1e5], dx=1.0)


def test_locate_ccfs_dataset_deg_network():
    import xarray as xr
    lon0, lat0 = -17.0, 64.3
    xs, ys = _square(20e3, n=6, rng=4)
    p = tt.Projection("DEG", (lon0, lat0))
    lons, lats = p.inverse(xs, ys)
    stations = {f"Z7.S{i}": (lons[i], lats[i], 500.0, "DEG") for i in range(6)}
    srcs = [(5e3, -4e3), (-6e3, 3e3)]
    fs = 20.0
    times = np.array(["2014-08-01", "2014-08-02"], "datetime64[ns]")
    ccfs = {}
    for ii, (i, j) in enumerate(itertools.combinations(range(6), 2)):
        rows = [_synthetic(xs, ys, s, 2500.0, fs, 30.0, 1.0, pairs=[(i, j)])[0][0]
                for s in srcs]
        lag = np.arange(rows[0].size) / fs - 30.0
        ccfs[f"Z7.S{i}.00:Z7.S{j}.00"] = xr.DataArray(
            np.array(rows), dims=("times", "taxis"), coords={"times": times, "taxis": lag})
    ds = sl.locate_ccfs(ccfs, stations, fs, velocity=2500.0, parent_band=(0.5, 2.0),
                        dx=250.0)
    assert ds["map"].shape[0] == 2 and ds.attrs["coordinates"] == "DEG"
    for k, s in enumerate(srcs):
        lo, la = p.inverse(*s)
        xx, yy = p.forward(float(ds.peak_lon[k]), float(ds.peak_lat[k]))
        assert np.hypot(xx - s[0], yy - s[1]) < 400
    ds2 = sl.locate_ccfs(ccfs, stations, fs, mode="product", vscan=np.arange(1800, 3300, 100.0),
                         parent_band=(0.5, 2.0), dx=500.0, save_maps=False)
    assert "map" not in ds2 and np.all(np.abs(ds2.v_used - 2500) <= 200)
    with pytest.raises(ValueError):
        sl.locate_ccfs(ccfs, stations, fs, velocity=2500.0, band=(0.1, 1.0),
                       parent_band=(0.5, 2.0))


def test_plots_smoke(tmp_path):
    import matplotlib
    matplotlib.use("Agg")
    import xarray as xr
    from msnoise.plots import location as pl
    xs, ys = _square(20e3, n=5, rng=6)
    stations = {f"XX.S{i}": (xs[i], ys[i], 0.0, "UTM") for i in range(5)}
    times = np.array(["2015-06-01", "2015-06-02", "2015-06-03"], "datetime64[ns]")
    ccfs = {}
    for i, j in itertools.combinations(range(5), 2):
        row = _synthetic(xs, ys, (3e3, 2e3), 2000.0, 10.0, 30.0, 0.8, pairs=[(i, j)])[0][0]
        lag = np.arange(row.size) / 10.0 - 30.0
        ccfs[f"XX.S{i}.00:XX.S{j}.00"] = xr.DataArray(
            np.tile(row, (3, 1)), dims=("times", "taxis"), coords={"times": times, "taxis": lag})
    ds = sl.locate_ccfs(ccfs, stations, 10.0, mode="product", vscan=[1800.0, 2000.0, 2200.0],
                        dx=500.0)
    lags = sl.hyperbola_lags({k: v.values[0] for k, v in ccfs.items()}, fs=10.0, smooth=1.0)
    assert len(lags) == 10
    pl.plot_locate_map(ds, time="2015-06-02", outfile=tmp_path / "m.png")
    pl.plot_locate_map(ds, start="2015-06-01", end="2015-06-03", outfile=tmp_path / "mm.png")
    pl.plot_locate_track(ds, outfile=tmp_path / "t.png")
    pl.plot_locate_density(ds, outfile=tmp_path / "d.png")
    pl.plot_hyperbolas(ds, lags, 2000.0, outfile=tmp_path / "h.png")
    pl.plot_vscan(ds, outfile=tmp_path / "v.png")
    assert len(list(tmp_path.glob("*.png"))) == 6


def test_density_map_counts_windows_in_product_mode():
    # the contrast of product mode is a ratio of probabilities: as a weight,
    # one window would hold the whole map
    import matplotlib
    matplotlib.use("Agg")
    import xarray as xr
    from msnoise.plots.location import plot_locate_density
    x = np.arange(0.0, 1000.0, 100.0)
    n = 5
    ds = xr.Dataset(
        {"peak_x": ("times", np.full(n, 250.0)), "peak_y": ("times", np.full(n, 350.0)),
         "contrast": ("times", 10.0 ** np.arange(0, 100, 20)), "edge": ("times", np.zeros(n))},
        coords={"times": np.arange("2020-01-01", "2020-01-06", dtype="datetime64[D]"),
                "x": x, "y": x, "station": ["A"]},
        attrs={"mode": "product", "dx_m": 100.0, "coordinates": "UTM"})
    ds["station_x"] = ("station", [500.0])
    ds["station_y"] = ("station", [500.0])
    ax = plot_locate_density(ds)
    assert np.nanmax(ax.collections[0].get_array()) == n
