"""Geometry and travel times for source location from cross-correlations.

Pure functions, SI units (m, s, m/s). Used by :mod:`msnoise.core.srcloc`.

- Projection of station and grid coordinates to a local plane: azimuthal
  equidistant (AEQD) centred on the network, on a sphere of the local radius
  of curvature at the centre latitude. Distances from the centre are exact on
  that sphere; other distances are within about 0.05 % at 100 km from the
  centre. The sphere itself is within 0.35 % of the WGS84 ellipsoid (equator;
  0.13 % at 51° N): a few hundred metres at 100 km. ``UTM`` coordinates (metres) are used as they are.
- Travel-time models: :class:`ConstantVelocity`, :class:`Curve1D`.
- Differential times of station pairs on a grid, with the MSNoise lag sign
  convention: a CCF of ``(sta1, sta2)`` peaks at ``+tau`` when the wave
  reaches ``sta2`` ``tau`` seconds after ``sta1``, so
  ``dt = t(x -> sta2) - t(x -> sta1)``.
"""
import numpy as np

__all__ = [
    "Projection", "ConstantVelocity", "Curve1D", "make_grid",
    "station_distances", "differential_times",
]

_A = 6378137.0                 # WGS-84 semi-major axis (m)
_F = 1 / 298.257223563
_E2 = _F * (2 - _F)


def _local_radius(lat0):
    """Gaussian mean radius of curvature at latitude *lat0* (degrees), m."""
    s = np.sin(np.radians(lat0))
    w = 1 - _E2 * s * s
    m = _A * (1 - _E2) / w ** 1.5          # meridional
    n = _A / np.sqrt(w)                    # prime vertical
    return float(np.sqrt(m * n))


class Projection:
    """Local plane for a network.

    :param coordinates: ``"DEG"`` (X = longitude, Y = latitude, degrees) or
        ``"UTM"`` (X = easting, Y = northing, metres).
    :param center: ``(X0, Y0)`` in the same system; the plane origin.
    """

    def __init__(self, coordinates, center):
        self.coordinates = (coordinates or "DEG").upper()
        if self.coordinates not in ("DEG", "UTM"):
            raise ValueError(f"unknown coordinates {coordinates!r}")
        self.x0, self.y0 = float(center[0]), float(center[1])
        self.radius = _local_radius(self.y0) if self.coordinates == "DEG" else None

    @classmethod
    def for_stations(cls, X, Y, coordinates="DEG", center=None):
        """Projection centred on *center*, or on the mean of the stations."""
        X, Y = np.asarray(X, float), np.asarray(Y, float)
        if center is None:
            if (coordinates or "DEG").upper() == "DEG":
                # mean of unit vectors: safe across the antimeridian
                lon, lat = np.radians(X), np.radians(Y)
                v = np.array([np.cos(lat) * np.cos(lon),
                              np.cos(lat) * np.sin(lon), np.sin(lat)]).mean(1)
                center = (np.degrees(np.arctan2(v[1], v[0])),
                          np.degrees(np.arctan2(v[2], np.hypot(v[0], v[1]))))
            else:
                center = (X.mean(), Y.mean())
        return cls(coordinates, center)

    def forward(self, X, Y):
        """System coordinates -> local plane (x east, y north, metres)."""
        X, Y = np.asarray(X, float), np.asarray(Y, float)
        if self.coordinates == "UTM":
            return X - self.x0, Y - self.y0
        lat0, lon0 = np.radians(self.y0), np.radians(self.x0)
        lat, dlon = np.radians(Y), np.radians(X) - lon0
        cosc = (np.sin(lat0) * np.sin(lat)
                + np.cos(lat0) * np.cos(lat) * np.cos(dlon))
        c = np.arccos(np.clip(cosc, -1, 1))
        k = np.where(c > 1e-12, c / np.sin(np.where(c > 1e-12, c, 1)), 1.0)
        x = self.radius * k * np.cos(lat) * np.sin(dlon)
        y = self.radius * k * (np.cos(lat0) * np.sin(lat)
                               - np.sin(lat0) * np.cos(lat) * np.cos(dlon))
        return x, y

    def inverse(self, x, y):
        """Local plane (m) -> system coordinates (lon, lat or E, N)."""
        x, y = np.asarray(x, float), np.asarray(y, float)
        if self.coordinates == "UTM":
            return x + self.x0, y + self.y0
        lat0, lon0 = np.radians(self.y0), np.radians(self.x0)
        rho = np.hypot(x, y)
        c = rho / self.radius
        sinc, cosc = np.sin(c), np.cos(c)
        safe = np.where(rho > 1e-9, rho, 1.0)
        lat = np.where(rho > 1e-9,
                       np.arcsin(np.clip(cosc * np.sin(lat0)
                                         + y * sinc * np.cos(lat0) / safe, -1, 1)),
                       lat0)
        lon = lon0 + np.arctan2(x * sinc,
                                rho * np.cos(lat0) * cosc - y * np.sin(lat0) * sinc)
        lon = (np.degrees(lon) + 180) % 360 - 180
        return lon, np.degrees(lat)


class ConstantVelocity:
    """Homogeneous medium: ``t = d / v``."""

    def __init__(self, velocity):
        if not velocity or velocity <= 0:
            raise ValueError("velocity must be > 0 (m/s)")
        self.velocity = float(velocity)

    def __call__(self, dist):
        return np.asarray(dist, float) / self.velocity

    def __repr__(self):
        return f"ConstantVelocity({self.velocity:g} m/s)"


class Curve1D:
    """Travel time interpolated from a (distance m, time s) table.

    Beyond the last distance the last slope is extrapolated.
    """

    def __init__(self, dist, time):
        d, t = np.asarray(dist, float), np.asarray(time, float)
        o = np.argsort(d)
        d, t = d[o], t[o]
        if d.size < 2 or np.any(np.diff(d) <= 0) or np.any(np.diff(t) < 0):
            raise ValueError("Curve1D needs >= 2 increasing distances and "
                             "non-decreasing times")
        self.dist, self.time = d, t
        self._slope = (t[-1] - t[-2]) / (d[-1] - d[-2])

    @classmethod
    def from_file(cls, path):
        a = np.loadtxt(path, comments="#", delimiter=None, ndmin=2)
        return cls(a[:, 0], a[:, 1])

    def __call__(self, dist):
        dist = np.asarray(dist, float)
        t = np.interp(dist, self.dist, self.time)
        far = dist > self.dist[-1]
        return np.where(far, self.time[-1] + (dist - self.dist[-1]) * self._slope, t)

    def __repr__(self):
        return f"Curve1D({self.dist.size} points, 0-{self.dist[-1]:g} m)"


def make_grid(xs, ys, dx=None, margin=0.5, extent=None, nmax=250000):
    """Regular grid around the stations (local plane, metres).

    :param xs, ys: station plane coordinates (m).
    :param dx: spacing (m); ``None``: aperture / 150, rounded to 1, 2 or 5
        times a power of ten.
    :param margin: added on each side, as a fraction of the aperture.
    :param extent: ``(xmin, xmax, ymin, ymax)`` (m) instead of the margin.
    :returns: ``(gx, gy)`` 1-D axes.
    """
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    aperture = max(np.ptp(xs), np.ptp(ys), 1e-3)
    if extent is None:
        m = margin * aperture
        extent = (xs.min() - m, xs.max() + m, ys.min() - m, ys.max() + m)
    if dx is None:
        raw = aperture / 150.0
        p = 10 ** np.floor(np.log10(raw))
        dx = min((k * p for k in (1, 2, 5, 10) if k * p >= raw), default=raw)
    gx = np.arange(extent[0], extent[1] + dx / 2, dx)
    gy = np.arange(extent[2], extent[3] + dx / 2, dx)
    if gx.size * gy.size > nmax:
        raise ValueError(f"grid of {gx.size}x{gy.size} nodes exceeds {nmax}: "
                         "increase the spacing or reduce the extent")
    return gx, gy


def station_distances(gx, gy, xs, ys, zs=None, z_src=None):
    """Distances (m) from every grid node to every station.

    :returns: ``(n_stations, ny, nx)`` float64.
    :param zs, z_src: station elevations and source-plane elevation (m);
        both given: slant distance, else horizontal.
    """
    X, Y = np.meshgrid(gx, gy)
    d2 = ((X[None] - np.asarray(xs)[:, None, None]) ** 2
          + (Y[None] - np.asarray(ys)[:, None, None]) ** 2)
    if zs is not None and z_src is not None:
        d2 = d2 + (np.asarray(zs, float)[:, None, None] - z_src) ** 2
    return np.sqrt(d2)


def differential_times(dist, pairs, tt):
    """Predicted CCF lags (s) on the grid for station pairs.

    :param dist: ``(n_stations, ny, nx)`` from :func:`station_distances`.
    :param pairs: ``[(i, j), ...]`` station indices, ``i`` = first station of
        the CCF.
    :param tt: travel-time model (callable distance -> time).
    :returns: ``(n_pairs, ny, nx)`` float32, ``t(x->j) - t(x->i)``.
    """
    t = tt(dist)
    i = np.array([p[0] for p in pairs], int)
    j = np.array([p[1] for p in pairs], int)
    return (t[j] - t[i]).astype(np.float32)
