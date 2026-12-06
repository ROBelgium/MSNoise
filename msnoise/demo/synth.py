"""Synthetics with ground truth.

Everything is seeded (``seed`` or ``rng`` arguments) so that a notebook, a
test or a user gets the same numbers. dv/v values are in **percent**.

Building blocks
---------------

- :func:`lag_axis` — the MSNoise lag axis.
- :func:`scenario` — dv/v(t) scenarios: step, step + exponential recovery,
  linear trend, seasonal sine, drop between two flat epochs, constant.
- :func:`band_noise` — band-limited Gaussian noise.
- :func:`greens_function` — a two-sided Green's function: direct arrival at
  ``distance / velocity`` and an exponentially decaying coda.
- :func:`stretch` — apply a homogeneous velocity change:
  ``x_cur(t) = x_ref(t (1 + dv/v))`` (a velocity increase makes arrivals
  earlier).
- :func:`shift` — a time shift (clock error), exact (Fourier).
- :func:`add_noise` — add noise with a given SNR in a lag window.
- :func:`spectral_tilt` — change the spectrum (e.g. a source change)
  without any delay (zero phase).

Series and records
------------------

- :func:`ccf_series` — daily CCFs (times × lags) as MSNoise moving stacks,
  from a reference and dv/v(t), with noise, spectral changes and clock
  errors per day: the fast path to test dv/v methods.
- :func:`ambient_records` — raw records of several stations whose
  cross-correlations converge to known Green's functions changing with
  dv/v(t); local noise, transients (earthquakes), clock errors and source
  spectrum changes: the whole workflow can be checked against the truth.
- :func:`write_sds` — write records as an SDS archive.
"""
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.signal import butter, sosfiltfilt

__all__ = ["lag_axis", "scenario", "band_noise", "greens_function", "stretch",
           "shift", "add_noise", "spectral_tilt", "ccf_series",
           "ambient_records", "write_sds", "SCENARIOS"]

SCENARIOS = ("constant", "step", "step_recovery", "trend", "seasonal", "drop")


def _rng(seed):
    return seed if isinstance(seed, np.random.Generator) else np.random.default_rng(seed)


def lag_axis(maxlag=120.0, fs=20.0):
    """MSNoise lag axis: ``linspace(-n/fs, n/fs, 2n+1)``, ``n = round(maxlag·fs)``."""
    n = int(round(maxlag * fs))
    return np.linspace(-n / fs, n / fs, 2 * n + 1)


def scenario(kind, times, amplitude=-0.3, t0=None, tau=15.0, period=365.25,
             rate=None):
    """dv/v(t) in percent.

    :param kind: one of :data:`SCENARIOS`:

        - ``constant``: ``amplitude`` everywhere;
        - ``step``: 0 before ``t0``, ``amplitude`` after;
        - ``drop``: same as ``step`` (two flat epochs);
        - ``step_recovery``: ``amplitude · exp(-(t - t0)/tau)`` after ``t0``;
        - ``trend``: ``rate`` (percent/day; default ``amplitude/len``) × days;
        - ``seasonal``: ``amplitude · sin(2π t/period)``.
    :param times: dates (anything :func:`pandas.to_datetime` accepts).
    :param t0: date of the change (default: middle of *times*).
    :param tau: recovery time (days).
    :param period: period of the seasonal term (days).
    :returns: :class:`numpy.ndarray` of dv/v (percent).
    """
    t = pd.to_datetime(np.asarray(times))
    days = ((t - t[0]) / pd.Timedelta("1D")).values.astype(float)
    t0d = (days[-1] / 2 if t0 is None
           else (pd.Timestamp(t0) - t[0]) / pd.Timedelta("1D"))
    after = days >= t0d
    if kind == "constant":
        return np.full(days.size, float(amplitude))
    if kind in ("step", "drop"):
        return np.where(after, float(amplitude), 0.0)
    if kind == "step_recovery":
        return np.where(after, amplitude * np.exp(-(days - t0d) / tau), 0.0)
    if kind == "trend":
        r = rate if rate is not None else amplitude / max(days[-1], 1)
        return r * days
    if kind == "seasonal":
        return amplitude * np.sin(2 * np.pi * days / period)
    raise ValueError(f"unknown scenario {kind!r}; use one of {SCENARIOS}")


def band_noise(n, fs, band, seed=None, order=4):
    """Zero-phase band-passed Gaussian noise, unit standard deviation."""
    x = sosfiltfilt(butter(order, band, "bandpass", fs=fs, output="sos"),
                    _rng(seed).standard_normal(n))
    return x / x.std()


def greens_function(taxis, band=(0.1, 1.0), distance=10.0, velocity=2.0,
                    decay=20.0, direct=1.0, coda=1.0, symmetric=False,
                    seed=None):
    """Two-sided synthetic Green's function on *taxis*.

    Each side holds a band-limited direct pulse at ``|t| = distance/velocity``
    and a coda starting there, decaying as ``exp(-(|t| - t_d)/decay)``. The
    two sides have independent codas unless *symmetric*. ``distance=0``
    gives a single-station (auto-correlation-like) function.

    :param band: frequency band (Hz).
    :param distance: km; ``velocity`` km/s.
    :param direct, coda: amplitudes of the direct pulse and of the coda.
    :returns: :class:`numpy.ndarray`, same length as *taxis*.
    """
    rng = _rng(seed)
    fs = 1.0 / (taxis[1] - taxis[0])
    n = taxis.size
    mid = n // 2
    td = distance / velocity if velocity else 0.0
    lag = np.abs(taxis)
    onset = np.clip((lag - td) / max(1.0 / band[0], 1e-9), 0, 1)
    onset = np.sin(0.5 * np.pi * onset) ** 2          # smooth start
    env = np.where(lag >= td, np.exp(-(lag - td) / decay), 0.0) * onset
    sides = []
    for _ in range(1 if symmetric else 2):
        sides.append(band_noise(n, fs, band, rng) * env * coda)
    pos = sides[0]
    neg = sides[0][::-1] if symmetric else sides[1][::-1]
    g = np.where(taxis >= 0, pos, neg)
    if direct:
        # band-limited pulse: zero-phase filtered spike at ±td
        spike = np.zeros(n)
        k = int(round(td * fs))
        spike[mid + k] = 1.0
        spike[mid - k] = 1.0
        pulse = sosfiltfilt(butter(4, band, "bandpass", fs=fs, output="sos"), spike)
        g = g + direct * pulse / np.abs(pulse).max() * np.abs(g).max()
    return g / np.abs(g).max()


def stretch(x, taxis, dvv):
    """Homogeneous velocity change of *dvv* percent: ``x(t (1 + dvv/100))``.

    A velocity increase (``dvv > 0``) makes every arrival earlier by
    ``t · dv/v``. Cubic-spline interpolation; works on 1-D (one trace) or
    2-D arrays (one row per trace, *dvv* scalar or one value per row).
    """
    x = np.asarray(x, dtype=float)
    if x.ndim == 1:
        # beyond the lag axis (stretched outside) → 0
        return _nan0(CubicSpline(taxis, x, extrapolate=False)(
            taxis * (1 + float(dvv) / 100.0)))
    dv = np.broadcast_to(np.asarray(dvv, dtype=float), (x.shape[0],))
    return np.array([stretch(r, taxis, d) for r, d in zip(x, dv)])


def _nan0(x):
    return np.where(np.isfinite(x), x, 0.0)


def shift(x, fs, dt):
    """Delay *x* by *dt* seconds (``x(t - dt)``), exactly (Fourier)."""
    x = np.asarray(x, dtype=float)
    n = x.shape[-1]
    nf = 2 * n
    f = np.fft.rfftfreq(nf, 1 / fs)
    X = np.fft.rfft(x, nf)
    return np.fft.irfft(X * np.exp(-2j * np.pi * f * dt), nf)[..., :n]


def add_noise(x, taxis, snr, band=(0.1, 1.0), window=None, seed=None,
              envelope=None):
    """Add band-limited noise so that ``std(signal)/std(noise) = snr``
    inside the lag *window* ``(min, max)`` (both sides; default: the whole
    axis). *envelope* (array) shapes the noise (default flat).
    ``snr=None`` or ``inf`` returns *x* unchanged.
    """
    if snr is None or np.isinf(snr):
        return np.array(x, dtype=float)
    x = np.asarray(x, dtype=float)
    fs = 1.0 / (taxis[1] - taxis[0])
    rng = _rng(seed)
    sel = (np.ones(taxis.size, bool) if window is None
           else (np.abs(taxis) >= window[0]) & (np.abs(taxis) <= window[1]))
    flat = x.reshape(-1, taxis.size)
    out = []
    for row in flat:
        n = band_noise(taxis.size, fs, band, rng)
        if envelope is not None:
            n = n * envelope
        out.append(row + n * row[sel].std() / n[sel].std() / snr)
    return np.array(out).reshape(x.shape)


def spectral_tilt(x, fs, tilt, f0=None, band=None):
    """Multiply the spectrum by ``(f/f0)^tilt`` (zero phase: no delay).

    A model of a change of the noise source spectrum. ``f0`` defaults to the
    centre of *band* (or to 1 Hz).
    """
    x = np.asarray(x, dtype=float)
    n = x.shape[-1]
    f = np.fft.rfftfreq(n, 1 / fs)
    f0 = f0 or (np.sqrt(band[0] * band[1]) if band else 1.0)
    w = np.where(f > 0, (np.maximum(f, f[1]) / f0) ** tilt, 0.0)
    return np.fft.irfft(np.fft.rfft(x) * w, n)


def ccf_series(reference, taxis, times, dvv, snr=None, band=(0.1, 1.0),
               window=None, tilt=None, clock=None, noise_envelope=None,
               seed=0):
    """Daily CCFs built from a reference: what MSNoise would read as stacks.

    Row ``i`` = ``shift(spectral_tilt(stretch(reference, dvv[i]), tilt[i]),
    clock[i]) + noise(snr)``.

    :param reference: 1-D reference CCF on *taxis*.
    :param times: row labels (dates).
    :param dvv: dv/v per row (percent), e.g. from :func:`scenario`.
    :param snr: signal-to-noise ratio in *window* (scalar, per row, or None).
    :param tilt: spectral tilt per row (None = none).
    :param clock: time shift per row in seconds (None = none).
    :returns: :class:`xarray.DataArray` ``(times, taxis)`` named ``CCF``,
        with the truth in ``attrs`` and as coordinates ``dvv``, ``tilt``,
        ``clock``.
    """
    import xarray as xr
    rng = _rng(seed)
    times = pd.to_datetime(np.asarray(times))
    n = len(times)
    fs = 1.0 / (taxis[1] - taxis[0])
    dvv = np.broadcast_to(np.asarray(dvv, float), (n,))
    tilt_ = np.zeros(n) if tilt is None else np.broadcast_to(np.asarray(tilt, float), (n,))
    clock_ = np.zeros(n) if clock is None else np.broadcast_to(np.asarray(clock, float), (n,))
    snr_ = np.broadcast_to(np.asarray(np.inf if snr is None else snr, float), (n,))
    rows = []
    for i in range(n):
        r = stretch(reference, taxis, dvv[i])
        if tilt_[i]:
            r = spectral_tilt(r, fs, tilt_[i], band=band)
        if clock_[i]:
            r = shift(r, fs, clock_[i])
        r = add_noise(r, taxis, snr_[i], band=band, window=window, seed=rng,
                      envelope=noise_envelope)
        rows.append(r)
    return xr.DataArray(
        np.array(rows), dims=("times", "taxis"),
        coords={"times": times.values, "taxis": taxis,
                "dvv": ("times", np.array(dvv)), "tilt": ("times", np.array(tilt_)),
                "clock": ("times", np.array(clock_))},
        name="CCF", attrs={"units_dvv": "percent", "band": list(band)})


# ── raw ambient-noise records ────────────────────────────────────────────

def ambient_records(stations, days, fs=20.0, band=(0.1, 1.0), dvv=0.0,
                    velocity=2.0, decay=20.0, maxlag=60.0, local_snr=None,
                    transients=0, transient_amp=50.0, clock=None,
                    source_tilt=None, seed=0, network="SY", channel="HHZ",
                    location="00"):
    r"""Raw records whose cross-correlations converge to known functions.

    Each station pair ``(a, b)`` gets its own white noise source
    :math:`s_{ab}`, recorded directly at ``a`` and through the two-sided
    Green's function :math:`h_{ab}` at ``b``:

    .. math::

        r_a \mathrel{+}= s_{ab}, \qquad r_b \mathrel{+}= s_{ab} * h_{ab}

    The sources are independent, so the cross-correlation
    :math:`\sum_t r_a(t)\, r_b(t+\tau)` converges to :math:`h_{ab}(\tau)`
    (band-limited by the processing) and every other term averages out. It
    is a statistical model (not wave propagation in a medium), chosen
    because the answer is exact: ``truth["gf"][(a, b)]``. The Green's
    functions have a direct arrival at ``±distance/velocity`` and an
    exponentially decaying coda (:func:`greens_function`). On day ``d``
    they are stretched by ``dvv[d]``.

    :param stations: ``{"STA": (x_km, y_km)}``.
    :param days: list of dates.
    :param dvv: dv/v per day (percent), scalar or list.
    :param local_snr: incoherent local noise per station: std(record) /
        std(local noise). None = none.
    :param transients: number of "earthquakes" per day (large wave trains
        reaching all stations within 10 s).
    :param clock: ``{"STA": seconds}`` timing error (the record is delayed).
    :param source_tilt: spectral tilt of the sources per day (list), a
        model of a seasonal source change (no dv/v).
    :returns: ``(streams, truth)``: ``{date: obspy.Stream}`` and a dict:
        ``taxis``, ``gf`` (``{(a, b): h_ab}``, with ``(b, a)`` the time
        reverse), ``dvv`` per day, ``days``, ``stations``, ``band``.
    """
    from obspy import Stream, Trace, UTCDateTime
    from scipy.signal import fftconvolve
    if band[1] >= 0.45 * fs:
        raise ValueError(f"band {band} too close to the Nyquist frequency "
                         f"of fs={fs} Hz")
    rng = _rng(seed)
    names = list(stations)
    days = pd.to_datetime(list(days))
    dvv = np.broadcast_to(np.asarray(dvv, float), (len(days),))
    tilt = (np.zeros(len(days)) if source_tilt is None
            else np.broadcast_to(np.asarray(source_tilt, float), (len(days),)))
    taxis = lag_axis(maxlag, fs)
    mid = taxis.size // 2
    pairs = [(a, b) for i, a in enumerate(names) for b in names[i + 1:]]
    gf = {}
    for a, b in pairs:
        d = np.hypot(*(np.subtract(stations[a], stations[b])))
        gf[(a, b)] = greens_function(taxis, band, distance=d, velocity=velocity,
                                     decay=decay, seed=rng)
        gf[(b, a)] = gf[(a, b)][::-1]
    nday = int(round(86400 * fs))
    pad = taxis.size
    src_band = (band[0] * 0.5, min(band[1] * 2, 0.45 * fs))
    streams = {}
    for i, day in enumerate(days):
        rec = {s: np.zeros(nday) for s in names}
        for a, b in pairs:
            src = band_noise(nday + 2 * pad, fs, src_band, rng)
            if tilt[i]:
                src = spectral_tilt(src, fs, tilt[i], band=band)
            h = stretch(gf[(a, b)], taxis, dvv[i])
            h = h / np.sqrt(np.sum(h ** 2))       # every source: same power
            rec[a] += src[pad:pad + nday]
            # two-sided h: output sample t = sum_k src(t - k) h(k), k = -mid..mid
            rec[b] += fftconvolve(src, h, mode="full")[pad + mid:pad + mid + nday]
        if transients:
            for _ in range(int(transients)):
                n_tr = int(300 * fs)
                t0 = rng.integers(0, nday - n_tr - int(10 * fs))
                burst = band_noise(n_tr, fs, band, rng) * np.exp(
                    -np.arange(n_tr) / (60 * fs))
                for b in names:
                    j0 = t0 + int(rng.uniform(0, 10) * fs)
                    rec[b][j0:j0 + n_tr] += transient_amp * rec[b].std() * burst
        st = Stream()
        for b in names:
            r = rec[b]
            if local_snr:
                r = r + band_noise(nday, fs, band, rng) * r.std() / local_snr
            if clock and clock.get(b):
                r = shift(r, fs, clock[b])
            tr = Trace(r.astype(np.float32))
            tr.stats.network, tr.stats.station = network, b
            tr.stats.location, tr.stats.channel = location, channel
            tr.stats.sampling_rate = fs
            tr.stats.starttime = UTCDateTime(day.to_pydatetime())
            st.append(tr)
        streams[day] = st
    truth = {"taxis": taxis, "gf": gf, "dvv": np.array(dvv), "days": days,
             "stations": dict(stations), "velocity": velocity, "band": band}
    return streams, truth


def write_sds(streams, root):
    """Write ``{date: Stream}`` as an SDS archive under *root* (one file per
    channel and day: ``YEAR/NET/STA/CHAN.D/NET.STA.LOC.CHAN.D.YEAR.JDAY``)."""
    import os
    paths = []
    for st in streams.values():
        for tr in st:
            s = tr.stats
            t = s.starttime
            d = os.path.join(root, f"{t.year}", s.network, s.station, f"{s.channel}.D")
            os.makedirs(d, exist_ok=True)
            fn = os.path.join(d, f"{s.network}.{s.station}.{s.location}.{s.channel}"
                                 f".D.{t.year}.{t.julday:03d}")
            tr.write(fn, format="MSEED", encoding="FLOAT32")
            paths.append(fn)
    return paths
