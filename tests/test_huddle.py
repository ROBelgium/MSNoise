"""Huddle tests (msnoise.core.huddle) on synthetic co-located sensors."""
import numpy as np
import pytest

from msnoise.core import huddle as hd

FS = 1.0
NPTS = 3 * 86400
F0, H0 = 1 / 120.0, 0.707
ZEROS = [0j, 0j]


def _poles(f0=F0, h=H0):
    w0 = 2 * np.pi * f0
    p = w0 * (-h + 1j * np.sqrt(1 - h ** 2))
    return [p, p.conjugate()]


def _ground(rng, n=NPTS):
    """Common ground velocity: microseism-like bump + red background."""
    f = np.fft.rfftfreq(n, 1 / FS)
    amp = 1.0 / (1 + (f / 0.02) ** 2) ** 0.5 + 3 * np.exp(-((f - 0.17) / 0.05) ** 2)
    amp[0] = 0
    # scaled so that the ground motion is 10-100x the self-noise PSD in band
    amp *= 4.0 * np.sqrt(n)
    return f, (rng.standard_normal(f.size) + 1j * rng.standard_normal(f.size)) * amp


def _record(f, S, gain, f0, h, sigma, rng, n=NPTS):
    H = hd.paz_response(f, ZEROS, _poles(f0, h), gain, 1.0)
    x = np.fft.irfft(S * H, n)
    return x + sigma * rng.standard_normal(n), H


def _batch(n_sens=4, seed=0):
    rng = np.random.default_rng(seed)
    f, S = _ground(rng)
    gains = 1.0 + 0.1 * rng.standard_normal(n_sens)
    gains[0] = 1.0
    f0s = F0 * (1 + 0.05 * rng.standard_normal(n_sens))
    f0s[0] = F0
    hs = H0 * (1 + 0.05 * rng.standard_normal(n_sens))
    hs[0] = H0
    sig = 0.5 * (1 + 0.5 * rng.random(n_sens))
    xs = [_record(f, S, gains[i], f0s[i], hs[i], sig[i], rng)[0] for i in range(n_sens)]
    return np.vstack(xs), dict(gain=gains, f0=f0s, h=hs, sigma=sig)


def test_cross_spectra_density_scaling():
    rng = np.random.default_rng(1)
    x = 2.0 * rng.standard_normal((1, 86400))
    f, P, _ = hd.cross_spectra(x, FS, window=14400, nperseg=1800)
    psd = np.nanmedian(np.real(P[:, 5:-5, 0, 0]))
    assert psd == pytest.approx(2 * 4.0 / FS, rel=0.05)


@pytest.mark.parametrize("method", ["sleeman", "factor"])
def test_selfnoise_recovered(method):
    x, truth = _batch(5)
    f, P, _ = hd.cross_spectra(x, FS, window=14400, nperseg=3600)
    band = (f > 0.01) & (f < 0.3)
    true = 2 * truth["sigma"] ** 2 / FS
    # per-window estimates from 7 averages are biased low (ratio of noisy
    # spectra); 1/8-octave averaging of the cross-spectra removes it
    raw = np.nanmedian(np.nanmedian(hd.selfnoise(P, method), 0)[band], 0)
    assert np.all(raw < 0.9 * true)
    Ps = hd.fsmooth(f, P, 1 / 8)
    per_win = np.nanmedian(np.nanmedian(hd.selfnoise(Ps, method), 0)[band], 0)
    mean = np.nanmedian(hd.selfnoise(Ps.mean(0), method)[band], 0)
    tol = 0.03 if method == "sleeman" else 0.1
    np.testing.assert_allclose(mean, true, rtol=tol)
    np.testing.assert_allclose(per_win, true, rtol=tol)


def test_sleeman_exact_three_channel():
    x, truth = _batch(3, seed=2)
    f, P, _ = hd.cross_spectra(x, FS, window=14400, nperseg=3600)
    Pm = hd.fsmooth(f, P, 1 / 8).mean(0)
    band = (f > 0.01) & (f < 0.3)
    for i, (j, k) in enumerate([(1, 2), (0, 2), (0, 1)]):
        n = np.nanmedian(hd.sleeman(Pm, i, j, k)[band])
        assert n == pytest.approx(2 * truth["sigma"][i] ** 2 / FS, rel=0.03)
    np.testing.assert_allclose(hd.selfnoise(Pm, "sleeman")[:, 0], hd.sleeman(Pm, 0, 1, 2))


@pytest.mark.parametrize("gain", [1.0, 1.01, 2.0, -1.0])
def test_two_sensor_noise_whatever_the_gain(gain):
    """P_ii - Re P_ij gave 20 dB too much for a gain difference of 1 %."""
    rng = np.random.default_rng(3)
    s = rng.normal(size=200000)
    x = np.vstack([s + 0.01 * rng.normal(size=s.size),
                   gain * (s + 0.01 * rng.normal(size=s.size))])
    f, P, _ = hd.cross_spectra(x, 1.0, window=20000, nperseg=1000)
    n = np.nanmedian(hd.selfnoise(P.mean(0), "coherence"), 0)
    np.testing.assert_allclose(10 * np.log10(n / [2e-4, 2e-4 * gain ** 2]), 0, atol=0.5)


def test_two_sensors_with_different_corners():
    """The phase difference varies within the smoothed band: 6 dB too much at 0.05-0.2 Hz."""
    rng, fs, n = np.random.default_rng(9), 5.0, 86400 * 5
    f = np.fft.rfftfreq(n, 1 / fs)

    def sensor(t0):
        w, w0 = 2j * np.pi * f, 2 * np.pi / t0
        return w ** 2 / (w ** 2 + 2 * 0.707 * w0 * w + w0 ** 2)
    S = np.fft.rfft(rng.normal(size=n))
    x = np.array([np.fft.irfft(S * sensor(t0), n) for t0 in (120, 30)])
    x += 0.003 * rng.normal(size=x.shape)
    r = hd._estimate(x, fs, 14400.0, 0.5, 8192, 1 / 8, "sleeman", (0.1, 0.2))
    band = (r["f"] > 0.05) & (r["f"] < 0.2)
    db = 10 * np.log10(np.nanmedian(r["noise_mean"][band], 0) / (2 * 0.003 ** 2 / fs))
    np.testing.assert_allclose(db, 0, atol=1.5)


def test_coherence_matches_sleeman_for_equal_responses():
    rng = np.random.default_rng(3)
    f, S = _ground(rng)
    x = np.vstack([_record(f, S, 1.0, F0, H0, 0.5, rng)[0] for _ in range(3)])
    fr, P, _ = hd.cross_spectra(x, FS, window=14400, nperseg=3600)
    P = hd.fsmooth(fr, P, 1 / 8)
    band = (fr > 0.01) & (fr < 0.3)
    a = np.nanmedian(np.nanmedian(hd.selfnoise(P, "sleeman"), 0)[band], 0)
    b = np.nanmedian(np.nanmedian(hd.selfnoise(P, "coherence"), 0)[band], 0)
    np.testing.assert_allclose(a, b, rtol=0.15)


@pytest.mark.parametrize("method", ["sleeman", "factor"])
def test_relative_response_and_gain(method):
    x, truth = _batch(4)
    f, P, _ = hd.cross_spectra(x, FS, window=14400, nperseg=3600)
    P = hd.fsmooth(f, P, 1 / 8)
    rr = np.nanmedian(hd.relative_response(P, 0, method).real, 0) \
        + 1j * np.nanmedian(hd.relative_response(P, 0, method).imag, 0)
    band = (f > 0.006) & (f < 0.25)
    for i in range(1, 4):
        true = hd.paz_response(f, ZEROS, _poles(truth["f0"][i], truth["h"][i]), truth["gain"][i]) \
            / hd.paz_response(f, ZEROS, _poles(), 1.0)
        err = np.abs(rr[band, i]) / np.abs(true[band]) - 1
        assert abs(np.nanmedian(err)) < 0.01 and np.nanquantile(np.abs(err), 0.95) < 0.03
        ph = np.abs(np.angle(rr[band, i] / true[band], deg=True))
        assert np.nanmedian(ph) < 0.5 and np.nanquantile(ph, 0.95) < 2.0
    g = hd.relative_gain(f, P, 0, method=method)["coherent"]
    np.testing.assert_allclose(np.nanmedian(g, 0)[1:], truth["gain"][1:], rtol=0.02)


def test_fit_paz_recovers_corner_damping_gain():
    x, truth = _batch(4, seed=5)
    f, P, _ = hd.cross_spectra(x, FS, window=14400, nperseg=3600)
    P = hd.fsmooth(f, P, 1 / 8)
    rr = hd.relative_response(P, 0)
    rel = np.nanmedian(rr.real, 0) + 1j * np.nanmedian(rr.imag, 0)
    coh = np.nanmedian(hd.coherence(P)[..., 0, 1], 0)
    band = (f > 0.004) & (f < 0.25)
    href = hd.paz_response(f, ZEROS, _poles(), 1.0)
    for i in range(1, 4):
        fit = hd.fit_paz(f[band], rel[band, i] * href[band], ZEROS, _poles(),
                         weights=coh[band] / (1 - coh[band] + 1e-6), gain0=1.0)
        assert fit["f0"] == pytest.approx(truth["f0"][i], rel=0.01)
        assert fit["h"] == pytest.approx(truth["h"][i], rel=0.02)
        assert fit["gain"] == pytest.approx(truth["gain"][i], rel=0.01)
        assert all(np.isfinite(v) and v > 0 for v in fit["ci99"].values())
        assert abs(fit["delay"]) < 0.05


def test_fit_paz_recovers_delay():
    f = np.linspace(0.003, 0.3, 400)
    true = hd.paz_response(f, ZEROS, _poles(F0 * 1.03, 0.69), 1.02) * np.exp(-2j * np.pi * f * 1.08)
    fit = hd.fit_paz(f, true, ZEROS, _poles(), gain0=1.0)
    assert fit["delay"] == pytest.approx(1.08, abs=1e-4)
    assert fit["f0"] == pytest.approx(F0 * 1.03, rel=1e-4)
    assert fit["gain"] == pytest.approx(1.02, rel=1e-4)


def test_batch_stats_flags_outlier():
    import pandas as pd
    t = pd.DataFrame({"gain": [1.0, 1.01, 0.99, 1.0, 1.3], "f0": [1, 1, 1.01, 0.99, 1.0],
                      "h": [0.7] * 5}, index=list("abcde"))
    summ, tab = hd.batch_stats(t)
    assert tab["outlier"].tolist() == [False, False, False, False, True]
    assert summ.loc["gain", "n"] == 5


def test_orientation_and_rotation():
    rng = np.random.default_rng(7)
    f, Sn = _ground(rng)
    _, Se = _ground(rng)
    n = np.fft.irfft(Sn, NPTS)
    e = np.fft.irfft(Se, NPTS)
    a = 3.0
    ni = n * np.cos(np.radians(a)) + e * np.sin(np.radians(a)) + 0.05 * rng.standard_normal(NPTS)
    ei = -n * np.sin(np.radians(a)) + e * np.cos(np.radians(a)) + 0.05 * rng.standard_normal(NPTS)
    az, c = hd.orientation(n, e, ni, ei, FS)
    assert az == pytest.approx(a, abs=0.05) and c > 0.99
    n2, e2 = hd.rotate_horizontals(ni, ei, az)
    assert np.corrcoef(n2, n)[0, 1] > 0.999


def _stream(n_sens=4, misalign=None, z_only=(), seed=11, days=2):
    from obspy import Stream, Trace, UTCDateTime
    rng = np.random.default_rng(seed)
    npts = days * 86400
    f, Sz = _ground(rng, npts)
    _, Sn = _ground(rng, npts)
    _, Se = _ground(rng, npts)
    st = Stream()
    misalign = misalign or {}
    for i in range(n_sens):
        sta = f"S{i}"
        sig = 0.3 + 0.1 * i
        H = hd.paz_response(f, ZEROS, _poles(), 1.0)
        z = np.fft.irfft(Sz * H, npts)
        nn = np.fft.irfft(Sn * H, npts)
        ee = np.fft.irfft(Se * H, npts)
        a = np.radians(misalign.get(i, 0.0))
        ni, ei = nn * np.cos(a) + ee * np.sin(a), -nn * np.sin(a) + ee * np.cos(a)
        chans = {"Z": z} if i in z_only else {"Z": z, "1": ni, "2": ei}
        for c, x in chans.items():
            tr = Trace((x + sig * rng.standard_normal(npts)).astype("float64"))
            tr.stats.update(dict(network="XX", station=sta, location="", channel=f"HH{c}",
                                 sampling_rate=FS, starttime=UTCDateTime(2024, 1, 1)))
            st += tr
    return st


def test_huddle_end_to_end_alignment_and_mixed_batch():
    st = _stream(4, misalign={1: 4.0, 2: -2.5}, z_only=(3,))
    ds = hd.huddle(st, window=14400, nperseg=3600)
    assert list(ds.sensor.values) == ["XX.S0.", "XX.S1.", "XX.S2.", "XX.S3."]
    assert ds.azimuth.sel(sensor="XX.S1.").item() == pytest.approx(4.0, abs=0.1)
    assert ds.azimuth.sel(sensor="XX.S2.").item() == pytest.approx(-2.5, abs=0.1)
    band = (ds.frequency > 0.01) & (ds.frequency < 0.3)
    med = ds.selfnoise.sel(quantile=0.5).where(band).median("frequency")
    # Z: 4 sensors; N/E: 3 sensors (S3 has Z only)
    for i in range(3):
        for c in "ZNE":
            assert med.sel(sensor=f"XX.S{i}.", component=c).item() == pytest.approx(
                2 * (0.3 + 0.1 * i) ** 2, rel=0.2)
    assert np.isnan(med.sel(sensor="XX.S3.", component="N").item())
    # without alignment, the misaligned sensors' horizontal self-noise leaks
    raw = hd.huddle(st, window=14400, nperseg=3600, align=False)
    leak = raw.selfnoise.sel(quantile=0.5, sensor="XX.S1.", component="N").where(band).median()
    assert leak.item() > 1.3 * med.sel(sensor="XX.S1.", component="N").item()
    g = ds.gain_coherent.sel(stat="median", component="Z")
    np.testing.assert_allclose(g.values, 1.0, rtol=0.02)


def test_huddle_needs_common_rate():
    st = _stream(3, days=1)
    st[0].stats.sampling_rate = 2.0
    with pytest.raises(ValueError):
        hd.huddle(st)


def test_fit_batch_and_plots(tmp_path):
    import matplotlib
    matplotlib.use("Agg")
    from msnoise.plots.huddle import plot_relative, plot_selfnoise
    st = _stream(4, days=2)
    ds = hd.huddle(st, window=14400, nperseg=3600, components="Z")
    table, (summ, flagged) = hd.fit_batch(ds, paz=(ZEROS, _poles()), fmin=0.005, fmax=0.25,
                                          coh_min=0.5)
    assert len(table) == 4
    np.testing.assert_allclose(table["f0"].astype(float), F0, rtol=0.02)
    np.testing.assert_allclose(table["gain"].astype(float), 1.0, rtol=0.02)
    assert not flagged["outlier"].any()
    plot_selfnoise(ds, show=False, outfile=tmp_path / "sn.png")
    plot_relative(ds, show=False, outfile=tmp_path / "rel.png")
    assert (tmp_path / "sn.png").stat().st_size > 0


def test_polarity_flip_even_window_count():
    st = _stream(3, days=2)
    for tr in st.select(station="S2", channel="HHZ"):
        tr.data = -tr.data
    # 2 days, 4 h windows, 50 % overlap -> 11 windows; drop one: even count
    st.trim(st[0].stats.starttime, st[0].stats.starttime + 2 * 86400 - 7200)
    ds = hd.huddle(st, window=14400, nperseg=3600, components="Z")
    assert ds.polarity.sel(sensor="XX.S2.", component="Z").item() == -1
    band = (ds.frequency > 0.01) & (ds.frequency < 0.25)
    ph = np.abs(ds.rel_phase.sel(sensor="XX.S2.", component="Z").where(band))
    assert float(ph.max()) < 5.0
    g = ds.gain_coherent.sel(sensor="XX.S2.", component="Z", stat="median").item()
    assert g == pytest.approx(1.0, rel=0.02)


def test_one_horizontal_reversed_is_flipped_not_rotated():
    st = _stream(3, days=2, misalign={1: 2.0})
    for tr in st.select(station="S1", channel="HH2"):
        tr.data = -tr.data
    ds = hd.huddle(st, window=14400, nperseg=3600)
    assert ds.polarity.sel(sensor="XX.S1.", component="E").item() == -1
    assert ds.azimuth.sel(sensor="XX.S1.").item() == pytest.approx(2.0, abs=0.1)


def test_subsample_start_offset_is_corrected():
    st = _stream(3, days=2, misalign=None)
    # S1 recorded the same signal but its samples are stamped 0.4 s late
    from msnoise.core.huddle import _delay
    for tr in st.select(station="S1"):
        tr.data = _delay(tr.data.astype(float), -0.4, FS)
        tr.stats.starttime += 0.4
    ds = hd.huddle(st, window=14400, nperseg=3600, components="Z")
    # common start = S1's (latest); nearest samples of S0 and S2 are 0.4 s early
    assert ds.start_offset.sel(sensor="XX.S1.").item() == 0.0
    assert ds.start_offset.sel(sensor="XX.S0.").item() == pytest.approx(-0.4, abs=1e-6)
    band = (ds.frequency > 0.01) & (ds.frequency < 0.25)
    ph = ds.rel_phase.sel(sensor="XX.S1.", component="Z").where(band)
    assert float(np.abs(ph).max()) < 2.0


def test_gap_in_one_horizontal_does_not_leak_through_rotation():
    from obspy.core.inventory import Channel, Inventory, Network, Station
    from obspy import UTCDateTime
    st = _stream(3, days=2)
    t0 = UTCDateTime(2024, 1, 1)
    stations = []
    for i in range(3):
        az = 30.0 if i == 1 else 0.0
        chans = [Channel(code=c, location_code="", latitude=0, longitude=0, elevation=0,
                         depth=0, azimuth=a, dip=d, sample_rate=FS, start_date=t0)
                 for c, a, d in (("HHZ", 0, -90), ("HH1", az, 0), ("HH2", az + 90, 0))]
        stations.append(Station(f"S{i}", 0, 0, 0, channels=chans, start_date=t0))
    inv = Inventory(networks=[Network("XX", stations=stations)], source="test")
    # S1 truly at 30 deg: re-record its horizontals so the inventory is right
    n1 = st.select(station="S1", channel="HH1")[0]
    e1 = st.select(station="S1", channel="HH2")[0]
    a = np.radians(30.0)
    n, e = n1.data.copy(), e1.data.copy()
    n1.data, e1.data = n * np.cos(a) + e * np.sin(a), -n * np.sin(a) + e * np.cos(a)
    # gap of 3 h in S1's channel 1
    n1.data = np.ma.masked_array(n1.data, mask=np.zeros(n1.data.size, bool))
    n1.data.mask[40000:50800] = True
    ds = hd.huddle(st, inventory=inv, window=14400, nperseg=3600)
    assert ds.azimuth.sel(sensor="XX.S1.").item() == pytest.approx(0.0, abs=0.2)
    band = (ds.frequency > 0.01) & (ds.frequency < 0.25)
    med = ds.selfnoise_mean.sel(component="E", sensor="XX.S1.").where(band).median().item()
    assert med == pytest.approx(2 * 0.4 ** 2, rel=0.25)


def test_two_sensors_warn(caplog):
    import logging
    st = _stream(2, days=1)
    for tr in st.select(station="S1"):
        tr.data = 1.3 * tr.data
    with caplog.at_level(logging.WARNING, logger="msnoise.huddle"):
        hd.huddle(st, window=14400, nperseg=3600, components="Z")
    assert any("mean noise of the two" in r.message and "gain 1.29" in r.message for r in caplog.records)


def test_reference_lacking_a_component(caplog):
    import logging
    st = _stream(4, days=1, z_only=(0,))
    with caplog.at_level(logging.WARNING, logger="msnoise.huddle"):
        ds = hd.huddle(st, window=14400, nperseg=3600)
    assert ds.rel_reference.sel(component="N").item() == "XX.S1."
    assert ds.rel_reference.sel(component="Z").item() == "XX.S0."
    assert any("lacks this component" in r.message for r in caplog.records)
