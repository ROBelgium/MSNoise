"""preprocess.rotate_to_zne: components of a misoriented sensor are rotated
to Z, N, E with the channel azimuths of the StationXML."""
from types import SimpleNamespace

import numpy as np
from obspy import Stream, Trace, UTCDateTime
from obspy.core.inventory import Channel, Inventory, Network, Station

from msnoise.core.preprocessing import apply_preprocessing_to_stream


def _inventory(az_n):
    t0 = UTCDateTime(2020, 1, 1)
    chans = [Channel(code=c, location_code="00", latitude=0, longitude=0, elevation=0,
                     depth=0, azimuth=az, dip=dip, sample_rate=20.0, start_date=t0)
             for c, az, dip in (("HHZ", 0, -90), ("HHN", az_n, 0), ("HHE", az_n + 90, 0))]
    return Inventory(networks=[Network("XX", stations=[Station(
        "AAA", 0, 0, 0, channels=chans, start_date=t0)])], source="test")


def _params(rotate):
    return SimpleNamespace(
        preprocess=SimpleNamespace(
            preprocess_highpass=0.05, preprocess_lowpass=8.0, cc_sampling_rate=20.0,
            preprocess_taper_length=20.0, preprocess_max_gap=10.0,
            resampling_method="Decimate", remove_response=False,
            response_prefilt=(0.005, 0.006, 30.0, 35.0), rotate_to_zne=rotate),
        global_=SimpleNamespace(response_path="inventory"))


def test_rotate_to_zne_recovers_true_components():
    rng = np.random.default_rng(0)
    n = 20 * 600
    true_n, true_e, z = (rng.standard_normal(n) for _ in range(3))
    a = np.radians(30.0)                       # sensor N axis at azimuth 30°
    rec_n = true_n * np.cos(a) + true_e * np.sin(a)
    rec_e = true_e * np.cos(a) - true_n * np.sin(a)
    t0 = UTCDateTime(2020, 6, 1)

    def stream():
        return Stream([Trace(d.astype(np.float32), header=dict(
            network="XX", station="AAA", location="00", channel=c,
            sampling_rate=20.0, starttime=t0)) for c, d in
            (("HHZ", z), ("HHN", rec_n), ("HHE", rec_e))])

    inv = _inventory(30.0)
    out = apply_preprocessing_to_stream(stream(), _params(True), responses=inv)
    ref = apply_preprocessing_to_stream(Stream([Trace(d.astype(np.float32), header=dict(
        network="XX", station="AAA", location="00", channel=c, sampling_rate=20.0,
        starttime=t0)) for c, d in (("HHZ", z), ("HHN", true_n), ("HHE", true_e))]),
        _params(False), responses=inv)
    for comp in "NE":
        a_ = out.select(component=comp)[0].data
        b_ = ref.select(component=comp)[0].data
        assert np.corrcoef(a_, b_)[0, 1] > 0.999
    # without the option the recorded (rotated) components are kept
    off = apply_preprocessing_to_stream(stream(), _params(False), responses=inv)
    assert np.corrcoef(off.select(component="N")[0].data,
                       ref.select(component="N")[0].data)[0, 1] < 0.95


def test_archive_path_applies_station_steps(monkeypatch):
    """preprocess() reads one component at a time: rotate_to_zne (and
    obs_clean) must run once the station's components are together."""
    import types
    import msnoise.core.preprocessing as P
    import msnoise.core.stations as S
    rng = np.random.default_rng(1)
    n = 20 * 600
    true_n, true_e, z = (rng.standard_normal(n) for _ in range(3))
    a = np.radians(30.0)
    rec = {"Z": z, "N": true_n * np.cos(a) + true_e * np.sin(a),
           "E": true_e * np.cos(a) - true_n * np.sin(a)}
    t0 = UTCDateTime(2020, 6, 1)
    files = [types.SimpleNamespace(sta="AAA", chan=f"HH{c}", data_source_id=None,
                                   path="p", file=c) for c in "ZNE"]
    monkeypatch.setattr(P, "connect", lambda: types.SimpleNamespace(close=lambda: None))
    monkeypatch.setattr(P, "get_data_availability", lambda *a, **k: files)
    monkeypatch.setattr(P, "get_waveform_path", lambda db, f: f.file)
    monkeypatch.setattr(S, "get_default_data_source", lambda db: None)
    monkeypatch.setattr(P, "read", lambda fn, **k: Stream([Trace(
        rec[fn].astype(np.float32), header=dict(network="XX", station="AAA", location="00",
                                                channel=f"HH{fn}", sampling_rate=20.0,
                                                starttime=t0))]))
    params = _params(True)
    params.preprocess.preprocess_components = ["Z", "N", "E"]
    called = []
    real = P.apply_station_steps
    monkeypatch.setattr(P, "apply_station_steps",
                        lambda st, *a, **k: called.append(len(st)) or real(st, *a, **k))
    out = P.preprocess(["XX.AAA.00"], ["Z", "N", "E"], "2020-06-01", params,
                       responses=_inventory(30.0))
    assert called == [3]
    ref = apply_preprocessing_to_stream(Stream([Trace(d.astype(np.float32), header=dict(
        network="XX", station="AAA", location="00", channel=c, sampling_rate=20.0,
        starttime=t0)) for c, d in (("HHZ", z), ("HHN", true_n), ("HHE", true_e))]),
        _params(False), responses=_inventory(30.0))
    for comp in "NE":
        assert np.corrcoef(out.select(component=comp)[0].data,
                           ref.select(component=comp)[0].data)[0, 1] > 0.999


def test_station_steps_empty_location_and_missing_metadata():
    """Location '' reaches the inventory lookup; a channel without metadata
    skips the day instead of crashing."""
    from msnoise.core.preprocessing import apply_station_steps
    rng = np.random.default_rng(2)
    n = 20 * 600
    t0 = UTCDateTime(2020, 6, 1)
    inv = _inventory(30.0)
    for net in inv:
        for sta in net:
            for ch in sta:
                ch.location_code = ""

    def st(loc):
        return Stream([Trace(rng.standard_normal(n).astype(np.float32), header=dict(
            network="XX", station="AAA", location=loc, channel=c, sampling_rate=20.0,
            starttime=t0)) for c in ("HHZ", "HHN", "HHE")])
    out = apply_station_steps(st(""), _params(True), responses=inv)
    assert len(out) == 3 and all(tr.stats.location == "--" for tr in out)
    out = apply_station_steps(st("10"), _params(True), responses=inv)   # no metadata
    assert len(out) == 0
