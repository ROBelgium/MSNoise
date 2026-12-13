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
