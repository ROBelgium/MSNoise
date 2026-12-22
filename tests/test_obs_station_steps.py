"""obs_clean inside the preprocessing: channels that do not start on the same
sample, and the water depth from the StationXML."""
import types

import numpy as np
import pytest
from obspy import Stream, Trace, UTCDateTime
from obspy.core.inventory import Channel, Inventory, Network, Station

from msnoise.core import obs_clean as oc
from msnoise.core import preprocessing as P

FS, N = 1.0, 86400
T0 = UTCDateTime(2020, 6, 1)


def _params(**kw):
    return types.SimpleNamespace(preprocess=types.SimpleNamespace(
        **{**dict(obs_clean=True, obs_clean_window=7200.0, obs_clean_fmax_tilt=0.1,
                  obs_clean_fmax_compliance=0.0, rotate_to_zne=False,
                  remove_response=False), **kw}))


def _red(rng, fc=0.05):
    f = np.fft.rfftfreq(N, 1 / FS)
    return np.fft.irfft(np.fft.rfft(rng.standard_normal(N)) / (1 + (f / fc) ** 4), N)


def _tr(x, chan, late=0, early=0):
    return Trace(x[late:len(x) - early].astype(np.float32), header=dict(
        network="XX", station="OBS", location="00", channel=chan,
        sampling_rate=FS, starttime=T0 + late / FS))


@pytest.mark.parametrize("late, early", [(0, 0), (1, 0), (0, 1)])
def test_horizontal_one_sample_shorter_still_cleans(late, early):
    rng = np.random.default_rng(1)
    h1, h2, sig = _red(rng), _red(rng), 0.05 * _red(rng)
    z = sig + 0.5 * h1
    st = Stream([_tr(z, "BHZ"), _tr(h1, "BH1", late, early), _tr(h2, "BH2")])
    out = P.apply_station_steps(st, _params()).select(component="Z")[0].data
    mid = slice(N // 10, -N // 10)
    assert np.var(out[mid] - sig[mid]) < 0.02 * np.var(z[mid] - sig[mid])


def test_water_depth_is_the_sensor_elevation(monkeypatch):
    """StationXML Depth is the burial below the sea floor, not water."""
    ch = [Channel(code=c, location_code="00", latitude=0, longitude=0, elevation=-1000.0,
                  depth=2.0, sample_rate=FS, start_date=UTCDateTime(2019, 1, 1))
          for c in ("BHZ", "BH1", "BH2")]
    inv = Inventory([Network("XX", [Station("OBS", 0, 0, -1000.0, channels=ch,
                                            start_date=UTCDateTime(2019, 1, 1))])], source="t")
    seen = []
    monkeypatch.setattr(oc, "clean_vertical",
                        lambda z, *a, depth_m=None, **k: seen.append(depth_m) or z)
    x = _red(np.random.default_rng(2))
    P.apply_station_steps(Stream([_tr(x, c) for c in ("BHZ", "BH1", "BH2")]),
                          _params(), responses=inv)
    assert seen == [1000.0]


def test_obs_clean_alone_loads_the_inventory():
    assert P.needs_inventory(_params())
    assert not P.needs_inventory(_params(obs_clean=False))


@pytest.mark.parametrize("az", [20.0, 110.0, 200.0, 340.0])
def test_tilt_direction_has_no_180_degree_ambiguity(az):
    rng = np.random.default_rng(3)
    tilt, a = _red(rng), np.radians(az)
    h1 = np.cos(a) * tilt + 0.05 * _red(rng)
    h2 = np.sin(a) * tilt + 0.05 * _red(rng)
    got = oc.tilt_direction(0.1 * tilt, h1, h2, fs=FS)[0]
    assert abs((got - az + 180) % 360 - 180) <= 2
