"""FDSN path keeps one channel per component, like the local archive path."""
import types

import numpy as np
import pytest
from obspy import Stream, Trace, UTCDateTime


def test_fdsn_keeps_one_channel(monkeypatch):
    from msnoise.core import fdsn, preprocessing
    t0 = UTCDateTime("2020-01-01")
    raw = Stream([Trace(np.zeros(86400 * 2), header=dict(
        network="XX", station="AAA", location="", channel=ch,
        sampling_rate=fs, starttime=t0)) for ch, fs in (("BHZ", 2.0), ("HHZ", 4.0))])
    monkeypatch.setattr(fdsn, "fetch_raw_waveforms", lambda *a, **k: raw.copy())
    seen = []
    monkeypatch.setattr(preprocessing, "apply_preprocessing_to_stream",
                        lambda st, *a, **k: seen.append(sorted(tr.stats.channel for tr in st)) or st)
    params = types.SimpleNamespace(global_=types.SimpleNamespace(fdsn_min_coverage=0.5),
                                   preprocess=types.SimpleNamespace(preprocess_components="Z"))
    job = types.SimpleNamespace(pair="XX.AAA.--")
    st, done, failed = fdsn.fetch_and_preprocess(None, [job], "2020-01-01", params)
    assert seen == [["HHZ"]] and done == [job]


def test_fdsn_blank_location_finds_its_response(monkeypatch):
    """The StationXML knows the empty location as "", not "--": with
    remove_response every FDSN day of such stations failed."""
    from obspy.core.inventory import (Channel, Inventory, Network, Response, Station)
    from msnoise.core import fdsn
    t0, fs = UTCDateTime("2020-01-01"), 20.0
    resp = Response.from_paz(zeros=[0, 0], poles=[-0.037 + 0.037j, -0.037 - 0.037j],
                             stage_gain=1000.0, input_units="M/S", output_units="COUNTS")
    cha = Channel("BHZ", "", 0, 0, 0, 0, azimuth=0, dip=-90, sample_rate=fs,
                  start_date=t0 - 86400, response=resp)
    inv = Inventory([Network("XX", [Station("AAA", 0, 0, 0, channels=[cha],
                                            start_date=t0 - 86400)])], source="t")
    t = np.arange(int(3600 * fs)) / fs
    raw = Stream([Trace(1000.0 * np.sin(2 * np.pi * t), header=dict(
        network="XX", station="AAA", location="", channel="BHZ", sampling_rate=fs,
        starttime=t0))])
    monkeypatch.setattr(fdsn, "fetch_raw_waveforms", lambda *a, **k: raw.copy())
    params = types.SimpleNamespace(
        global_=types.SimpleNamespace(fdsn_min_coverage=0.01, response_path="x"),
        preprocess=types.SimpleNamespace(
            preprocess_components="Z", preprocess_highpass=0.01, preprocess_lowpass=8.0,
            cc_sampling_rate=fs, preprocess_taper_length=20.0, preprocess_max_gap=10.0,
            resampling_method="Decimate", remove_response=True,
            response_prefilt=(0.005, 0.006, 8.0, 9.0)))
    job = types.SimpleNamespace(pair="XX.AAA.--")
    st, done, failed = fdsn.fetch_and_preprocess(None, [job], "2020-01-01", params,
                                                 responses=inv)
    assert done == [job] and not failed
    assert st[0].stats.location == "--"
    # 1000 counts at 1 Hz over 1000 counts/(m/s): 1 m/s
    assert np.std(st[0].data[2000:-2000]) * np.sqrt(2) == pytest.approx(1, rel=0.02)
