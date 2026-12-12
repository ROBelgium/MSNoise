"""FDSN path keeps one channel per component, like the local archive path."""
import types

import numpy as np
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
