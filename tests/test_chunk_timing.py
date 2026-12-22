"""Days made of several chunks (gaps, time tears, digitiser restarts): every
chunk keeps its own sub-sample time and none is lost, on both input paths."""
import types

import numpy as np
import pytest
from obspy import Stream, Trace, UTCDateTime

import msnoise.core.preprocessing as P
import msnoise.core.stations as S
from msnoise.core.preprocessing import apply_preprocessing_to_stream

T0 = UTCDateTime(2020, 6, 1)
FS = 100.0


def _params():
    return types.SimpleNamespace(
        preprocess=types.SimpleNamespace(
            preprocess_highpass=0.01, preprocess_lowpass=8.0, cc_sampling_rate=20.0,
            preprocess_taper_length=20.0, preprocess_max_gap=10.0,
            resampling_method="Decimate", remove_response=False,
            response_prefilt=(0.005, 0.006, 30.0, 35.0), rotate_to_zne=False,
            preprocess_components=["Z"]),
        global_=types.SimpleNamespace(response_path="inventory"))


def _ground(t):
    """A band-limited ground motion known at any time *t* (s)."""
    rng = np.random.default_rng(3)
    f, p = rng.uniform(0.2, 4.0, 40), rng.uniform(0, 2 * np.pi, 40)
    return 1e4 * np.sum(np.sin(2 * np.pi * f[:, None] * t + p[:, None]), axis=0)


def _chunk(start, npts, rate=FS, dtype=np.int32):
    t = start + np.arange(npts) / FS
    return Trace(np.round(_ground(t)).astype(dtype), header=dict(
        network="XX", station="AAA", location="00", channel="HHZ",
        sampling_rate=rate, starttime=T0 + start))


def _archive(monkeypatch, stream):
    f = types.SimpleNamespace(sta="AAA", chan="HHZ", data_source_id=None, path="p", file="f")
    monkeypatch.setattr(P, "connect", lambda: types.SimpleNamespace(close=lambda: None))
    monkeypatch.setattr(P, "get_data_availability", lambda *a, **k: [f])
    monkeypatch.setattr(P, "get_waveform_path", lambda db, f: f.file)
    monkeypatch.setattr(S, "get_default_data_source", lambda db: None)
    monkeypatch.setattr(P, "read", lambda fn, **k: stream.copy())
    return P.preprocess(["XX.AAA.00"], ["Z"], "2020-06-01", _params())


def _run(path, monkeypatch, stream):
    if path == "archive":
        return _archive(monkeypatch, stream)
    return apply_preprocessing_to_stream(stream.copy(), _params())


def _delay_ms(tr, t1, t2):
    """Delay (ms) of *tr* against the true ground motion in [t1, t2]."""
    w = tr.slice(T0 + t1, T0 + t2)
    t = w.stats.starttime - T0 + np.arange(w.stats.npts) * w.stats.delta
    # one Gauss-Newton step: d(t) = g(t - tau) => g - d = tau * g'
    g, dg = _ground(t), (_ground(t + 1e-4) - _ground(t - 1e-4)) / 2e-4
    return 1e3 * np.sum((g - w.data) * dg) / np.sum(dg ** 2)


@pytest.mark.parametrize("path", ["archive", "fdsn"])
@pytest.mark.parametrize("gap", [3.0, 60.0])
def test_chunk_after_gap_keeps_its_sub_sample_time(monkeypatch, path, gap):
    off = 0.004                                   # 0.4 sample at 100 Hz
    st = Stream([_chunk(0.0, 60000), _chunk(600.0 + gap + off, 60000)])
    out = _run(path, monkeypatch, st)
    assert out[-1].stats.endtime > T0 + 1190      # the second chunk is there
    assert abs(_delay_ms(out[0], 100, 500)) < 0.05
    assert abs(_delay_ms(out[-1], 750, 1100)) < 0.05


@pytest.mark.parametrize("path", ["archive", "fdsn"])
def test_header_rates_that_differ_do_not_lose_the_day(monkeypatch, path):
    st = Stream([_chunk(0.0, 60000), _chunk(600.0, 60000, rate=100.00001)])
    out = _run(path, monkeypatch, st)
    assert out and out[0].stats.starttime < T0 + 1
    assert out[-1].stats.endtime > T0 + 1190


@pytest.mark.parametrize("path", ["archive", "fdsn"])
def test_contiguous_chunks_are_joined(monkeypatch, path):
    st = Stream([_chunk(0.0, 60000), _chunk(600.0, 60000)])
    out = _run(path, monkeypatch, st)
    assert len(out) == 1
    assert np.std(out[0].slice(T0 + 590, T0 + 610).data) == pytest.approx(
        np.std(_ground(np.arange(590, 610, 0.05))), rel=0.02)
