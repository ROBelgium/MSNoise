"""Shared raw cache of FDSN/EIDA downloads (global.fdsn_keep_raw)."""
import numpy as np
from obspy import Stream, Trace, UTCDateTime

from msnoise.core.fdsn import _read_raw_cache, _write_raw_cache

T0 = UTCDateTime("2022-12-05")


def _tr(cha, t0, n, fs=50.0):
    return Trace(np.arange(n, dtype="int32"), header=dict(network="6N", station="CMA07", location="",
                                                          channel=cha, sampling_rate=fs, starttime=t0))


def test_cache_roundtrip_and_coverage(tmp_path):
    root = str(tmp_path)
    bulk = [("6N", "CMA07", "", c, T0, T0 + 86400) for c in ("EHZ", "EHN", "EHE")]
    assert _read_raw_cache(root, "2022-12-05", bulk, T0, T0 + 86400) == (None, [(T0, T0 + 86400)])
    _write_raw_cache(Stream([_tr(c, T0, 50 * 3600) for c in ("EHZ", "EHN", "EHE")]), root, "preprocess_1", "2022-12-05")
    # the first hour is cached: a request inside it is served, a full day is not
    st, missing = _read_raw_cache(root, "2022-12-05", bulk, T0 + 60, T0 + 1800)
    assert len(st) == 3 and missing == []
    st, missing = _read_raw_cache(root, "2022-12-05", bulk, T0 - 5400, T0 + 86400)
    assert len(missing) == 2 and missing[0] == (T0 - 5400, T0)          # only the margins
    # another step (psd) extends the same cache
    _write_raw_cache(Stream([_tr(c, T0 + 3600, 50 * 82800) for c in ("EHZ", "EHN", "EHE")]), root, "psd_1", "2022-12-05")
    st, missing = _read_raw_cache(root, "2022-12-05", bulk, T0, T0 + 86400 - 0.02)
    assert missing == [] and {tr.stats.channel for tr in st} == {"EHZ", "EHN", "EHE"}
    assert all(tr.stats.npts == 50 * 86400 for tr in st)
    # wildcard channels are always fetched
    assert _read_raw_cache(root, "2022-12-05", [("6N", "CMA07", "", "EH?", T0, T0 + 60)], T0, T0 + 60)[0] is None
