"""CC with keep_all=N on a day where every station stops mid-window."""
import glob
import os

import numpy as np
import pytest
import xarray as xr
from obspy import Stream, Trace, UTCDateTime


def _sds(root, day="2025-01-01", fs=20.0):
    rng = np.random.default_rng(0)
    t0 = UTCDateTime(day)
    n = int(86400 * fs)
    common = rng.standard_normal(n + 200)
    for i in range(3):
        x = common[i * 20:i * 20 + n] + 0.5 * rng.standard_normal(n)
        tr = Trace((x * 1000).astype(np.int32),
                   header=dict(network="SY", station=f"S{i}", channel="HHZ",
                               sampling_rate=fs, starttime=t0))
        # same gap at every station, not on the 30-min grid: the window
        # 10:00-10:30 holds 123 s for all of them (a shorter nfft)
        g = t0 + 36123
        st = Stream([tr.slice(t0, g), tr.slice(g + 7200, t0 + 86400 - 1 / fs)])
        d = root / "2025" / "SY" / f"S{i}" / "HHZ.D"
        d.mkdir(parents=True, exist_ok=True)
        st.write(str(d / f"SY.S{i}..HHZ.D.2025.001"), format="MSEED")


def _daily(folder):
    out = {}
    for f in sorted(glob.glob(f"{folder}/OUTPUT/**/daily/ZZ/*/2025-01-01.nc",
                              recursive=True)):
        with xr.open_dataset(f) as ds:
            out[os.path.basename(os.path.dirname(f))] = ds[list(ds.data_vars)[0]].values.squeeze()
    return out


@pytest.mark.slow
def test_short_window_running_sum_matches_keep_all(tmp_path):
    from msnoise.demo import project
    _sds(tmp_path / "sds")
    sta = {f"SY.S{i}": (6.0 + 0.01 * i, 50.5) for i in range(3)}
    f = project.create(tmp_path / "p", tmp_path / "sds", stations=sta,
                       startdate="2025-01-01", enddate="2025-01-01",
                       config={"cc.keep_all": "N",
                               "cc.components_to_compute": "ZZ"})
    project.msnoise(f, "utils", "run-workflow", "--until", "cc")
    res = {"N": _daily(f)}
    files = glob.glob(f"{f}/OUTPUT/**/daily/ZZ/*/2025-01-01.nc", recursive=True)
    for fn in files:
        os.utime(fn, (0, 0))
    # same project, keep_all=Y: only the CC step runs again
    project.msnoise(f, "config", "set", "cc.keep_all", "Y")
    project.msnoise(f, "reset", "cc", "-a")
    project.msnoise(f, "cc", "compute-cc")
    res["Y"] = _daily(f)
    assert all(os.path.getmtime(fn) > 0 for fn in files)  # really recomputed
    assert len(res["N"]) == 3 and res["N"].keys() == res["Y"].keys()
    for k in res["N"]:
        np.testing.assert_allclose(res["N"][k], res["Y"][k], rtol=1e-5,
                                   atol=1e-6 * np.abs(res["Y"][k]).max())
