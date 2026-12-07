"""Rotation: the nine Z/E/N stacks must average the same windows."""
import numpy as np
import pandas as pd

from msnoise.core.io import ccf_common_times, xr_load_ccf_for_stack, xr_save_ccf_all
from msnoise.core.rotation import BASE_COMPS, rotation_base_comps

LIN = ["preprocess_1", "cc_1", "filter_1", "stack_1"]
COMPS = [a + b for a in BASE_COMPS for b in BASE_COMPS]


def test_common_windows(tmp_path):
    taxis = np.linspace(-1, 1, 5)
    day = "2020-01-01"
    t = pd.date_range(day, periods=4, freq="6h").values
    for c in COMPS:
        sel = t if c != "EE" else t[[0, 1, 3]]            # EE misses 12:00
        xr_save_ccf_all(str(tmp_path), LIN[:2], LIN[2], "A", "B", c, day, sel,
                        taxis, np.ones((len(sel), taxis.size)))
    common = ccf_common_times(str(tmp_path), LIN, "A", "B", COMPS, [day])
    assert len(common) == 3 and t[2] not in common
    ds = xr_load_ccf_for_stack(str(tmp_path), LIN, "A", "B", "NN", [day],
                               keep_times=common)
    assert ds.sizes["times"] == 3
    ds = xr_load_ccf_for_stack(str(tmp_path), LIN, "A", "B", "NN", [day])
    assert ds.sizes["times"] == 4


def test_rotation_base_comps():
    from obspy.core import AttribDict
    p = AttribDict(cc=AttribDict(rotation_components=""))
    assert rotation_base_comps(p, COMPS) == []
    p.cc.rotation_components = "RR,TT"
    assert rotation_base_comps(p, COMPS) == COMPS
    assert rotation_base_comps(p, ["ZZ", "EE", "NN"]) == []
