"""Pair and station selection of per-pair dv/v (results.select_pairs)."""
import numpy as np
import pytest
import xarray as xr

from msnoise.results import select_pairs, _pair_parts

PAIRS = ["CI.CLC.--:CI.JRC2.--", "CI.JRC2.--:CI.TOW2.--", "CI.SLA.00:CI.TOW2.--",
         "NC.LME.02:NC.LME.02"]


def _ds():
    return xr.Dataset({"dvv": (("pair", "times"), np.arange(8.0).reshape(4, 2))},
                      coords={"pair": PAIRS, "times": [0, 1]})


@pytest.mark.parametrize("spec", ["JRC2:TOW2", "TOW2:JRC2", "CI.JRC2-CI.TOW2",
                                  ("CI.JRC2.--", "TOW2"), "JRC2 TOW2"])
def test_one_pair_any_form(spec):
    assert list(select_pairs(_ds(), spec)["pair"].values) == ["CI.JRC2.--:CI.TOW2.--"]


def test_pairs_and_stations():
    ds = _ds()
    assert list(select_pairs(ds, ["JRC2:TOW2", "SLA:TOW2"])["pair"].values) == PAIRS[1:3]
    assert list(select_pairs(ds, stations="TOW2")["pair"].values) == PAIRS[1:3]
    assert list(select_pairs(ds, stations=["CLC", "NC.LME"])["pair"].values) == [PAIRS[0], PAIRS[3]]
    assert list(select_pairs(ds, stations="CI.SLA.00")["pair"].values) == [PAIRS[2]]
    assert select_pairs(ds, stations="XXX").sizes["pair"] == 0
    assert list(select_pairs(ds, "LME:LME")["pair"].values) == [PAIRS[3]]
    # both filters: pairs with TOW2 among the two given
    assert list(select_pairs(ds, ["CLC:JRC2", "JRC2:TOW2"], stations="TOW2")["pair"].values) == [PAIRS[1]]


def test_bad_pair():
    with pytest.raises(ValueError):
        _pair_parts("JRC2")
