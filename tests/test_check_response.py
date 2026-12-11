"""config check: responses that cannot be evaluated are reported."""
import copy

from obspy import read_inventory


def test_response_issues_flags_gain_only_response(tmp_path):
    from msnoise.core.checks import _response_issues
    inv = read_inventory()                     # ObsPy example: full responses
    inv.write(str(tmp_path / "good.xml"), format="STATIONXML")
    net = inv[0].code
    sta = inv[0][0].code
    assert _response_issues(str(tmp_path), [(net, sta)]) == []

    bad = copy.deepcopy(inv.select(network=net, station=sta))
    bad[0].code = "XX"
    from obspy.core.inventory.response import (ResponseStage,
                                               CoefficientsTypeResponseStage)
    for s in bad[0]:
        for c in s:
            # as the EN (CalEnergy) StationXML: a gain stage and a coefficient
            # stage without decimation, no poles and zeros
            c.response.response_stages = [
                ResponseStage(1, 47.2, 1.2, "M/S", "V"),
                CoefficientsTypeResponseStage(2, 419430.0, 1.2, "V", "COUNTS",
                                              "DIGITAL", numerator=[], denominator=[])]
    bad.write(str(tmp_path / "bad.xml"), format="STATIONXML")
    issues = _response_issues(str(tmp_path), [("XX", sta), ("YY", "NONE")])
    levels = sorted(i.level for i in issues)
    assert levels == ["error", "warning"], issues
    assert "cannot be evaluated" in [i for i in issues if i.level == "error"][0].message
