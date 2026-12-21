"""dv/v files: names on disk, export of one component, rolling reference offsets."""
import datetime
import os

import numpy as np
import pandas as pd
import pytest
import xarray as xr


def _dvv_result(db):
    from msnoise.core.io import xr_save_dvv_agg
    from msnoise.results import MSNoiseResult
    lineage = ["preprocess_1", "cc_1", "filter_1", "stack_1", "refstack_1",
               "mwcs_1", "mwcs_dtt_1", "mwcs_dtt_dvv_1"]
    r = MSNoiseResult(db, lineage)
    t = pd.date_range("2020-01-01", periods=3)
    for i, ms in enumerate((("1D", "1D"), ("5D", "1D"))):
        for pt in ("CC", "AC"):
            ds = xr.Dataset({"mean": ("times", np.full(3, i + 1.0))}, coords={"times": t})
            xr_save_dvv_agg(r.output_folder, lineage[:-1], lineage[-1], ms, pt, "ZZ", ds)
    return r


def test_export_one_component(project, tmp_path):
    r = _dvv_result(project)
    written = r.export_dvv(str(tmp_path / "out"), pair_type="CC", components="ZZ")
    assert len(written) == len(set(written)) == 2          # one file per moving stack
    for f in written:
        with xr.open_dataset(f) as ds:
            assert ds.attrs["components"] == "ZZ" and ds.attrs["pair_type"] == "CC"
            assert os.path.basename(f).startswith("dvv_CC_ZZ__")
            when = datetime.datetime.fromisoformat(ds.attrs["generated"])
            assert when.utcoffset() == datetime.timedelta(0)


def test_export_one_component_all_pair_types(project, tmp_path):
    r = _dvv_result(project)
    written = r.export_dvv(str(tmp_path / "out"), pair_type=None, components="ZZ")
    names = {os.path.basename(f).split("__")[0] for f in written}
    assert len(set(written)) == 4 and names == {"dvv_CC_ZZ", "dvv_AC_ZZ"}
    one = r.export_dvv(str(tmp_path / "one"), pair_type=None, components="ZZ",
                       mov_stack=("5D", "1D"))
    assert sorted(os.path.basename(f).split("__")[0] for f in one) == ["dvv_AC_ZZ", "dvv_CC_ZZ"]


@pytest.mark.parametrize("begin, end", [("-5.0", "-1.0"), (-5, -1)])
def test_rolling_offsets_written_as_floats(begin, end):
    from msnoise.core.dvv_reconstruct import reconstruct
    t = pd.date_range("2020-01-02", periods=60).values
    m = np.sin(np.arange(60) / 9.0)
    ref, _ = reconstruct(t, m, np.full(60, 0.1), "-5", "-1", mov_stack=("1D", "1D"))
    x, _ = reconstruct(t, m, np.full(60, 0.1), begin, end, mov_stack=("1D", "1D"))
    assert np.allclose(x, ref)
